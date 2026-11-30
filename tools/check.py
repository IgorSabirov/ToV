"""Validate canonical ToV records. Run from the repository root."""
import argparse
from datetime import datetime
import json
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote, urlsplit

from jsonschema import Draft202012Validator, ValidationError
import yaml

from intake import digest, download, valid_path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(Path(path).read_bytes())


def git(*args):
    return subprocess.check_output(['git', *args])


def local(path):
    require(valid_path(path), f'Invalid path: {path}')
    file = Path(path)
    require(file.resolve().is_relative_to(Path.cwd()) and file.is_file(), f'Missing local file: {path}')
    return file


def indexed(records, key='id'):
    result = {}
    for row in records:
        ident = row[key]
        require(ident not in result, f'Duplicate {key}: {ident}')
        result[ident] = row
    return result


def validate_status(row, decisions):
    status = row['status']
    advanced = status['physics'] != 'NOT_ESTABLISHED' or status['admission'] != 'SOURCE_ONLY'
    if advanced or status['review'] == 'REVIEWED':
        d = decisions.get(row.get('decision'))
        require(d and d['target'] == row.get('id', row.get('claim_id')) and d['status'] == status,
                f"Missing matching decision: {row.get('id',row.get('claim_id'))}")
        require(status['review'] in ('REVIEWED','SUPERSEDED'), 'Admission requires review')
    if status['physics'] != 'NOT_ESTABLISHED':
        ev = row.get('physical_evidence', {})
        for k in ('object','structure','mechanism','observable','independent_check'):
            require(isinstance(ev.get(k),str) and ev[k].strip(), f'Missing physical evidence: {k}')
        local(ev['independent_check'])
    if status['admission'] == 'ADMITTED_MATH':
        require(status['math'] == 'ESTABLISHED_IN_SCOPE', 'Math admission requires bounded mathematical evidence')


def validate_sources(rows, schema, online):
    for key, source in rows.items():
        schema('source',source)
        require(valid_path(source['path']), f'{key}: donor path')
        raw = download(source['repository'],source['commit'],source['path']) if online else None
        if raw is not None:
            require(digest(raw) == source['sha256'], f'{key}: donor SHA-256')
            donor_lines = raw.splitlines(keepends=True)
            require(len(donor_lines) == source['line_count'], f'{key}: donor length')
        previous = 0
        for part in source['excerpts']:
            a,b = part['lines']
            require(previous < a <= b <= source['line_count'], f'{key}: unordered or invalid range {a}-{b}')
            previous = b
            require(part['file'].startswith('provenance/'+key+'/'), f'{key}: unrelated snapshot')
            data = local(part['file']).read_bytes()
            require(digest(data) == part['sha256'] and len(data.splitlines()) == b-a+1, f'{key}: excerpt {a}-{b}')
            if raw is not None:
                require(data == b''.join(donor_lines[a-1:b]), f'{key}: excerpt differs from origin')


def check_links():
    for p in Path('.').rglob('*.md'):
        if any(part.startswith('.') or part=='build' for part in p.parts):
            continue
        for raw in re.findall(r'\[[^\]\n]*\]\(([^\s)]+)\)',p.read_text()):
            ref=urlsplit(raw.strip('<>'))
            if ref.scheme or not ref.path:
                continue
            dest=(p.parent/unquote(ref.path)).resolve()
            require(dest.is_relative_to(Path.cwd()) and dest.exists(), f'{p}: broken link {raw}')


def git_changes(base):
    if not base:
        return []
    require(re.fullmatch('[0-9a-f]{40}',base), 'Base must be a full Git SHA')
    # Compare the checked-out tree with the merge base. Include staged and unstaged edits.
    base=git('merge-base',base,'HEAD').decode().strip()
    diff=git('diff','--name-status','--no-renames','-z',base).decode().split('\0')[:-1]
    rows=list(zip(diff[::2],diff[1::2]))
    protected_dirs = set()
    if any(flag == 'A' and path.startswith('results/') for flag, path in rows):
        protected_dirs = set(git('ls-tree','--name-only',base+':results').decode().splitlines()) if 'results' in git('ls-tree','--name-only',base).decode().splitlines() else set()
    for flag,path in rows:
        if flag == 'A' and path.startswith('results/'):
            require(path.split('/')[1] not in protected_dirs, f'Existing run directory is immutable: {path}')
        if path.startswith(('results/','provenance/','decisions/')):
            require(flag=='A',f'Append-only record changed: {flag} {path}')
    return rows


def validate_run(p, spec, experiments):
    m=read(p)
    spec.validate(m)
    require(p.parent.name==m['run_id'] and m['experiment_id'] in experiments,'Run identity or experiment')
    require(m['status'] in ('failed','passed'), 'Only completed attempts belong in results/')
    require(m['conclusion']['scientific_status_change']=='none','Run cannot admit a scientific result')
    sha=m['source']['commit']
    require(re.fullmatch('[0-9a-f]{40}',sha) and m['source']['repository'] in {'IgorSabirov/ToV', 'IgorSabirov/tov-math-13.5.2'},'Unknown code origin')
    def check_blob(path, sha256):
        require(valid_path(path) and digest(git('show',sha+':'+path))==sha256,f'{p}: pinned input {path}')
    for f in m['source']['code_files']+m['inputs']['data']:
        check_blob(f['path'],f['sha256'])
    inp=m['inputs']
    check_blob(inp['config_path'],inp['config_sha256'])
    require(inp['config_path']==f"experiments/{m['experiment_id']}/protocol.json",f'{p}: protocol mismatch')
    recorded_spec=json.loads(git('show',sha+':'+inp['config_path']))
    require(recorded_spec['version']==m['experiment_version'],f'{p}: protocol version')
    required_code = {inp['config_path'], 'tools/reproduce.py', 'tools/intake.py',
                     f"experiments/{m['experiment_id']}/{recorded_spec['entry']}", *recorded_spec.get('code_paths', [])}
    require(required_code <= {f['path'] for f in m['source']['code_files']}, f'{p}: incomplete code manifest')
    require(set(recorded_spec.get('data_paths', [])) == {f['path'] for f in inp['data']}, f'{p}: incomplete data manifest')
    exe=m['execution']
    require(datetime.fromisoformat(exe['started_at_utc']) <= datetime.fromisoformat(exe['finished_at_utc']), 'Run chronology')
    require(exe['outcome']==('EXECUTION_PASS' if exe['exit_code']==0 else 'EXECUTION_FAIL'), 'Run exit status')
    outs=indexed(m['outputs'],'path')
    require({'stdout.txt','stderr.txt'} <= outs.keys(),'Missing raw run output')
    for name,f in outs.items():
        require(valid_path(name) and digest(local(str(p.parent/name)).read_bytes())==f['sha256'],f'{p}: output {name}')
    diag=m['diagnostics']; checks=diag['details']['assertions']
    try:
        actual=json.loads((p.parent/'stdout.txt').read_bytes())
    except (ValueError, UnicodeError):
        actual=None
    if actual is not None:
        require(actual==diag['details'], f'{p}: recorded diagnostics differ from stdout')
    ok=isinstance(checks,dict) and bool(checks) and all(v is True for v in checks.values()) and actual is not None
    require(diag['numerical']==('NUMERICAL_VALIDATION_PASS' if ok else 'NUMERICAL_VALIDATION_FAIL'),f'{p}: diagnostics')
    require((m['status']=='passed')==(ok and exe['exit_code']==0), f'{p}: outcome')
    if 'supersedes' in m:
        old=m['supersedes']
        require(re.fullmatch('RUN-[A-Za-z0-9-]+',old) and old!=m['run_id'] and m.get('correction_reason'),'Correction needs predecessor and reason')
        prior=read(local(f'results/{old}/manifest.json'))
        require(prior['experiment_id']==m['experiment_id'] and prior['execution']['finished_at_utc'] < exe['finished_at_utc'],'Invalid run predecessor')
    return m['run_id']


def validate_received_inputs(q10, edges, experiments):
    received = q10.get('received', {})
    files = {p.stem for p in Path('closure/inputs').glob('*.json')}
    require(files == set(received), 'Q10 received input inventory mismatch')
    for key, run_id in received.items():
        packet = read(local(f'closure/inputs/{key}.json'))
        run_dir = Path('results') / run_id
        run = read(local(str(run_dir / 'manifest.json')))
        require(run['run_id'] == run_id and run['status'] == 'passed',
                f'{key}: Q10 input needs a passed run')
        output = read(local(str(run_dir / 'stdout.txt'))).get('outputs', {})
        require(key in output and output[key] == packet, f'{key}: Q10 input differs from producer output')
        edge = edges.get(packet['interface'])
        producer = packet['producer']
        spec = experiments[run['experiment_id']]
        require(edge and (edge['source'], edge['target']) == (producer, 'Q10')
                and packet['recipient'] == 'Q10' and edge['id'] in spec['interfaces']
                and producer in spec['question_ids'] and key in q10['outputs'].get(producer, []),
                f'{key}: Q10 input direction or producer mismatch')


def audit(base=None, online=False):
    defs=read('schemas/program.schema.json')['$defs']
    def schema(name, data):
        Draft202012Validator({'$defs':defs,'$ref':'#/$defs/'+name}).validate(data)
    for p in Path('schemas').glob('*.json'):
        Draft202012Validator.check_schema(read(p))
    program=read('architecture/program.json')
    schema('program',program)
    for key,vocab in program['status_vocabulary'].items():
        require(vocab==defs['status']['properties'][key]['enum'],f'Status vocabulary drift: {key}')
    qs=indexed(read('catalog/questions.json')['questions'])
    clusters=indexed(program['clusters'])
    require(set(qs)=={f'Q-{i:02}' for i in range(1,10)},'Required nine question IDs')
    require(set(clusters)=={f'C{i}' for i in range(1,9)},'Required eight clusters')
    require(set(Path('questions').glob('Q-*.md'))=={Path(q['file']) for q in qs.values()},'Orphan question card')
    decisions=indexed([read(p) for p in Path('decisions').glob('*.json')])
    for d in decisions.values():
        for key in ('reviewer','date','math_basis','physics_basis','target','status'):
            require(d.get(key),f"Decision {d['id']}: {key}")
    for q in qs.values():
        schema('question',q)
        require(q['file']==f"questions/{q['id']}.md" and q['produces'] in local(q['file']).read_text(), f"{q['id']}: passport and brief disagree")
        rg=q['classification']['range']
        if isinstance(rg,dict):
            require(rg['min']<=rg['max'],'Inverted physical range')
        require(q['physical_dof_and_realization']['realization']!='NOT_IDENTIFIED' or q['status']['physics']=='NOT_ESTABLISHED','Unidentified physical realization')
    packs=program['work_packages']
    require(packs=={'A':['Q-01','Q-02','Q-09'],'B':['Q-03','Q-04'],'C':['Q-05','Q-06','Q-08'],'D':['Q-07'],'E':['BH1','BBN','CMB']},'Work-package contract A–E')
    from graphlib import TopologicalSorter
    graph=TopologicalSorter()
    for d in program['dependencies']:
        require(d['producer'] in packs and d['consumer'] in packs, 'Package dependency endpoint or Q10 blocker')
        graph.add(d['consumer'],d['producer'])
    list(graph.static_order())
    q10=read('closure/Q10.json');schema('closure',q10)
    require(set(q10['outcomes'])=={'CLOSURE_IN_SCOPE','NO_GO','OPEN'},'Q10 outcomes')
    require((q10['inputs'].keys()|q10['outputs'].keys())<=qs.keys(),'Unknown Q10 input/output owner')
    expected={v for vs in q10['inputs'].values() for v in vs}-{v for vs in q10['outputs'].values() for v in vs}
    require(indexed(q10['residuals']).keys()==expected,'Q10 residual inventory mismatch')
    for r in q10['residuals']:
        require(r['id'] in q10['inputs'].get(r['question'],[]),'Residual owner mismatch')
    sources=indexed([read(p) for p in Path('provenance').glob('*/source.json')])
    for key in sources:local(f'provenance/{key}/source.json')
    validate_sources(sources,schema,online)
    hypotheses=indexed(read('hypotheses/index.json'));edges=indexed(read('architecture/interfaces.json'))
    require({'IF-C2-F','IF-C2-C4-J','IF-C4-Cobs','IF-C4-NO-M3','IF-C2-CHARGE'} <= edges.keys(),'Missing Stage I interface')
    for row in [*qs.values(),*clusters.values(),*edges.values(),*hypotheses.values()]:
        validate_status(row,decisions)
    for name,table in [('interface',edges),('hypothesis',hypotheses)]:
        for key,row in table.items():
            schema(name,row)
            require({row['source'],row['target']} <= qs.keys()|clusters.keys()|{'Q10'},f'{key}: unresolved endpoint')
            if name=='hypothesis':
                require(row['status']['admission']=='SOURCE_ONLY','H promotion belongs in a reviewed E record')
                continue
            if row['kind'] in ('PHYSICAL','CONDITIONAL_PHYSICAL'):
                expected_status='ESTABLISHED_IN_SCOPE' if row['kind']=='PHYSICAL' else 'CONDITIONAL'
                require(row['status']['physics']==expected_status,'Physical interface status mismatch')
            if row['kind']=='NO_GO':
                require(row['assumptions'].strip() and row['limit'].strip(),'NO_GO needs scope')
            for e in row['evidence']:
                a,b=e['lines']
                require(e['source'] in sources and any(x['lines'][0]<=a<=b<=x['lines'][1] for x in sources[e['source']]['excerpts']),f'{key}: uncovered evidence lines')
    allocations=indexed(read('catalog/intake.json'),'source')
    require(allocations.keys()==sources.keys(),'Untracked intake or orphan allocation')
    known=qs.keys()|clusters.keys()|edges.keys()|hypotheses.keys()|{'Q10'}
    for key,item in allocations.items():
        schema('allocation',item)
        backlinks={i for i,r in edges.items() if any(e['source']==key for e in r['evidence'])}
        require(backlinks<=set(item['targets'])<=known,f'{key}: intake target/backlink mismatch')
        cursor = 1
        destinations = set()
        for span in item['coverage']:
            start, end = span['lines']
            require(start == cursor and end >= start, f'{key}: gap or overlap at line {cursor}')
            cursor = end + 1
            destinations.update(span['targets'])
            if not span['targets']:
                require(item['state'] == 'PARTIAL', f'{key}: unresolved lines in completed intake')
        require(cursor == sources[key]['line_count'] + 1, f'{key}: missing source tail')
        require(destinations == set(item['targets']), f'{key}: range targets and backlinks disagree')
        require((item['state']=='PARTIAL')==bool(item['unallocated'].strip()),f'{key}: unallocated remainder')
    specs=indexed([read(p) for p in Path('experiments').glob('*/protocol.json')])
    for k,spec in specs.items():
        schema('experiment',spec)
        require(valid_path(spec['entry']), 'Experiment entry path')
        local(f"experiments/{k}/{spec['entry']}")
        for file in spec.get('code_paths', []) + spec.get('data_paths', []):
            local(file)
        require(set(spec['question_ids'])<=qs.keys() and set(spec['sources'])<=sources.keys() and set(spec['interfaces'])<=edges.keys(),'Unresolved experiment inputs')
    validate_received_inputs(q10,edges,specs)
    for folder,stype,field in [('operators','operator','operator_id'),('claims','claim','claim_id'),('reviews','guest-review','review_id')]:
        records=[]
        for p in Path('catalog',folder).glob('*'):
            if p.suffix not in ('.json','.yaml','.yml'):continue
            record=read(p) if p.suffix=='.json' else yaml.safe_load(p.read_text())
            Draft202012Validator(read('schemas/'+stype+'.schema.json')).validate(record)
            require(set(record.get('question_ids',[]))<=qs.keys(),'Unknown question')
            if stype=='claim':validate_status(record,decisions)
            records.append(record)
        indexed(records,field)
    manifests=sorted(Path('results').glob('*/manifest.json'))
    require({p.parent for p in Path('results').glob('RUN-*/*')}=={p.parent for p in manifests},'Orphan result files')
    rv=Draft202012Validator(read('schemas/run-manifest.schema.json'))
    for p in manifests:validate_run(p,rv,specs)
    check_links()
    changes=git_changes(base)
    if base:
        ancestor = git('merge-base',base,'HEAD').decode().strip()
        flags = dict((path,flag) for flag,path in changes)
        groups = [('catalog/questions.json','questions',qs),('architecture/program.json','clusters',clusters),
                  ('architecture/interfaces.json',None,edges),('hypotheses/index.json',None,hypotheses)]
        for path,field,current in groups:
            if flags.get(path) != 'M':
                continue
            before = json.loads(git('show',ancestor+':'+path))
            previous = indexed(before.get(field,[]) if field else before)
            for ident,row in current.items():
                old = previous.get(ident,{}).get('status')
                if not isinstance(old,dict) or old == row['status']:
                    continue
                substantive = ('math','physics','admission')
                if any(old.get(k) != row['status'][k] for k in substantive):
                    decision = decisions.get(row.get('decision'))
                    require(decision and decision['target']==ident and decision['status']==row['status'],
                            f'{ident}: scientific status change needs a recorded review')

    print('# ToV · Research integrity\n')
    print('HEAD',git('rev-parse','HEAD').decode().strip(), '| comparison base',base or 'none')
    print(f'\n{len(qs)} questions · {len(clusters)} clusters · {len(edges)} E · {len(hypotheses)} H · {len(manifests)} registered runs.')
    print('\nOrigin:', 'donor bytes and local excerpts verified' if online else 'local excerpt hashes verified (offline).')
    for source,item in allocations.items():
        print(f"- {source} [{item['state']}]: {', '.join(item['targets']) or '—'}; {item['unallocated']}")
    print('\nQ10:',q10['status'],'|',', '.join(f"{r['id']}={r['kind']}" for r in q10['residuals']))
    print('\nChanged canonical paths:',len(changes))
    for flag,path in changes:print(f'- {flag} {path}')
    print('\nIntegrity PASS. Scientific review is a separate decision.')
    return edges


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--base')
    p.add_argument('--online',action='store_true')
    p.add_argument('--matrix',action='store_true',help='Print directed Q×Q projection')
    args=p.parse_args()
    try:
        edges=audit(args.base,args.online)
        if args.matrix:
            qs=[f'Q-{i:02}' for i in range(1,10)]
            print('\n|source / target|'+'|'.join(qs)+'|\n|'+'---|'*10)
            for a in qs:
                print('|'+a+'|'+'|'.join(', '.join(k for k,r in edges.items() if (r['source'],r['target'])==(a,b)) or 'UNASSESSED' for b in qs)+'|')
    except (ValueError, OSError, KeyError, ValidationError, subprocess.CalledProcessError) as e:
        sys.exit(str(e))
