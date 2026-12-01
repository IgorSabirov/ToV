"""Fresh run: python trial.py new DIRECTORY. Reproduce: python trial.py verify evidence."""
import hashlib
import json
import math
import os
from pathlib import Path
import random
import secrets
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
import apparatus as lab

MODES=['on','reader_off','inlet_off','D_off','source_control','spin_extension']
LENGTHS=[5,8,16]

def data(x):
    return (json.dumps(x,sort_keys=True,indent=2)+'\n').encode()

def h(x):
    return hashlib.sha256(x).hexdigest()

def put(p,x):
    # Never overwrite an earlier stage of the acquisition.
    with p.open('xb') as f:
        f.write(data(x))

def get(p):
    return json.loads(p.read_bytes())

def implementation():
    files=[HERE/p for p in ('trial.py','judge.py','apparatus.py','engine/reference.py')]
    files+=sorted((HERE/'engine'/'donor').glob('*.py'))
    return {str(f.relative_to(HERE)):h(f.read_bytes()) for f in files}

def prepare(work):
    rng=random.SystemRandom()
    key={'salt':secrets.token_hex(24),'blocks':{}}
    books={}
    for n in LENGTHS:
        for mode in MODES:
            pairs=[(a,b) for a in (0,1) for b in (0,1) for _ in range(8)]
            rng.shuffle(pairs)
            # Batch of two independent launches per symbol, each source has equal total occupation.
            A=''.join(str(bit)+str(1-bit) for bit,_ in pairs)
            B=''.join(str(bit)+str(1-bit) for _,bit in pairs)
            swap=[False,True]; rng.shuffle(swap)
            offset=rng.randrange(n)
            for flip in swap:
                ident=secrets.token_hex(8)
                if ident in books: raise ValueError('duplicate identifier')
                books[ident]={'A':A,'B':B}
                key['blocks'][ident]={'n':n,'mode':mode,'rotation':offset,'source':'B' if flip else 'A',
                                      'angles':[rng.randrange(8) for _ in A]}
            # The mate is identified after revelation by its identical random codebook and mode.
    put(work/'private.json',key)
    put(work/'public.json',books)
    put(work/'01-commit.json',{'engine':implementation(),'key_sha256':h(data(key)),'codebooks_sha256':h(data(books)),
        'sizes':LENGTHS,'modes':MODES,'shots_per_block':64,'sources_blinded':True,
        'predictions':{'on':['source','aux'],'reader_off':['source','dark'],'D_off':['source','dark'],
                       'inlet_off':['source','dark'],'source_control':['dark','source'],
                       'spin_extension':['source','aux']},
        'order':'K, O1; classify by exact equality with A, B, or all zero before key revelation'})

def acquire(book,key):
    raw={}
    baseline={}
    for ident,b in key['blocks'].items():
        source=b['source']; aux='B' if source=='A' else 'A'
        series={'K':[],'O1':[]}
        for s,u,angle in zip(book[ident][source],book[ident][aux],b['angles'],strict=True):
            n,rot=b['n'],b['rotation']
            if b['mode']=='spin_extension':
                (k,o),trace=lab.spin(n,rot,int(s),int(u),angle*math.pi/16)
                # Occupation/geometry at I,D,inlet,Q and both register reads is unchanged.
                baseline.setdefault((n,rot),trace)
                assert baseline[n,rot]==trace
            else:
                k,o=lab.pulse(n,rot,int(s),int(u),b['mode'])
            series['K'].append(str(k));series['O1'].append(str(o))
        raw[ident]={p:''.join(v) for p,v in series.items()}
    return raw

def blind(book,raw):
    with tempfile.TemporaryDirectory() as directory:
        path=Path(directory)/'judge.py'
        path.write_bytes((HERE/'judge.py').read_bytes())
        payload=data({'codebooks':book,'readings':raw})
        output=subprocess.check_output([sys.executable,'-I','-S',str(path)],input=payload,cwd=directory)
        return json.loads(output)

def acquire_stage(work):
    book=get(work/'public.json');key=get(work/'private.json')
    commit=get(work/'01-commit.json')
    assert h(data(book))==commit['codebooks_sha256'] and h(data(key))==commit['key_sha256']
    raw=acquire(book,key)
    put(work/'readings.json',raw)
    put(work/'02-acquisition.json',{'readings_sha256':h(data(raw)), 'previous':h((work/'01-commit.json').read_bytes())})

def judge_stage(work):
    # This stage needs no access to private.json and never opens it.
    book=get(work/'public.json');raw=get(work/'readings.json')
    result=blind(book,raw)
    put(work/'locked-verdict.json',result)
    put(work/'03-verdict.json',{'verdict_sha256':h(data(result)),'previous':h((work/'02-acquisition.json').read_bytes())})

def score(book,key,verdict,commit):
    result={}
    groups={}
    for ident,reading in verdict.items():
        b=key['blocks'][ident]
        s=b['source'];u='B' if s=='A' else 'A'
        name={s:'source',u:'aux','dark':'dark'}
        decoded=[name.get(reading[p],reading[p]) for p in ('K','O1')]
        assert decoded==commit['predictions'][b['mode']]
        g=(b['n'],b['mode'])
        groups.setdefault(g,[]).append((book[ident],s))
        row=result.setdefault(b['mode'],{'blocks':0,'shots':0,'K':decoded[0],'O1':decoded[1]})
        row['blocks']+=1;row['shots']+=len(book[ident]['A'])
    assert len(groups)==len(MODES)*len(LENGTHS)
    for entries in groups.values():
        assert len(entries)==2 and entries[0][0]==entries[1][0] and entries[0][1]!=entries[1][1]
    return result

def reveal_stage(work):
    book=get(work/'public.json');raw=get(work/'readings.json');verdict=get(work/'locked-verdict.json')
    key=get(work/'private.json');commit=get(work/'01-commit.json');a=get(work/'02-acquisition.json');j=get(work/'03-verdict.json')
    assert commit['key_sha256']==h(data(key)) and commit['codebooks_sha256']==h(data(book))
    assert a['previous']==h(data(commit)) and a['readings_sha256']==h(data(raw))
    assert j['previous']==h(data(a)) and j['verdict_sha256']==h(data(verdict))
    return {'previous':h(data(j)),'results':score(book,key,verdict,commit)}

def main():
    op=sys.argv[1];work=Path(sys.argv[2]).resolve()
    if op in ('new','prepare'):
        work.mkdir(exist_ok=False);prepare(work)
    if op in ('new','acquire'):acquire_stage(work)
    if op in ('new','judge'):judge_stage(work)
    if op in ('new','reveal'):
        put(work/'04-reveal.json',reveal_stage(work))
        print(json.dumps(get(work/'04-reveal.json')['results'],sort_keys=True))
    if op=='verify':
        assert implementation()==get(work/'01-commit.json')['engine']
        book=get(work/'public.json');key=get(work/'private.json');raw=get(work/'readings.json')
        assert data(acquire(book,key))==data(raw)
        assert blind(book,raw)==get(work/'locked-verdict.json')
        assert reveal_stage(work)==get(work/'04-reveal.json')
        print('reproduction passed')

if __name__=='__main__':
    main()
