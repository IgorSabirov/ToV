"""Trace the two right impulses with the other admissible left veto (j_L=1)."""
import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
import runpy

import numpy
import scipy

EXPS = Path(__file__).resolve().parents[1]
donor = runpy.run_path(str(EXPS/'EXP-q10-delayed-reset/check.py'))
Archive, native, TAGS = (donor[k] for k in ('Archive', 'native', 'TAGS'))
half_steps, material, flat = (donor[k] for k in ('half_steps', 'material', 'flat_representative'))
ORDERS = ('LR','RL')
PARENT = EXPS.parent/'results/RUN-20261130-4f461f196ef1/trace.json.xz'


def check(condition, message):
    if not condition:
        raise ValueError(message)


def set_impulse(world, tag, value):
    state, ports = world
    owner = ports[tag][0]
    e,j = state.carriers[owner]
    updated = native.State(state.ring, {**state.carriers,owner:(e,value)})
    energy,momentum = state.totals()
    check(updated.totals()==(energy,momentum+value-j),'Intervention budget')
    return updated, ports.copy()


def named_equal(a, b):
    return a[1]==b[1] and a[0].same(b[0])


class ParentTrace:
    def __init__(self):
        data = json.loads(lzma.decompress(PARENT.read_bytes()))
        self.names = []
        for op,*refs in data['names']:
            self.names.append(tuple([op]+(refs if op=='atom' else [self.names[i] for i in refs])))
        self.states = data['states']
        self.steps = {o:data['long'][o]['steps'] for o in ORDERS}

    def world(self, cut):
        idx,*owners = cut
        cycle,registers = self.states[idx]
        state = native.State(tuple((self.names[i],w) for i,w in cycle),
                             {self.names[i]:(e,j) for i,e,j in registers})
        ports = {k:(self.names[i],2 if k in ('L','R') else 1)
                 for k,i in zip(TAGS,owners,strict=True)}
        return state,ports


def compare_shift(before, new):
    state,ports = before
    _,j = state.carriers[ports['L'][0]]
    return named_equal(set_impulse(before,'L',j-1),new)


def gates(log):
    return {g['side']:g for block in log for g in block['gates']}


def decisions(log):
    return sorted((sorted(b['block']),g['side'],g['eligible'],g['used'])
                  for b in log for g in b['gates'])


def local(world):
    state,ports=world
    owner=ports['L'][0]
    return dict(state.ring)[owner],state.carriers[owner]


def external(a,b):
    (s,p),(u,q)=a,b
    if p!=q or not native.R['equal'](tuple((n,0) for n,w in s.ring),
                                      tuple((n,0) for n,w in u.ring)):
        return True
    owner=p['R'][0]
    words=dict(u.ring)
    return (any(words[n]!=w for n,w in s.ring if n!=owner)
            or any(u.carriers[n]!=r for n,r in s.carriers.items() if n!=owner))


def crossover(pair, tag, order, archive):
    controls=[]
    for start,other in (pair, pair[::-1]):
        dest,marks=other
        j=dest.carriers[marks[tag][0]][1]
        changed=set_impulse(start,tag,j)
        check(named_equal(changed,other),'Inputs differ outside the exchanged impulse')
        i,q,log=half_steps(changed,order)
        expected_i,expected_q,expected_log=half_steps(other,order)
        check(named_equal(i,expected_i) and named_equal(q,expected_q) and log==expected_log,
              'Crossed continuation')
        controls.append(dict(before=archive.cut(*start),changed=archive.cut(*changed),
                             I=archive.cut(*i),Q=archive.cut(*q),gates=log,
                             totals=[start[0].totals(),changed[0].totals()]))
    return controls


def run(order, archive, parent, deep):
    worlds=[set_impulse(donor['prepare'](k),'L',1) for k in ('impulse_yes','common_no')]
    seen={}
    rows=[]
    cycle=outside=read=name_change=None
    controls={}
    parent_prefix=True
    while True:
        t=len(rows)
        sig=tuple(material(w) for w in worlds)
        before=[archive.cut(*w) for w in worlds]
        if cycle is None and sig in seen:
            cycle=dict(start=seen[sig],first_return=t,period=t-seen[sig],
                       same_named_inputs=before==rows[seen[sig]]['before'])
        if cycle is not None and t==cycle['first_return']+int(deep)*cycle['period']:
            break
        seen.setdefault(sig,t)
        outputs=[half_steps(w,order) for w in worlds]
        for w,(i,q,log) in zip(worlds,outputs,strict=True):
            fi,fq,fl=half_steps(flat(w),order)
            check(material(i)==material(fi) and material(q)==material(fq)
                  and sorted(log,key=lambda b:b['block'])==sorted(fl,key=lambda b:b['block']),
                  'Material transition depends on names or ring origin')
        first,second,logs=map(list,zip(*outputs,strict=True))
        row=dict(t=t,before=before,I=[archive.cut(*w) for w in first],
                 Q=[archive.cut(*w) for w in second],gates=logs)
        rows.append(row)
        if t<=45:
            old=parent.steps[order][t]
            parent_prefix &= all(compare_shift(parent.world(c),w)
                                 for c,w in zip(old['before'],worlds,strict=True))
            if t<45:
                for stage,world_stage in [('I',first),('Q',second)]:
                    parent_prefix &= all(compare_shift(parent.world(c),w)
                                         for c,w in zip(old[stage],world_stage,strict=True))
                parent_prefix &= all(decisions(x)==decisions(y) for x,y in zip(old['gates'],logs,strict=True))
            else:
                crossed=[]
                for c,w in zip(old['before'],worlds,strict=True):
                    original=parent.world(c)
                    if compare_shift(original,w):
                        crossed.extend(crossover([original,w],'L',order,archive))
                controls['left_at_45']=crossed
        for phase,pair in [('I',first),('Q',second)]:
            if outside is None and external(*pair):
                outside=[t,phase]
                if donor['only_right_impulse'](worlds):
                    controls['right_at_first_external']=crossover(worlds,'R',order,archive)
            if read is None and local(pair[0])!=local(pair[1]):
                read=[t,phase]
            if name_change is None and pair[0][1]['L'][0]!=pair[1][1]['L'][0]:
                name_change=[t,phase]
        worlds=second
        if outside and read and t>=45:
            before=[archive.cut(*w) for w in worlds]
            break
    return dict(steps=rows,end=before,cycle=cycle,first_external=outside,first_left_read=read,
                first_left_name=name_change,parent_prefix=parent_prefix,controls=controls)


def main(profile, trace):
    archive=Archive()
    parent=ParentTrace()
    runs={o:run(o,archive,parent,profile=='deep') for o in ORDERS}
    lr,rl=[runs[o] for o in ORDERS]
    for field in ('cycle','end','first_external','first_left_read','first_left_name','parent_prefix'):
        check(lr[field]==rl[field],'Schedule mismatch at '+field)
    for a,b in zip(lr['steps'],rl['steps'],strict=True):
        check(all(a[k]==b[k] for k in ('before','I','Q')),'Named schedule mismatch')
    for key,controls in lr['controls'].items():
        for u,v in zip(controls,rl['controls'][key],strict=True):
            check(all(u[k]==v[k] for k in ('before','changed','I','Q','totals')),'Crossed schedules')
    row=rl['steps'][45]
    changes=[]
    for k in (0,1):
        def size(c):
            return len(archive.states[c[0]][0])
        gates_new=gates(row['gates'][k])
        old=parent.steps['RL'][45]
        changes.append(dict(jR=k,n_before=size(row['before'][k]),n_after=size(row['I'][k]),
                            parent_n_after=len(parent.world(old['I'][k])[0].ring),
                            old=gates(old['gates'][k]),new=gates_new,
                            blocks=[block['block'] for block in row['gates'][k]]))
    period=rl['cycle']['first_return'] if rl['cycle'] else len(rl['steps'])
    masked=[]
    for row in rl['steps'][:period]:
        a,b=map(gates,row['gates'])
        if 'R' in a and 'R' in b and a['R']['eligible']!=b['R']['eligible']:
            left=gates(lr['steps'][row['t']]['gates'][0]).get('L')
            masked.append(dict(t=row['t'],R=[a['R']['candidate'],b['R']['candidate']],L=left))
    forecast=rl['parent_prefix'] and all(c['n_before']==8 and c['n_after']==7 and
               c['parent_n_after']==6 and c['old']['L']['candidate']==[1,0] and
               c['new']['L']['candidate']==[1,-1] and not c['new']['L']['used']
               and c['new']['R']['candidate']==[5,2+c['jR']] and c['new']['R']['used']
               and sorted(c['blocks'])==[['L'],['R']] for c in changes)
    payload=json.dumps(dict(format=1,tags=TAGS,names=archive.names.names,states=archive.states,
                            runs=runs),sort_keys=True,separators=(',',':')).encode()
    if trace:
        trace.write_bytes(lzma.compress(payload))
    print(json.dumps(dict(assertions=dict(two_schedules=True,native_balance=True,renamings=True),
                          forecast_met=forecast,parent_prefix=rl['parent_prefix'],I45=changes,
                          cycle=rl['cycle'],steps_per_branch_and_order=len(rl['steps']),
                          first_external=rl['first_external'],first_left_read=rl['first_left_read'],
                          first_left_name=rl['first_left_name'],masked=masked,
                          cross_controls_on_left=len(rl['controls'].get('left_at_45',[])),
                          trace_sha256=sha256(payload).hexdigest(),
                          dependencies=dict(numpy=numpy.__version__,scipy=scipy.__version__)),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    main(args.profile,args.trace)
