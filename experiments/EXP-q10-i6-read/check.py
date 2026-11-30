"""Measure the right I6 decision and its one-edge port readout on the original left carrier."""
import argparse
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
import runpy

import numpy
import scipy

EXPERIMENTS = Path(__file__).resolve().parents[1]
source = runpy.run_path(str(EXPERIMENTS / 'EXP-q10-left-shift/check.py'))
Archive, native, TAGS = (source[k] for k in ('Archive','native','TAGS'))
half_steps, external, local = (source[k] for k in ('half_steps','external','local'))
set_impulse, crossover, check = (source[k] for k in ('set_impulse','crossover','check'))
prepare = source['donor']['prepare']
JR = range(-2,3)


def read_edge(middle, after, archive):
    state, marks = middle
    owner = marks['L'][0]
    cycle = state.ring
    idx = next(i for i,(n,_) in enumerate(cycle) if n==owner)
    neighbour, v = cycle[(idx+1)%len(cycle)]
    u = cycle[idx][1]
    dst = native.R['join'](native.R['right'](owner),native.R['left'](neighbour))
    word, reg = local(after)
    check(after[1]['L'][0]==dst and word==((u&10)|(v&5)) and reg==state.carriers[owner],
          'Native Q6 edge or receiver register')
    return dict(origin=archive.names.ref(owner),neighbour=archive.names.ref(neighbour),
                destination=archive.names.ref(dst),words=[u,v,word],register=reg)


def run(left, right, order, archive, deep):
    world = set_impulse(set_impulse(prepare('impulse_yes'),'L',left),'R',right)
    rows = []
    stages = [world]
    for t in range(7):
        i,q,log = half_steps(world,order)
        if deep:
            ri,rq,rlog = half_steps(source['flat'](world),order)
            check(source['material'](ri)==source['material'](i) and source['material'](rq)==source['material'](q)
                  and sorted(log,key=lambda b:b['block'])==sorted(rlog,key=lambda b:b['block']),
                  'Changed material dynamics after relabelling')
        rows.append(dict(before=archive.cut(*world),I=archive.cut(*i),Q=archive.cut(*q),gates=log))
        stages.extend((i,q))
        world=q
    source_node=stages[-3][1]['R'][0]
    merged=native.R['join'](('atom',1),('atom',2))
    executed=(i[1]['R'][0]==merged and merged in dict(i[0].ring))
    check(source_node==('atom',2),'Initial port did not reach atom 2')
    g0=source['gates'](rows[0]['gates']).get('R')
    g6=source['gates'](log)['R']
    edge=read_edge(i,q,archive)
    return dict(left=left,right=right,order=order,steps=rows,edge=edge,
                initial_right=g0,at_I6=g6,executed=executed,D=(edge['words'][2]>>2)&1),stages


def first_event(paths, predicate):
    for h,pair in enumerate(zip(*paths,strict=True)):
        if predicate(*pair):
            if h==0:
                return 'start'
            return ('I' if h%2 else 'Q')+str((h-1)//2)
    return None


def executed_blocks(log):
    return sorted((sorted(b['block']),all(g['used'] for g in b['gates'])) for b in log)


def main(profile,trace):
    archive=Archive()
    runs={}
    paths={}
    for left,right,order in product((1,2),JR,('LR','RL')):
        key=left,right,order
        runs[key],paths[key]=run(*key,archive,profile=='deep')
    physical=('before','I','Q')
    for left,right in product((1,2),JR):
        lr,rl=[runs[left,right,o] for o in ('LR','RL')]
        for a,b in zip(lr['steps'],rl['steps'],strict=True):
            check(all(a[k]==b[k] for k in physical) and executed_blocks(a['gates'])==executed_blocks(b['gates']),
                  'Schedule-dependent state or executed block')
        check(lr['edge']==rl['edge'] and lr['D']==rl['D'],'Schedule-dependent receiver')
    controls=[]
    observed=[]
    for left,order in product((1,2),('LR','RL')):
        reference=paths[left,0,order]
        base_rows=runs[left,0,order]['steps']
        for right in JR:
            trajectory=paths[left,right,order]
            trial=runs[left,right,order]
            # Last two entries are outputs I6 and Q6. Include the initial cut.
            prefix=True
            for a,b in zip(reference[:-2],trajectory[:-2],strict=True):
                unit=a[0].carriers[a[1]['R'][0]][1]
                prefix &= source['named_equal'](set_impulse(a,'R',unit+right),b)
            prefix &= all(executed_blocks(a['gates'])==executed_blocks(b['gates'])
                          for a,b in zip(base_rows[:6],trial['steps'][:6],strict=True))
            initial=trial['initial_right']
            if order=='RL':
                check(initial is not None and initial['candidate']==[4,right+3],'Missing initial right arithmetic')
            else:
                check(initial is None,'Right gate should be skipped after initial left veto')
            observed.append(dict(left=left,right=right,order=order,prefix=prefix,
                                 G0=int(abs(right+3)<4),G6=int(trial['at_I6']['eligible']),
                                 size_in=len(trajectory[-3][0].ring),size_out=len(trajectory[-2][0].ring),
                                 first_external=first_event([reference,trajectory],external),
                                 first_read=first_event([reference,trajectory],lambda x,y:local(x)!=local(y)),
                                 input_R=trajectory[-3][0].carriers[trajectory[-3][1]['R'][0]],
                                 candidate=trial['at_I6']['candidate'],executed=trial['executed'],
                                 word=trial['edge']['words'][2],D=trial['D']))
        pair=[paths[left,right,order][-3] for right in (-1,0)]
        swaps=crossover(pair,'R',order,archive)
        for entry,(origin,destination) in zip(swaps,[(-1,0),(0,-1)],strict=True):
            target=runs[left,destination,order]['steps'][6]
            check(all(entry[k]==target[k] for k in ('I','Q','gates')) and entry['changed']==target['before'],
                  'Crossover differs from actual opposite trajectory')
            controls.append(dict(left=left,order=order,origin=origin,destination=destination,**entry))
    forecast=all(r['prefix'] and r['input_R']==(3,r['right']) and r['candidate']==[2,r['right']-1]
                 and r['size_in']==8 and r['size_out']==8-int(r['right']>=0)
                 and r['executed']==r['G6']==(r['right']>=0) and r['word']==(7 if r['right']>=0 else 3)
                 and r['first_external']==('I6' if r['right']<0 else None)
                 and r['first_read']==('Q6' if r['right']<0 else None) for r in observed)
    matrix=[r for r in observed if r['order']=='RL']
    scores={o:{k:sum(r['D']==r[k] for r in observed if r['order']==o)
               for k in ('G0','executed')} for o in ('LR','RL')}
    payload=json.dumps(dict(format=1,tags=TAGS,names=archive.names.names,states=archive.states,
                            traces=list(runs.values()),controls=controls),
                       sort_keys=True,separators=(',',':')).encode()
    if trace:
        trace.write_bytes(lzma.compress(payload))
    print(json.dumps(dict(assertions=dict(coverage=len(runs)==20 and len(controls)==8,
                                          schedules=True,native_transport_and_balances=True,
                                          crossed_natural_outputs=True),profile=profile,forecast_met=forecast,
                          scores=scores,matrix=matrix,trace_sha256=sha256(payload).hexdigest(),
                          dependencies=dict(numpy=numpy.__version__,scipy=scipy.__version__)),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    main(args.profile,args.trace)
