"""Exact left observation classes for the ten right-impulse preparations of #93."""
import argparse
from hashlib import sha256
from itertools import combinations, product
import json
import lzma
from math import lcm
from pathlib import Path
import runpy

import numpy
import scipy

EXPS=Path(__file__).resolve().parents[1]
source=runpy.run_path(str(EXPS/'EXP-q10-left-shift/check.py'))
Archive,native,TAGS=(source[k] for k in ('Archive','native','TAGS'))
half_steps,material,flat=(source[k] for k in ('half_steps','material','flat'))
check=source['check']
IMPULSES=tuple(range(-2,3))
ORDERS=('LR','RL')


def simulate(left,right,order,archive,deep):
    template=source['donor']['prepare']('impulse_yes')
    state=source['set_impulse'](source['set_impulse'](template,'L',left),'R',right)
    rows,seen=[],{}
    period=None
    while True:
        t=len(rows)
        sig=material(state)
        if period is None and sig in seen:
            # The closed trajectory is reversible on these states. Check the
            # actual return point before using a periodic history from time 0.
            check(seen[sig]==0,'Material transient: a separate prefix is required')
            period=t
        if period is not None:
            check(seen.get(sig)==t%period,'Replay of marked material cycle')
            if t==period*(2 if deep else 1):
                break
        else:
            seen[sig]=t
        before=archive.cut(*state)
        i,q,log=half_steps(state,order)
        if deep:
            ri,rq,rlog=half_steps(flat(state),order)
            check(material(ri)==material(i) and material(rq)==material(q)
                  and sorted(log,key=lambda x:x['block'])==sorted(rlog,key=lambda x:x['block']),
                  'Renaming or ring-origin dependence')
        rows.append(dict(before=before,I=archive.cut(*i),Q=archive.cut(*q),gates=log))
        state=q
    return dict(left=left,right=right,order=order,period=period,steps=rows,end=archive.cut(*state))


def cuts(row):
    return [row['steps'][0]['before']]+[s[k] for s in row['steps'] for k in ('I','Q')]


def compare_cuts(archive,a,b,delta):
    p,q=a[1:],b[1:]
    ring,registers=archive.states[a[0]]
    other,regs2=archive.states[b[0]]
    # The archive picks the least shared name id as the oriented cycle origin.
    # Equality is between actual named states at the same time.
    owner=p[TAGS.index('R')]
    same_geometry=p==q and [n for n,w in ring]==[n for n,w in other]
    regs=dict((n,(e,j)) for n,e,j in registers)
    next_regs=dict((n,(e,j)) for n,e,j in regs2)
    ext=(not same_geometry or any(w!=v for (n,w),(_,v) in zip(ring,other) if n!=owner)
         or any(next_regs.get(n)!=value for n,value in regs.items() if n!=owner))
    e,j=regs[owner]
    confined=(same_geometry and ring==other and next_regs=={**regs,owner:(e,j+delta)})
    return (ext, p[TAGS.index('L')]!=q[TAGS.index('L')],
            archive.read(a,'L')!=archive.read(b,'L'),confined)


def stamp(h):
    if not h:
        return 'start'
    return ('I' if h%2 else 'Q')+str((h-1)//2)


def analyze_pair(a,b,archive):
    delta=b['right']-a['right']
    by_type={'external':None,'owner':None,'read':None}
    horizon=lcm(a['period'],b['period'])
    confined=True
    aa,bb=cuts(a),cuts(b)
    for h,(u,v) in enumerate(zip(aa,bb)):
        outside,owner,read,single=compare_cuts(archive,u,v,delta)
        confined &= single
        for key,seen in [('external',outside),('owner',owner),('read',read)]:
            if seen and by_type[key] is None:
                by_type[key]=stamp(h)
        if all(x is not None for x in by_type.values()) or h==2*horizon:
            break
    forever=any(e is None for e in by_type.values())
    if forever:
        check(h==2*horizon and confined,'Missing complete joint certificate for an absent event')
    return dict(pair=[a['right'],b['right']],first=by_type,confined_all_phases=forever and confined,
                joint_period=horizon if forever else None)


def summarize(left, runs, archive):
    rows={j:runs[left,j,'RL'] for j in IMPULSES}
    pairs={(a,b):analyze_pair(rows[a],rows[b],archive) for a,b in combinations(IMPULSES,2)}
    same=lambda a,b:a==b or pairs[min(a,b),max(a,b)]['first']['read'] is None
    classes=sorted({tuple(b for b in IMPULSES if same(a,b)) for a in IMPULSES})
    check(sorted(j for c in classes for j in c)==list(IMPULSES),'Classes do not partition the grid')
    labels={}
    bits={}
    for j,row in rows.items():
        gate=source['gates'](row['steps'][0]['gates'])['R']
        check(gate['eligible']==(abs(j+3)<4),'Initial right predicate')
        check('R' not in source['gates'](runs[left,j,'LR']['steps'][0]['gates']),'Unexpected initial LR read')
        labels[j]=int(gate['eligible'])
        bits[j]=(archive.read(row['steps'][6]['Q'],'L')[0]>>2)&1
    votes=[dict(impulses=c,yes=sum(labels[j] for j in c),no=sum(1-labels[j] for j in c))
           for c in classes]
    # Report phases at which distinct right votes in a single class were
    # masked by a left veto, using the complementary schedule for its reading.
    masked=[]
    for group in classes:
        periods={rows[j]['period'] for j in group}
        for t in range(lcm(*periods)):
            values=[source['gates'](rows[j]['steps'][t%rows[j]['period']]['gates']).get('R') for j in group]
            answers={g['eligible'] for g in values if g is not None}
            if len(answers)>1:
                left_gates=[source['gates'](runs[left,j,'LR']['steps'][t%rows[j]['period']]['gates'])['L']
                            for j in group]
                check(all(not g['eligible'] for g in left_gates),'Right vote changed without left veto')
                masked.append(dict(t=t,impulses=group,R=[g['candidate'] for g in values],
                                   L=left_gates[0]['candidate']))
    return dict(left=left,periods={j:rows[j]['period'] for j in IMPULSES},pairs=list(pairs.values()),
                classes=classes,counts=votes,Q6_bits=bits,masked=masked,
                best_G0=sum(max(v['yes'],v['no']) for v in votes),
                complemented_Q6=sum(1-bits[j]==labels[j] for j in IMPULSES),
                best_exact_j=len(classes),Q6_sufficient=all(same(a,b)==(bits[a]==bits[b]) for a,b in pairs))


def main(profile,trace):
    archive=Archive()
    runs={(l,j,o):simulate(l,j,o,archive,profile=='deep') for l,j,o in product((1,2),IMPULSES,ORDERS)}
    for l,j in product((1,2),IMPULSES):
        a,b=[runs[l,j,o] for o in ORDERS]
        check(a['period']==b['period'] and a['end']==b['end'],'Clock or return differs across schedules')
        for x,y in zip(a['steps'],b['steps'],strict=True):
            check(all(x[k]==y[k] for k in ('before','I','Q')),'Named cuts differ across schedules')
    findings=[summarize(l,runs,archive) for l in (1,2)]
    payload=json.dumps(dict(format=1,tags=TAGS,names=archive.names.names,states=archive.states,
                            runs=list(runs.values())),sort_keys=True,separators=(',',':')).encode()
    if trace:
        trace.write_bytes(lzma.compress(payload))
    print(json.dumps(dict(assertions=dict(complete=len(runs)==20,closed_material=True,
                                          conserved_and_named_schedules=True,certified_pairs=True),
                          findings=findings,uniform_best_G0=sum(f['best_G0'] for f in findings),
                          uniform_rule_Q6=sum(f['complemented_Q6'] for f in findings),
                          uniform_best_exact_j=sum(f['best_exact_j'] for f in findings),
                          branch_steps=sum(len(r['steps']) for r in runs.values()),
                          trace_sha256=sha256(payload).hexdigest(),profile=profile,
                          dependencies=dict(numpy=numpy.__version__,scipy=scipy.__version__)),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    main(args.profile,args.trace)
