"""Reproduce the two histories, interventions and independent finite checks."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import platform

import numpy
import scipy

from exchange import R,WORDS, backward, forward, ledger, old, prepare, projection, read, slots, step_i, active


def seam_table(word):
    starts=[i for i in range(len(word)) if (word[i],word[(i+1)%len(word)])==(1,2)]
    kept=[i for i in range(len(word)) if (i-1)%len(word) not in starts]
    by_policy={}
    for policy in ('first','middle','last'):
        costs={i:1 for i in starts}
        for j in range(len(kept)):
            four=[kept[(j+k)%len(kept)] for k in range(4)]
            edges=[k for k in range(3) if four[k] in costs]
            if all(word[i]&1 for i in four) and edges:
                pick={'first':edges[0],'last':edges[-1],'middle':min(edges,key=lambda k:(abs(k-1),k))}[policy]
                costs[four[pick]]-=1
        by_policy[policy]=list(costs.values())
    return dict(ledger['parallel_ledger'](word,starts),allocation=by_policy)


def native_series(x):
    series=[]
    for n in range(4):
        w=R['word'](x)
        gamma=sum((s>>2).bit_count() for s in w)
        series.append(dict(L=len(w),N4=ledger['n4'](w),H=ledger['energy'](w),photons=gamma))
        x=R['forward'](x,(1,-1))
    return series


def old_test(state):
    original=old.forward(state)
    # Relax only the length cutoff in memory; channel and block veto are untouched.
    namespace=old.ARCHIVE['block_step'].__globals__
    limit=namespace['LIMIT']
    try:
        namespace['LIMIT']=100
        unlimited=old.forward(state)
    finally:
        namespace['LIMIT']=limit
    return dict(published=read(original),length_cutoff_relaxed=read(unlimited))


def history(initial,odd='minus'):
    state=initial
    out=[read(state)]
    ref=projection(initial.ring)
    for n in range(3):
        ref=R['forward'](ref,(1,))
        changed,log=forward(state,odd)
        assert changed.totals()==initial.totals() and backward(changed,odd).same(state)
        out.append(dict(read(changed),event=log,native_matter=R['equal'](ref,projection(changed.ring))))
        state=changed
    return out


def perturb_second(state):
    after,_=forward(state)
    indices=[i for i,(u,s) in enumerate(after.ring) if s&2]
    body=next(i for i,(_,s) in enumerate(after.ring) if s&8)
    other=indices[(indices.index(body)+1)%len(indices)]
    ring=tuple((u,s^8 if i in (body,other) else s) for i,(u,s) in enumerate(after.ring))
    ctrl=old.State(ring,dict(after.carriers))
    assert ctrl.totals()==after.totals() and R['equal'](projection(ctrl.ring),projection(after.ring))
    control,log=forward(ctrl)
    intact,l=forward(after)
    assert backward(control).same(ctrl) and l['accepted'] and not log['accepted']
    return dict(swap_indices=[body,other],before_total=ctrl.totals(),intact=read(intact),
                moved=read(control),reason=log['reason'])


def collect(state):
    # Replace the sums over the a-owners with one nearest-neighbour tour.
    m=projection(state.ring)
    y=R['interact'](m,(1,))
    xkeys,_=slots(m)
    ykeys,_=slots(y)
    ballots=[0]*len(m)
    for k,i in xkeys.items():
        if k[0]!=1:
            continue
        j=ykeys[k]
        ballots[i]=int(y[j][1]==3)-int(m[i][1]==3)+active(m,i)-active(y,j)
    anchor=max(state.carriers,key=lambda u:state.carriers[u][0])
    start=next(i for i,(u,_) in enumerate(m) if u==anchor)
    packets=[0]
    for off in range(len(m)):
        packets.append(packets[-1]+ballots[(start+off)%len(m)])
    assert packets[-1]==step_i(state)[1]['work']
    return dict(hops=len(m),start=start,final=packets[-1],a_owner_votes=ballots,prefix_sums=packets)


def covariance_sample(state):
    # Relabel every atomic name, including those nested inside compound names.
    def rename(u):
        return ('atom',1000-3*u[1]) if u[0]=='atom' else (u[0],*(rename(v) for v in u[1:]))
    def image(s):
        ring=tuple((rename(u),bits) for u,bits in s.ring[1:]+s.ring[:1])
        return old.State(ring,{rename(u):v for u,v in s.carriers.items()})
    return forward(image(state))[0].same(image(forward(state)[0]))


def finite():
    totals=Counter()
    for n in range(3,9):
        for word in product((1,2),repeat=n):
            if min(word)==max(word):continue
            for variant in range(4):
                a=word.index(1);b=word.index(2)
                s=prepare(word,positive_bits=([a] if variant&1 else []),
                          negative_bits=([b] if variant&2 else []))
                nxt,decision=forward(s)
                assert backward(nxt).same(s)
                assert forward(backward(s))[0].same(s)
                assert s.totals()==nxt.totals()
                expected=R['forward'](projection(s.ring),(1,))
                if decision['accepted']: assert R['equal'](projection(nxt.ring),expected)
                w=R['word'](expected)
                assert decision['work']==(len(word)+ledger['n4'](word)-len(w)-ledger['n4'](w))
                assert covariance_sample(s)
                totals['preparations']+=1
                totals['accepted']+=decision['accepted']
                totals[decision['reason']]+=1
    return dict(totals)


def detailed():
    out=[]
    for idx,w in enumerate(WORDS):
        word=tuple(map(int,w))
        initial=prepare(word,energy=6)
        h=history(initial)
        rows=[history(prepare(word,index=i,energy=6)) for i in range(word.count(2))]
        alternatives=[history(prepare(word,index=i,energy=6),odd='plus') for i in range(word.count(2))]
        for row in rows:
            assert all(r['native_matter'] for r in row[1:3])
            assert [(r['plus'],r['minus']) for r in row[:3]]==(
                [(0,0),(1,1),(1,0)] if idx==0 else [(0,0)]*3)
        out.append(dict(word=w,seams=seam_table(word),native=native_series(initial.ring),
                        published=old_test(initial),collect=collect(initial),history=h,
                        locations=len(rows),alternative_second_accepted=sum(r[2]['event']['accepted'] for r in alternatives),
                        intervention=perturb_second(initial) if idx==0 else None))
    return out


def locality_witness():
    cases=[]
    for word, ordinal in zip(WORDS,(10,1)):
        state=prepare(tuple(map(int,word)),index=ordinal,energy=6)
        centre=next(i for i,(u,_) in enumerate(state.ring) if state.carriers.get(u,(0,))[0]==6)
        radius=2
        neighbourhood=[]
        for offset in range(-radius,radius+1):
            u,s=state.ring[(centre+offset)%len(word)]
            neighbourhood.append((offset,s,state.carriers.get(u)))
        cases.append(dict(centre=centre,neighbourhood=neighbourhood,work=step_i(state)[1]['work']))
    assert cases[0]['neighbourhood']==cases[1]['neighbourhood'] and [s['work'] for s in cases]==[2,0]
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('fast', 'deep'), required=True)
    args = parser.parse_args()
    cases = detailed()
    census = finite()
    witness = locality_witness()
    a, b = cases
    checks = dict(
        onsite_work=[case['seams']['predicted_parallel'] for case in cases] == [2, 0],
        named_matter=all(row['native_matter'] for case in cases for row in case['history'][1:3]),
        paired_radiation=[(r['plus'], r['minus']) for r in a['history'][:3]] == [(0, 0), (1, 1), (1, 0)],
        zero_exchange=all((r['plus'], r['minus']) == (0, 0) for r in b['history'][:3]),
        intervention=a['intervention']['intact']['L'] == 23 and a['intervention']['moved']['L'] == 19,
        third_step=[case['native'][3]['H']-case['native'][0]['H'] for case in cases] == [4, 3],
        independent_checks=census['preparations'] == 1968 and census['accepted'] == 630,
        local_obstruction=witness[0]['neighbourhood'] == witness[1]['neighbourhood'] and witness[0]['work'] != witness[1]['work'],
    )
    result = dict(profile=args.profile, assertions=checks, experiments=cases, independent=census,
                  locality=witness, dependencies=dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__),
                  protocol_sha256=sha256(Path(__file__).with_name('PROTOCOL.md').read_bytes()).hexdigest())
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return all(checks.values())


if __name__ == '__main__':
    raise SystemExit(0 if main() else 1)
