"""Attempt to implement the memory in one native ring by preparing five adjacent B ports."""
from itertools import product
from pathlib import Path
from collections import Counter
import json
import r130_reference as R
from carriers import b_through_I
from experiment import launch, EP

ROOT=Path(__file__).resolve().parent


def native(case, seed):
    ring,station,_=launch(case)
    added=tuple((('atom',96+j),w) for j,w in enumerate(seed))
    ring=ring[:5]+added+ring[5:]
    ports={f'M{j}':node for j,(node,_) in enumerate(added)}
    ports['B']=station
    events={}
    hits=[]
    for t in range(55):
        order={n:i for i,(n,w) in enumerate(ring)}
        if ring[order[ports['B']]][1]&1:
            hits.append(t)
        mid=R.interact(ring,EP)
        after=dict(mid)
        next_b=b_through_I(ring,ports)
        for k,n in ports.items():
            w=ring[order[n]][1]
            if n in after:
                continue
            dest=next_b[k]
            kind=('split'+str(w)) if w in (3,12) else ('merge'+str(after[dest]))
            if w in (3,12):
                assert R.left(n) in after and R.right(n) in after
            else:
                assert after[dest] in (3,12)
            events.setdefault(k+'-'+kind,[]).append(t)
        mi={n:i for i,(n,w) in enumerate(mid)}
        ring=R.transport(mid,2)
        ports={k:ring[mi[n]][0] for k,n in next_b.items()}
    return hits,events


def main():
    rows=json.loads((ROOT/'reference.json').read_text())
    cases=[next(r for r in rows if r['gap']==2 and r['mask']==mask and r['omitted']==omit)
           for mask,omit in [('111111',[]),('011111',[]),('011111',[0])]]
    audit=[]
    all_options=[port+'-'+kind for port in ['B','M0','M1','M2','M3','M4']
                 for kind in ('split3','split12','merge3','merge12')]
    timing=Counter()
    for seed in product((2,8,10),repeat=5):
        outcomes=[native(c,seed) for c in cases]
        preserve=all(h==[t for t,j,w in c['hits']] for (h,e),c in zip(outcomes,cases))
        timing[str(preserve)]+=1
        exact=[key for key in all_options
               if all(events.get(key,[])==expected for (_,events),expected in
                      zip(outcomes,([17],[39],[])))]
        late=[key for key in all_options
              if all(events.get(key,[])==expected for (_,events),expected in
                     zip(outcomes,([18],[40],[])))]
        audit.append(dict(seed=list(seed),hits=[h for h,e in outcomes],instant=exact,
                          one_step_later=late,events=[e for h,e in outcomes]))
    summary=dict(layouts=len(audit),launches=3*len(audit),candidate_outputs_per_layout=len(all_options),
            preserved_times=timing['True'],instant=sum(len(x['instant']) for x in audit),
            next_step=sum(len(x['one_step_later']) for x in audit),last_Q=54)
    (ROOT/'native_cases.json').write_text(json.dumps(audit,separators=(',',':'))+'\n')
    (ROOT/'native_summary.json').write_text(json.dumps(summary)+'\n')
    print(json.dumps(summary))
if __name__=='__main__':
    main()
