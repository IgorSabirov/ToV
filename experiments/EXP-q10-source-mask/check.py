"""Locate the first local information about the right source in a four-state family."""
import argparse
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
import runpy
import sys

import numpy
import scipy

EXPERIMENTS = Path(__file__).resolve().parents[1]
ARRIVAL = EXPERIMENTS / 'EXP-q10-veto-arrival'
sys.path.insert(0, str(ARRIVAL))
record = runpy.run_path(str(ARRIVAL/'check.py'))['record']
from arrival import owners_at_I, owners_at_Q
from journal import Journal
from native import ROOTS, native, prep
from ordered import ordered_step

MASKS = (1,5)
CAMERAS = ('a','L')
SOURCE = ROOTS['R']


def reading(row, camera):
    if camera=='a':
        return row['a']
    return [dict(row['ring'])[row['owners']['L']],row['b']['ej']]


def bit(word):
    return int(bool(word & 4))


def toggle_source(state):
    return native.State(tuple((n,w^4 if n==SOURCE else w) for n,w in state.ring),state.carriers.copy())


def run(left,right,flip,order,last_t,journal):
    state=prep['prepare'](prep['decorate'](left,right),[(3,0),(3,1)])
    initial=state
    ports={'R':(SOURCE,2),'a':(('atom',2),1),'L':(ROOTS['L'],2)}
    gates,rows=[],[]
    for t in range(last_t+1):
        sides={s:ports[s][0] for s in ('L','R')}
        mid,final,log=ordered_step(state,sides,order,t==0)
        gates.append(log)
        i_mapping=owners_at_I(state,mid)
        ports={s:i_mapping[p] for s,p in ports.items()}
        if t==0:
            if not mid.same(initial):
                raise ValueError('Held block did not retain the named input')
            gate=next(g for b in log for g in b['gates'] if g['side']=='R')
            _,_,free_log=ordered_step(state,sides,'RL',False)
            free_gate=next(g for b in free_log for g in b['gates'] if g['side']=='R')
            if gate['candidate']!=free_gate['candidate'] or gate['eligible']!=free_gate['eligible'] or gate['used']:
                raise ValueError('The held gate disagrees with its natural arithmetic')
            original=record(journal,mid,ports,0)
            if flip:
                mid=toggle_source(mid)
                final=native.transport(mid)
            launch=dict(source=journal.ref(SOURCE),word=dict(initial.ring)[SOURCE],
                        natural=gate['eligible'],candidate=gate['candidate'],source_after=dict(mid.ring)[SOURCE],
                        before_intervention=original,totals_before=initial.totals(),totals_after=mid.totals())
            expected_totals=mid.totals()
        if mid.totals()!=expected_totals or final.totals()!=expected_totals:
            raise ValueError('Free evolution changed total energy or momentum')
        rows.append(record(journal,mid,ports,2*t))
        q_mapping=owners_at_Q(mid,final)
        ports={s:q_mapping[p] for s,p in ports.items()}
        rows.append(record(journal,final,ports,2*t+1))
        state=final
    return dict(launch=launch,rows=rows,gates=gates)


def edge(row):
    ring=row['ring']
    i=next(i for i,(n,_) in enumerate(ring) if n==row['owners']['a'])
    carriers={row['owners']['R']:row['sender'],row['owners']['L']:row['b']['ej']}
    return [[n,w,carriers.get(n)] for n,w in (ring[(i-1)%len(ring)],ring[i])]


def unique_source(low,high):
    if (low['owners']!=high['owners'] or low['sender']!=high['sender']
            or low['b']['ej']!=high['b']['ej']):
        return None
    if [n for n,_ in low['ring']]!=[n for n,_ in high['ring']]:
        return None
    differences=[(n,x,y) for (n,x),(_,y) in zip(low['ring'],high['ring'],strict=True) if x!=y]
    if len(differences)==1:
        n,x,y=differences[0]
        if x^y==4 and not bit(x):
            return n
    return None


def provenance(rows_low,rows_high,journal,names):
    previous=None
    route=[]
    first_at={s:None for s in CAMERAS}
    for x,y in zip(rows_low,rows_high,strict=True):
        h=x['h']
        n=unique_source(x,y)
        if n is None:
            return dict(first_loss_of_single_bit=h,at=first_at,path=route)
        if h==0:
            assert n==journal.ids[SOURCE]
        elif h%2:
            old=rows_low[h-1]['ring']
            i=next(i for i,(old_n,_) in enumerate(old) if old_n==previous)
            pred=names[old[(i-1)%len(old)][0]]
            expected=native.R['join'](native.R['right'](pred),native.R['left'](names[previous]))
            if expected!=names[n]:
                raise ValueError('The differing a2 failed the directional transport check')
        route.append([h,n])
        for side in CAMERAS:
            if first_at[side] is None and x['owners'][side]==n:
                first_at[side]=dict(h=h,node=n)
        previous=n
    return dict(first_loss_of_single_bit=None,at=first_at,path=route)


def event(row,side):
    return dict(h=row['h'],node=row['owners'][side],reading=reading(row,side))


def infer(family,labels,side):
    rows={k:r['rows'] for k,r in family.items()}
    possible={k:set(rows) for k in rows}
    first={k:None for k in rows}
    common=None
    common_simple=None
    for h in range(len(next(iter(rows.values())))):
        obs={k:reading(path[h],side) for k,path in rows.items()}
        if common_simple is None and all(1-bit(word)==labels[k] for k,(word,_) in obs.items()):
            common_simple={k:event(path[h],side) for k,path in rows.items()}
        for k in rows:
            before=possible[k]
            possible[k]={p for p in before if obs[p]==obs[k]}
            if first[k] is None and len({labels[p] for p in possible[k]})==1:
                first[k]=dict(**event(rows[k][h],side),answer=labels[next(iter(possible[k]))],
                              remaining=sorted(possible[k]),previous_opposite=sorted(p for p in before if labels[p]!=labels[k]))
        if common is None and all(v is not None for v in first.values()):
            common=h
    return dict(first=first,all_resolved_h=common,first_common_complement=common_simple,
                unresolved={k:sorted(v) for k,v in possible.items() if first[k] is None})


def scheduled(family,labels,side,h):
    return {k:dict(**event(v['rows'][h],side),decoded=1-bit(reading(v['rows'][h],side)[0]),truth=labels[k])
            for k,v in family.items()}


def histories(left,right,horizon,journal):
    result={}
    for flip in (False,True):
        runs={order:run(left,right,flip,order,horizon,journal) for order in ('LR','RL')}
        for field in ('launch','rows'):
            if runs['LR'][field]!=runs['RL'][field]:
                raise ValueError('Observed named states disagree between schedules')
        result['flip' if flip else 'sham']=runs
    return result


def series(horizon,journal):
    return {f'{l}{r}':histories(l,r,horizon,journal) for l,r in product(MASKS,repeat=2)}


def family_from(data):
    return {k:m['sham']['RL'] for k,m in data.items()}


def restore(row,names):
    ring=tuple((names[n],w) for n,w in row['ring'])
    owners={side:names[row['owners'][side]] for side in ('L','R')}
    return native.State(ring,{owners['L']:tuple(row['b']['ej']),owners['R']:tuple(row['sender'])}),owners


def first_contact_probe(family,routes,names):
    # Diagnostic, selected after the primary run: replay the first contact that
    # breaks the single-bit difference, then change just that bit on its input.
    result={}
    for left in MASKS:
        route=routes[str(left)]
        h=route['first_loss_of_single_bit']
        if h is None or h==0 or h%2:
            continue
        node_id=route['path'][-1][1]
        node=names[node_id]
        pair=[family[f'{left}{r}']['rows'] for r in MASKS]
        outs=[]
        for d,rows in enumerate(pair):
            st,owners=restore(rows[h-1],names)
            other,_=restore(pair[1-d][h-1],names)
            changed=native.State(tuple((n,w^4 if n==node else w) for n,w in st.ring),st.carriers.copy())
            assert changed.same(other)
            expected,_=restore(pair[1-d][h],names)
            for order in ('LR','RL'):
                mid,_,_=ordered_step(changed,owners,order,False)
                assert mid.same(expected)
            queries=[]
            class Watched(dict):
                def __contains__(self, key):
                    allowed=super().__contains__(key)
                    queries.append(dict(cost=self.cost,mask=key,allowed=allowed))
                    return allowed
            def shell(cost):
                mapping=Watched(native.ARCHIVE['shell'](cost))
                mapping.cost=cost
                return mapping
            watched=native.contact(st,shell_for_cost=shell)
            actual,_=restore(rows[h],names)
            assert watched.same(actual)
            outs.append(dict(source_mask=MASKS[d],input_bit_owner=node_id,
                        reader_before=event(rows[h-1],'a'),reader_after=event(rows[h],'a'),
                        sizes=[len(st.ring),len(actual.ring)],queries=queries,
                        changed_matches_other=True))
        result[str(left)]=dict(h=h,worlds=outs)
    return result


def main(profile,tracefile):
    journal=Journal()
    last_t=63
    data=series(last_t,journal)
    family=family_from(data)
    labels={k:1-bit(v['launch']['word']) for k,v in family.items()}
    estimates={s:infer(family,labels,s) for s in CAMERAS}
    if profile=='deep' and any(r['unresolved'] for r in estimates.values()):
        last_t=255
        data=series(last_t,journal)
        family=family_from(data)
        estimates={s:infer(family,labels,s) for s in CAMERAS}
    names={i:n for n,i in journal.ids.items()}
    routes={str(l):provenance(family[f'{l}1']['rows'],family[f'{l}5']['rows'],journal,names) for l in MASKS}
    contact_probe=first_contact_probe(family,routes,names) if profile=='deep' else {}
    direct={s:scheduled(family,labels,s,h) for s,h in [('L',3),('a',9)]}
    old_a,old_b=(family[k] for k in ['15','51'])
    edge_equal=all(edge(x)==edge(y) for x,y in zip(old_a['rows'][:6],old_b['rows'][:6],strict=True))
    swaps={}
    for k,m in data.items():
        other=k[0]+('1' if k[1]=='5' else '5')
        f=m['flip']['RL']
        if f['rows']!=family[other]['rows']:
            raise ValueError('Changed continuation differs from the opposite source')
        swaps[k]=dict(after_matches=other,historical=int(f['launch']['natural']),transported=labels[other],
                      totals=[f['launch']['totals_before'],f['launch']['totals_after']])
    report_routes={l:{**r,'path':r['path'][:12],'isolated_cuts':len(r['path'])} for l,r in routes.items()}
    checks=dict(natural_matches_source=all(labels[k]==v['launch']['natural'] for k,v in family.items()),
                balanced_launch_and_writer_collision=(old_a['launch']['totals_before']==old_b['launch']['totals_before']
                    and labels['15']!=labels['51'] and edge_equal),
                named_orders_and_native_outputs=True,crossed_continuations=len(swaps)==4)
    archive=dict(format=1,names=journal.names,trajectories=data,source_routes=routes)
    raw=json.dumps(archive,sort_keys=True,separators=(',',':')).encode()
    if tracefile:
        tracefile.write_bytes(lzma.compress(raw))
    print(json.dumps(dict(assertions=checks,last_h=2*last_t+1,first_local=estimates,scheduled=direct,
        scheduled_scores={s:sum(v['decoded']==v['truth'] for v in tests.values()) for s,tests in direct.items()},
        preparations={k:{f:v['launch'][f] for f in ('word','natural','candidate','totals_before')} for k,v in family.items()},
        balanced_edge_at_Q2=edge(old_a['rows'][5]),routes=report_routes,late_interventions=swaps,
        diagnostic_contacts=contact_probe,
        trace_sha256=sha256(raw).hexdigest(),dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    raise SystemExit(0 if main(args.profile,args.trace) else 1)
