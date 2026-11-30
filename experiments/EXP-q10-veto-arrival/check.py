"""A one-shot receiver for the natural right gate after one suppressed interaction."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
import sys

import numpy
import scipy

EXP = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(EXP/d) for d in ('EXP-q10-local-arrival','EXP-q10-veto-lineage')]
from arrival import owners_at_I, owners_at_Q, trace as donor_trace
from native import ROOTS, TABLES, history_from, left_tile, native, prep
from journal import Journal
from ordered import ordered_step

HORIZON = 64
MOVES = [(0,0),(1,1),(0,1),(1,0)]


def parity(ej):
    return (ej[0]-ej[1]) % 2


def initial_after_swap(paths, source, dest):
    h,tags = paths[source]
    ref,want = paths[dest]
    cut = -16
    state = h[cut].before
    right = tags[cut]['R']
    if right != want[cut]['R']:
        raise ValueError('Missing common intervention site')
    new = dict(state.carriers)
    e,old_j = new[right]
    new_j = ref[cut].before.carriers[right][1]
    new[right] = (e,new_j)
    state = native.State(state.ring,new)
    assert state.same(ref[cut].before) and (source==dest)==(old_j==new_j)
    for t in range(cut,0):
        state = native.forward(state)
        assert state.same(ref[t+1].before)
    return state, [old_j,new_j]


def record(journal,state,ports,h):
    names = {s:n for s,(n,k) in ports.items()}
    words = dict(state.ring)
    sender,reader,original = (names[s] for s in ('R','a','L'))
    nodes,active,ej = left_tile(state,original)
    rr = state.carriers.get(reader)
    cycle=[[journal.ref(n),v] for n,v in state.ring]
    start=min(range(len(cycle)),key=lambda i:cycle[i][0])
    row = dict(h=h,owners={s:journal.ref(n) for s,n in names.items()},
               a=[words[reader],rr],sender=state.carriers[sender],meet=(reader==sender),
               b=dict(tile=[[journal.ref(n),v] for n,v in nodes],active=active,ej=ej),
               ring=cycle[start:]+cycle[:start])
    return row


def run(journal,state,order,hold,dest,extra_hold=None):
    ports = {'R':(ROOTS['R'],2),'a':(('atom',2),1),'L':(ROOTS['L'],2)}
    rows = []
    logs = []
    for t in range(HORIZON):
        side_names = {s:ports[s][0] for s in ('L','R')}
        middle,after,gates = ordered_step(state,side_names,order,(hold and t==0) or t==extra_hold)
        logs.append(gates)
        for h,y,follow in [(2*t,middle,owners_at_I),(2*t+1,after,owners_at_Q)]:
            mapping = follow(state,y)
            ports = {s:mapping[p] for s,p in ports.items()}
            row = record(journal,y,ports,h)
            assert parity(row['sender']) == int(dest==0) and parity(row['b']['ej']) == 1
            rows.append(row)
            state=y
    return rows,logs


def hit(rows):
    occupied = next((r for r in rows if r['h']%2 and r['a'][0]&2),None)
    meet = next((r for r in rows if r['meet']),None)
    return dict(local_h=occupied['h'] if occupied else None,meeting_h=meet['h'] if meet else None,
                local_bit=parity(occupied['a'][1]) if occupied else None,
                sender_present=occupied['meet'] if occupied else False,
                node=occupied['owners']['a'] if occupied else None,
                local=occupied['a'] if occupied else None)


def signature(row,detector):
    if detector=='a':
        return row['a']
    b = row['b']
    if detector=='b_named':
        return (row['owners']['L'],b)
    return ([v for _,v in b['tile']],b['active'],b['ej'])


def difference(pair,detector):
    for x,y in zip(*pair,strict=True):
        if signature(x,detector)!=signature(y,detector):
            side='a' if detector=='a' else 'L'
            return dict(h=x['h'],owners=[z['owners'][side] for z in (x,y)],
                        values=[signature(z,detector) for z in (x,y)])
    return None


def projection(state,ports):
    # Ring origin is arbitrary. Keep both registers and the three material lineages.
    seq=[]
    for n,word in state.ring:
        seq.append((word,state.carriers.get(n,()),tuple(k for k,v in ports.items() if v[0]==n)))
    return min(tuple(seq[i:]+seq[:i]) for i in range(len(seq)))


def longer_search(journal,starts,order):
    states=starts[:]
    ports=[{'R':(ROOTS['R'],2),'a':(('atom',2),1),'L':(ROOTS['L'],2)} for _ in states]
    arrivals=[]
    seen={}
    common_prefix=True
    first_ring=None
    for t in range(512):
        # Only free steps may be iterated. A joint repeat certifies a cycle
        # only while equal named rings undergo equal per-block actions.
        key=tuple(projection(st,pp) for st,pp in zip(states,ports,strict=True))
        if t and common_prefix:
            if key in seen:
                return dict(status='cycle',first_t=seen[key],repeat_t=t,last_h=2*t-1),arrivals
            seen[key]=t
        steps=[ordered_step(st,{s:pp[s][0] for s in ('L','R')},order,t==0)
               for st,pp in zip(states,ports,strict=True)]
        def actions(log):
            return [(g['block'],all(r['used'] for r in g['gates'])) for g in log]
        same_actions=actions(steps[0][2])==actions(steps[1][2])
        for phase,follow in enumerate((owners_at_I,owners_at_Q)):
            h=2*t+phase
            entries=[]
            for d in (0,1):
                nxt=steps[d][phase]
                mapping=follow(states[d],nxt)
                ports[d]={s:mapping[p] for s,p in ports[d].items()}
                entries.append(record(journal,nxt,ports[d],h))
                states[d]=nxt
            equal_ring=native.R['equal'](states[0].ring,states[1].ring)
            if first_ring is None and not equal_ring:
                first_ring=h
            common_prefix &= equal_ring and same_actions and ports[0]==ports[1]
            if h>=2*HORIZON:
                arrivals.append(dict(h=h,paired=entries,gates=[step[2] for step in steps] if phase==0 else []))
            contrast=difference([[entries[0]],[entries[1]]],'b_named')
            if contrast:
                return dict(status='difference',first=contrast,first_ring_h=first_ring,
                            word=difference([[entries[0]],[entries[1]]],'b_word'),last_h=h),arrivals
    return dict(status='limit',last_h=1023,first_ring_h=first_ring),arrivals


def matrix(profile):
    js = range(-2,3) if profile=='deep' else range(-1,2)
    rows=[]
    groups={}
    for d,lm,rm,j,k,table in product((2,3),(1,3,5,7),(1,3,5,7),js,js,TABLES):
        left,right = 4-d,4
        word=[1]*6
        for start,mask in ((left,lm),(right,rm)):
            word[start:start+2]=[1|((mask&3)<<2),2|(mask&12)]
        start=prep['prepare'](word,[(3,j),(3,k)])
        if len(native.contact(start,shell_for_cost=TABLES[table]).ring)==4:
            continue
        for direction,sender,reader in [('LR',left+1,right),('RL',right+1,left)]:
            meet,hist=donor_trace(word,sender,reader,table,momenta=(j,k),horizon=2*HORIZON-1)
            first=next((r['h'] for r in hist if r['stage']=='Q' and r['at_reader'][0]&2),None)
            outcome=('missing' if None in (meet,first) else 'early' if first<meet
                     else 'late' if first>meet else 'on_time')
            group=groups.setdefault(f'd{d}_{direction}',Counter())
            group[f'{outcome}: {first}/{meet}']+=1
            rows.append([d,lm,rm,j,k,table,direction,first,meet,outcome])
    return rows,groups


def main(profile,trace):
    journal=Journal()
    raw={}
    results={}
    checks={}
    for mask in (5,3):
        states=[prep['prepare'](prep['decorate'](mask,5),[(3,0),(3,j)]) for j in (0,1)]
        paths=[history_from(state,'A',16) for state in states]
        held={}
        controls={}
        by_move=[]
        for s,d in MOVES:
            x,swap=initial_after_swap(paths,s,d)
            for hold in ((True,False) if s==d else (True,)):
                key=f'{mask}5-{s}{d}-'+('held' if hold else 'free')
                pack={}
                for order in ('LR','RL'):
                    rows,gates=run(journal,x,order,hold,d)
                    pack[order]=dict(rows=rows,gates=gates)
                assert pack['LR']['rows']==pack['RL']['rows']
                raw[key]=pack
                r=pack['LR']['rows']
                actual=next(v for b in pack['RL']['gates'][0] for v in b['gates'] if v['side']=='R')
                assert actual['eligible']==(d==0) and actual['used']==(d==0 and not hold)
                if hold:
                    held[s,d]=r
                    by_move.append(dict(move=[s,d],actual_j=swap,gate=actual,**hit(r)))
                else:
                    controls[d]=r
        assert controls[1]==held[1,1] and controls[0][0]['ring']!=held[0,0][0]['ring']
        for s,d in MOVES:
            assert held[s,d]==held[d,d]
        yes,no=held[0,0][0],held[0,1][0]
        assert yes['ring']==no['ring'] and yes['owners']==no['owners'] and yes['a']==no['a'] and yes['b']==no['b']
        assert yes['sender']==(3,0) and no['sender']==(3,1)
        comparisons=[]
        for s in (0,1):
            pair=[held[s,0],held[s,1]]
            diffs={det:difference(pair,det) for det in ('a','b_named','b_word')}
            comparisons.append(dict(source=s,**diffs))
        outcome=dict(moves=by_move,comparisons=comparisons,natural_controls=[hit(controls[d]) for d in (0,1)],
                     correct=sum(row['local_bit']==(row['move'][1]==0) for row in by_move),
                     on_meeting=sum(row['local_h']==row['meeting_h'] and row['sender_present'] for row in by_move))
        results[f'{mask},5']=outcome
        checks[f'mask_{mask}_paired_inputs_controls_orders_and_port_invariants']=True
        checks[f'mask_{mask}_receiver_at_first_distinction']=(
            outcome['correct']==outcome['on_meeting']==4
            and all(r['local_h']==5 for r in by_move)
            and all(v['a'] and v['a']['h']==5 for v in comparisons))
    extra={}
    if profile=='deep':
        mask=3
        start=prep['prepare'](prep['decorate'](mask,5),[(3,0),(3,0)])
        references=[raw[f'35-{d}{d}-held']['LR']['rows'] for d in (0,1)]
        location=105
        control_paths={}
        for order in ('LR','RL'):
            path,log=run(journal,start,order,True,0,extra_hold=48)
            control_paths[order]=dict(rows=path,gates=log)
        changed=control_paths['LR']['rows']
        assert changed==control_paths['RL']['rows'] and changed[:96]==references[0][:96]
        raw['35-extra-hold-I48']=control_paths
        previous=[]
        for case in [*references,changed]:
            before=case[location-1]
            ring=before['ring']
            i=next(i for i,(n,_) in enumerate(ring) if n==before['owners']['L'])
            previous.append(dict(incoming_b=ring[i],incoming_a=ring[(i+1)%len(ring)],
                                 after=case[location]['b'],owner_after=case[location]['owners']['L']))
        native_logs=[raw[f'35-{d}{d}-held']['LR']['gates'][48] for d in (0,1)]
        extra['mask35']=dict(I48=native_logs,with_second_hold=control_paths['LR']['gates'][48],
                             Q52_inputs_outputs=previous)
        states=[prep['prepare'](prep['decorate'](5,5),[(3,0),(3,d)]) for d in (0,1)]
        ext=[longer_search(journal,states,order) for order in ('LR','RL')]
        assert ext[0][0]==ext[1][0]
        assert [(v['h'],v['paired']) for v in ext[0][1]]==[(v['h'],v['paired']) for v in ext[1][1]]
        extra['mask55']=ext[0][0]
        extra_rows={order:rows for order,(_,rows) in zip(('LR','RL'),ext,strict=True)}
        extra['mask55']['last_interaction_LR']=ext[0][1][-1]['gates'] if ext[0][1] else None
    else:
        extra_rows=[]
    census,groups=matrix(profile)
    checks['natural_veto_population']=(len(census)==304 if profile=='deep' else len(census)>0)
    data=dict(format=1,names=journal.names,trajectories=raw,
              census_columns=['d','mask_L','mask_R','j_L','j_R','table','direction','first_Q_trigger_h','first_meeting_h','class_'],
              census=census,extension=extra_rows)
    payload=json.dumps(data,sort_keys=True,separators=(',',':')).encode()
    if trace:
        trace.write_bytes(lzma.compress(payload))
    print(json.dumps(dict(assertions=checks,horizon_last_h=2*HORIZON-1,results=results,
                          additional=extra,directed_vetoes=len(census),veto_groups=groups,trace_sha256=sha256(payload).hexdigest(),
                          dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    raise SystemExit(0 if main(args.profile,args.trace) else 1)
