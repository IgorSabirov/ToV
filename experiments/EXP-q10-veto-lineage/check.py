"""Locate a distinguishing operand, predicate and committed output on the native ADD path."""
import argparse
from collections import Counter
from hashlib import sha256
import json
import lzma
from pathlib import Path

import numpy
import scipy

from journal import Journal
from native import TABLES, ROOTS, history, initial, joined, left_tile, native, observe

DEPTH = 32
CASES = {'A00':('A',(0,0)), 'A01':('A',(0,1)), 'A10':('A',(1,0)),
         'B00':('B',(0,0)), 'B01':('B',(0,1))}


def read_for(step, owner):
    return next((r for r in step.reads if r['owner']==owner),None)


def scan(paths, pair):
    (a,ta),(b,tb) = [paths[k] for k in pair]
    events = {k:[] for k in ('R_read_distinct_input','R_read_distinct_boolean',
              'L_read_execution_differs','L_own_tile_input_differs',
              'L_read_distinct_candidate','L_read_distinct_boolean','L_after_I_differs',
              'named_ring_after_I_differs','named_ring_after_Q_differs')}
    for t,u in a.items():
        v = b[t]
        L,K = ta[t]['L'],tb[t]['L']
        ra,rb = read_for(u,ta[t]['R']),read_for(v,tb[t]['R'])
        la,lb = read_for(u,L),read_for(v,K)
        def both_differ(first,second,field):
            return first is not None and second is not None and first[field]!=second[field]
        conditions = (both_differ(ra,rb,'input'),both_differ(ra,rb,'eligible'),
            (la is None)!=(lb is None),left_tile(u.before,L)!=left_tile(v.before,K),
            both_differ(la,lb,'candidate'),both_differ(la,lb,'eligible'),
            left_tile(u.after_i,u.i_owner[L])!=left_tile(v.after_i,v.i_owner[K]),
            not native.R['equal'](u.after_i.ring,v.after_i.ring),
            not native.R['equal'](u.after_q.ring,v.after_q.ring))
        for key,yes in zip(events, conditions, strict=True):
            if yes:
                events[key].append(t)
    return events


def target(step):
    return dict(reads=[dict(owner=r['owner'],input=r['input'],candidate=r['candidate'],
                            eligible=r['eligible'],used=r['used']) for r in step.reads],
                joined=[joined(step.after_i,s) for s in ('L','R')],
                lengths=[len(step.before.ring),len(step.after_i.ring),len(step.after_q.ring)],
                word_I=native.R['word'](step.after_i.ring),word_Q=native.R['word'](step.after_q.ring))


def swap_impulse(state,owner,j):
    carriers = state.carriers.copy()
    e,_ = carriers[owner]
    carriers[owner] = (e,j)
    return native.State(state.ring,carriers)


def replay_to_target(state, count):
    for _ in range(count):
        state = native.forward(state)
    return state, native.contact(state)


def disturbances(paths):
    changes = []
    for src,dst,expected in [('A00','A01',False),('A01','A00',True)]:
        (a,ta),(b,tb) = paths[src],paths[dst]
        for t,step in a.items():
            owner,other = ta[t]['R'],tb[t]['R']
            changed = swap_impulse(step.before,owner,b[t].before.carriers[other][1])
            isolated = owner==other and changed.same(b[t].before) and not changed.same(step.before)
            arrival,out = replay_to_target(changed,-t)
            changes.append(dict(src=src,t=t,isolated=isolated,native_target=arrival.same(b[0].before),
                named_I=out.same(b[0].after_i),named_QI=native.transport(out).same(b[0].after_q),
                predicted_join=expected,observed_join=joined(out,'L')))
    return changes


def rotation_controls():
    results = []
    for key,(table,js) in CASES.items():
        x = initial(js)
        baseline = native.contact(x,shell_for_cost=TABLES[table])
        for shift in range(len(x.ring)):
            rotated = native.State(x.ring[shift:]+x.ring[:shift], x.carriers.copy())
            s = observe(rotated,table)
            results.append(dict(case=key,shift=shift,read_atoms=[r['owner'][1] for r in s.reads],
                                same=s.after_i.same(baseline) and s.after_q.same(native.transport(baseline))))
    return results


def projection(state):
    return tuple((v,state.carriers.get(n)) for n,v in state.ring)


def fresh(state):
    ring = native.R['named'](native.R['word'](state.ring))
    carriers = {u:state.carriers[n] for (u,v),(n,_) in zip(ring,state.ring,strict=True) if v&2}
    return native.State(ring,carriers)


def survey(paths):
    states = [initial(CASES[k][1]) for k in ('A00','A01')]
    seen = {}
    matches = True
    def cyclic(seq):
        return min(seq[i:]+seq[:i] for i in range(len(seq)))
    for k in range(4097):
        if k<=DEPTH:
            # Names may rotate on the exact forward replay. Compare cyclic order including values.
            for state,key in zip(states,('A00','A01'),strict=True):
                matches &= cyclic(projection(state))==cyclic(projection(paths[key][0][-k].before))
        key = tuple(projection(s) for s in states)
        words = [native.R['cyclic'](native.R['word'](s.ring)) for s in states]
        if words[0]!=words[1]:
            return dict(stop='different_port_words',depth=k,words=words,overlap=matches)
        if key in seen:
            return dict(stop='repeated_pair',depth=k,previous=seen[key],overlap=matches)
        if k==4096:
            break
        seen[key] = k
        states = [fresh(native.backward(s)) for s in states]
    return dict(stop='depth_limit',depth=k,overlap=matches)


def older_witness(depth, journal, words):
    paths = {k:history(CASES[k][1],'A',depth) for k in ('A00','A01')}
    earliest = {}
    for k,(steps,tags) in paths.items():
        journal.append(k+'-extension',steps,tags)
        s = steps[-depth]
        l = tags[-depth]['L']
        m = s.i_owner[l]
        earliest[k] = dict(L_input=s.before.carriers[l],L_port=dict(s.before.ring)[l],
                           L_after=s.after_i.carriers[m],L_port_after=dict(s.after_i.ring)[m],
                           word_before=native.R['word'](s.before.ring),word_after=native.R['word'](s.after_i.ring))
    a,b = (paths[k][0][-depth] for k in ('A00','A01'))
    matched = [native.R['cyclic'](native.R['word'](s.before.ring)) for s in (a,b)]==words
    # Additional diagnostic at the first equal-port cut after the older split.
    crosses = []
    for src,dst in [('A00','A01'),('A01','A00')]:
        (ss,st),(ds,dt) = paths[src],paths[dst]
        u,v = ss[-depth],ds[-depth]
        n,m = u.i_owner[st[-depth]['R']],v.i_owner[dt[-depth]['R']]
        altered = swap_impulse(u.after_i,n,v.after_i.carriers[m][1])
        at,out = replay_to_target(native.transport(altered),depth-1)
        crosses.append(dict(src=src,isolated=altered.same(v.after_i),target=at.same(ds[0].before),
                            same_I=out.same(ds[0].after_i),joins=joined(out,'L')))
    # Each cut counted once: I and Q from -depth through -1, ending on the target input.
    single_carrier_cuts = 0
    for t in range(-depth,0):
        u,v = (paths[k][0][t] for k in ('A00','A01'))
        nu,nv = (paths[k][1][t]['R'] for k in ('A00','A01'))
        stages = [(u.after_i,v.after_i,u.i_owner[nu],v.i_owner[nv]),
                  (u.after_q,v.after_q,u.q_owner[u.i_owner[nu]],v.q_owner[v.i_owner[nv]])]
        for x,y,n,m in stages:
            if n==m and y.carriers[m][1]-x.carriers[n][1]==1:
                single_carrier_cuts += swap_impulse(x,n,y.carriers[m][1]).same(y)
    return dict(exact_matches_compact=matched,earliest=earliest,forward=scan(paths,('A00','A01')),
                cuts_after_older_I_through_target=2*depth,only_R_j_plus_one=single_carrier_cuts,
                after_I_same_ring=native.R['equal'](a.after_i.ring,b.after_i.ring),crosses=crosses)


def main(profile,trace):
    paths = {k:history(js,table,DEPTH) for k,(table,js) in CASES.items()}
    journal = Journal()
    for k,(steps,tags) in paths.items():
        journal.append(k,steps,tags)
    primary = scan(paths,('A00','A01'))
    targets = {k:target(steps[0]) for k,(steps,_) in paths.items()}
    changes = disturbances(paths)
    blocked = {k:target(observe(paths[k][0][0].before,'A',clamp=ROOTS['R'])) for k in ('A00','A01')}
    rotations = rotation_controls()
    checks = dict(
        native_replay=len(journal.paths)==5 and all(len(v)==33 for v in journal.paths.values()),
        forecast_operand=bool(primary['R_read_distinct_input']),
        local_input_before_gate=not primary['L_own_tile_input_differs']
            and not primary['L_read_distinct_candidate'] and not primary['L_read_distinct_boolean'],
        first_left_output=primary['L_after_I_differs']==[0]
            and primary['named_ring_after_I_differs']==primary['named_ring_after_Q_differs']==[0],
        native_gate=primary['R_read_distinct_boolean'][-1:]==[0]
            and targets['A00']['joined']==[True,True] and targets['A01']['joined']==[False,False],
        swaps=len(changes)==66 and all(r['isolated'] and r['native_target'] and r['named_I']
            and r['named_QI'] and r['observed_join']==r['predicted_join'] for r in changes),
        blocked_edge=all(v['joined']==[False,False] for v in blocked.values())
            and [next(r['candidate'] for r in v['reads'] if r['owner']==ROOTS['R'])
                 for v in blocked.values()]==[(4,3),(4,4)],
        controls=targets['A10']['joined']==[False,False] and
            all(targets[k]['joined']==[True,True] for k in ('B00','B01')),
        rotations=all(r['same'] for r in rotations))
    extension = {}
    if profile=='deep':
        extension=survey(paths)
        checks['compact_overlap']=extension['overlap']
        if extension['stop']=='different_port_words' and extension['depth']<=64:
            extension['named']=older_witness(extension['depth'],journal,extension['words'])
            named = extension['named']
            checks['extension_replay']=named['exact_matches_compact']
            # Additional diagnostics suggested by the observed older split.
            checks['older_trace_erasure']=(named['after_I_same_ring'] and
                named['only_R_j_plus_one']==named['cuts_after_older_I_through_target'])
            checks['older_cross_intervention']=all(r['isolated'] and r['target'] and r['same_I']
                                                  for r in named['crosses'])
    data = journal.data()
    data.update(impulse_swaps=changes,rotation_controls=rotations,clamped=blocked)
    raw = json.dumps(data,sort_keys=True,separators=(',',':')).encode()
    if trace:
        trace.write_bytes(lzma.compress(raw))
    print(json.dumps(dict(assertions=checks,profile=profile,first_window=primary,targets=targets,
        trace_uncompressed_sha256=sha256(raw).hexdigest(),interned_names=len(journal.names),
        swapped=len(changes),blocked=blocked,extended=extension,rotations_checked=len(rotations),
        rotation_read_orders={k:dict(Counter(str(r['read_atoms']) for r in rotations if r['case']==k))
                              for k in CASES},
        dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    parser.add_argument('--trace',type=Path,help='write reproducible lossless trace.json.xz')
    args=parser.parse_args()
    raise SystemExit(0 if main(args.profile,args.trace) else 1)
