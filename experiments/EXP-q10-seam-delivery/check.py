"""Track the two named carriers across an isolated impulse change and both target orders."""
import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
import sys

import numpy
import scipy

EXPERIMENTS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(EXPERIMENTS / p) for p in ('EXP-q10-veto-lineage', 'EXP-q10-lorentz')]
from native import TABLES, ROOTS, history_from, joined, left_tile, native, observe
from journal import Journal
from seams import decorate, prepare, proposed_writes
from axis import SEPARATION, boost

MOVES = ((0, 0), (1, 1), (0, 1), (1, 0))
PRIMARY = -16


def local(state, tags):
    owner = tags['L']
    nodes, active, carrier = left_tile(state, owner)
    return (owner, tuple(nodes), active, carrier)


def phase(step, tags, after):
    if after:
        return step.after_i, {s:step.i_owner[n] for s,n in tags.items()}
    return step.before, tags


def stamp(t, after):
    return [t, 'after_I' if after else 'before_I']


def early_read(paths, journal, write_t, after_write):
    # Gate each receiver on its own registered event before comparing the two histories.
    readings = []
    for history,tags in paths:
        owner,nodes,active,ej = local(*phase(history[write_t],tags[write_t],after_write))
        word = tuple(v for _,v in nodes)
        bit = bool(dict(nodes)[owner] & 8) or word == (5, 2)
        readings.append(dict(owner=journal.ref(owner), tile=[[journal.ref(n),v] for n,v in nodes],
                             active=active, carrier=ej, bit=bit))
    equal = 0
    for t in range(0, -101, -1):
        for after in ((False,) if t == 0 else (True, False)):
            values = [local(*phase(h[t], tags[t], after)) for h,tags in paths]
            if values[0] != values[1]:
                return dict(cut=stamp(write_t,after_write),nearest_difference=stamp(t,after),
                            equal_following_cuts=equal,readings=readings)
            equal += 1
    raise ValueError('Pilot local contrast absent in registered search window')


def replace_j(state, owner, impulse):
    carriers = state.carriers.copy()
    carriers[owner] = (carriers[owner][0], impulse)
    return native.State(state.ring, carriers)


def paired_cut(state, tags, other, other_tags):
    right = tags['R']
    impulse = state.carriers[right][1]
    other_impulse = other.carriers[other_tags['R']][1]
    own = local(state, tags)
    return dict(local_equal=own == local(other, other_tags),
                right_outside_tile=all(n != right for n,_ in own[1]),
                only_right_j=(tags == other_tags and abs(impulse-other_impulse) == 1
                              and replace_j(state,right,other_impulse).same(other)))


def target_orders(step):
    # The archived independent two-write routine indexes the ring starting at atom 0.
    state = step.before
    start = next(i for i,(n,_) in enumerate(state.ring) if n == ('atom',0))
    ring = state.ring[start:] + state.ring[:start]
    if [n for n,_ in ring] != [('atom',i) for i in range(6)]:
        raise ValueError('Unexpected named target layout')
    aligned = native.State(ring,state.carriers.copy())
    pts = [(0.,0.), (0.,SEPARATION)]
    report = []
    for b in (-.5,.5):
        times = [float((boost(b) @ point)[0]) for point in pts]
        order = sorted(range(2),key=times.__getitem__)
        output = native.State(*proposed_writes(aligned,TABLES['A'],order))
        report.append(dict(boost=b,order=''.join('LR'[i] for i in order),delta_t=times[1]-times[0],
                           named_I=output.same(step.after_i),named_QI=native.transport(output).same(step.after_q),
                           joins=[joined(output,s) for s in ('L','R')]))
    ring, _ = proposed_writes(aligned,TABLES['A'],[0],common_gate=False)
    own_join = native.R['join'](('atom',2),('atom',3)) in dict(ring)
    return report,own_join


def continuation(paths, source, dest, cut, journal=None, key=None):
    src, st = paths[source]
    dst, dt = paths[dest]
    other, ot = paths[1-dest]
    tags = st[cut].copy()
    owner = tags['R']
    old_j = src[cut].before.carriers[owner][1]
    new_j = dst[cut].before.carriers[dt[cut]['R']][1]
    state = replace_j(src[cut].before, owner, new_j)
    isolated = (state.same(dst[cut].before) and tags == dt[cut]
                and native.R['equal'](state.ring,src[cut].before.ring)
                and (new_j == old_j) == (source == dest))
    steps, names, cuts = {}, {}, []
    replay = True
    for t in range(cut,1):
        step = observe(state,'A')
        steps[t], names[t] = step,tags
        replay &= (state.same(dst[t].before) and step.after_i.same(dst[t].after_i)
                   and step.after_q.same(dst[t].after_q) and tags == dt[t])
        for after in ((False,True) if t<0 else (False,)):
            cuts.append(paired_cut(*phase(step,tags,after),*phase(other[t],ot[t],after)))
        middle = {s:step.i_owner[n] for s,n in tags.items()}
        tags = {s:step.q_owner[n] for s,n in middle.items()}
        state = step.after_q
    if journal is not None:
        journal.append(key,steps,names)
    step = steps[0]
    first_output = local(*phase(step,names[0],True)) != local(*phase(other[0],ot[0],True))
    left_name_after_I = step.i_owner[names[0]['L']]
    local_receipt = left_name_after_I == native.R['join'](('atom',2),('atom',3))
    orders,own = target_orders(step)
    return dict(source=source,continuation=dest,cut=cut,actual_j=[old_j,new_j],
                total_impulse_change=steps[cut].before.totals()[1]-src[cut].before.totals()[1],
                isolated=isolated,replay=replay,cuts=len(cuts),
                equal_local=sum(v['local_equal'] for v in cuts),
                only_right_j=sum(v['only_right_j'] for v in cuts),
                right_outside=sum(v['right_outside_tile'] for v in cuts),
                differing_left_output_after_I=first_output, local_receipt=local_receipt,
                left_owner_after_I=left_name_after_I,
                target_reads=[dict(side=next(s for s,n in ROOTS.items() if n==r['owner']),
                                   candidate=r['candidate'],eligible=r['eligible']) for r in step.reads],
                joined=[joined(step.after_i,s) for s in ('L','R')],orders=orders,own_only_join=own)


def holds(row):
    outcome = row['continuation'] == 0
    return (row['isolated'] and row['replay'] and row['differing_left_output_after_I']
            and row['local_receipt'] == outcome and row['joined'] == [outcome,outcome] and row['own_only_join']
            and row['cuts'] == 1-2*row['cut'] == row['equal_local'] == row['only_right_j'] == row['right_outside']
            and [v['order'] for v in row['orders']] == ['LR','RL']
            and all(v['named_I'] and v['named_QI'] and v['joins']==row['joined'] for v in row['orders']))


def main(profile, trace):
    journal = Journal()
    results = {}
    checks = {}
    repeats = []
    for mask,expected_cut,expected_equal in [(5,[-64,'before_I'],128),(3,[-99,'after_I'],197)]:
        paths = [history_from(prepare(decorate(mask,5),[(3,0),(3,r)]),'A',100) for r in (0,1)]
        for i,(steps,tags) in enumerate(paths):
            journal.append(f'{mask}5-original-{i}',steps,tags)
        early = early_read(paths,journal,expected_cut[0],expected_cut[1] == 'after_I')
        primary = [continuation(paths,s,d,PRIMARY,journal,f'{mask}5-{s}to{d}') for s,d in MOVES]
        bits = [v['bit'] for v in early['readings']]
        checks[f'{mask}5_early'] = (early['cut']==early['nearest_difference']==expected_cut and early['equal_following_cuts']==expected_equal
                                     and bits == [True,False])
        checks[f'{mask}5_four_moves'] = all(holds(row) for row in primary)
        correct = [bits[s] == row['joined'][0] for (s,_),row in zip(MOVES,primary,strict=True)]
        checks[f'{mask}5_frozen_record'] = correct == [True,True,False,False]
        extra = []
        if profile == 'deep':
            extra = [continuation(paths,s,1-s,t) for t in range(PRIMARY,1) for s in (0,1)]
            checks[f'{mask}5_all_cuts'] = len(extra)==34 and all(holds(row) for row in extra)
            repeats.extend(dict(mask=[mask,5],**row) for row in extra)
        results[f'{mask},5'] = dict(early=early,primary=primary,frozen_record_correct=correct,
                                    crossed_cuts_checked=len(extra))
    data = {**journal.data(), 'crossed_cuts':repeats}
    encoded = json.dumps(data,sort_keys=True,separators=(',',':')).encode()
    if trace is not None:
        trace.write_bytes(lzma.compress(encoded))
    print(json.dumps(dict(assertions=checks,results=results,trace_sha256=sha256(encoded).hexdigest(),
                          dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.add_argument('--trace',type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if main(args.profile,args.trace) else 1)
