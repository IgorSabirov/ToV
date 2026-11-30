"""Read a stored arithmetic gate after erasing the source bit and impulse."""
import argparse
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
import sys

import numpy
import scipy

EXPERIMENTS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(EXPERIMENTS / name) for name in (
    'EXP-q10-veto-lineage', 'EXP-q10-veto-arrival', 'EXP-q10-local-arrival')]
from native import ROOTS, native, prep
from ordered import ordered_step
from arrival import owners_at_Q

MASKS = (1, 5)
IMPULSES = range(-2, 3)
MODES = ('receipt', 'off', 'always')
ORDERS = ('LR', 'RL')
SOURCE, READER = ROOTS['R'], ROOTS['L']
RECEIVE_AT = native.R['join'](native.R['right'](('atom', 3)), native.R['left'](('atom', 4)))


def a2(word):
    return int(bool(word & 4))


def named_snapshot(state):
    # Canonicalise only the arbitrary starting vertex of the oriented ring.
    start = min(range(len(state.ring)), key=lambda i: state.ring[i][0])
    cycle = state.ring[start:] + state.ring[:start]
    return dict(ring=cycle, carriers=sorted(state.carriers.items()), totals=state.totals())


def neighbours(state, source):
    cycle = [node for node, _ in state.ring]
    i = cycle.index(source)
    return cycle[i-1], cycle[(i+1) % len(cycle)]


def write_pair(state, pair, swap):
    first, second = pair
    words = dict(state.ring)
    delta = (words[first] ^ words[second]) & 4 if swap else 0
    ring = tuple((node, word ^ delta if node in pair else word) for node, word in state.ring)
    return native.State(ring, state.carriers.copy())


def erase_source(state, source):
    ring = tuple((n, w & ~4 if n == source else w) for n, w in state.ring)
    carried = state.carriers.copy()
    carried[source] = (carried[source][0], 0)
    return native.State(ring, carried)


def gate_entry(log):
    entry, = (g for block in log for g in block['gates'] if g['side'] == 'R')
    return entry


def local_read(state, owner):
    return a2(dict(state.ring)[owner])


def compare_support(before, after):
    names_before = tuple((n,0) for n,_ in before.ring)
    names_after = tuple((n,0) for n,_ in after.ring)
    if not native.R['equal'](names_before, names_after):
        raise ValueError('Unexpected change in the oriented ring')
    words_after = dict(after.ring)
    return {n: w ^ words_after[n] for n,w in before.ring if w != words_after[n]}


def run(start, mode, order):
    pair = neighbours(start, SOURCE)
    if [local_read(start, n) for n in pair] != [1, 0]:
        raise ValueError('Expected one prepared quantum on the source neighbours')
    staged = []

    def on_gate(side, eligible):
        if side == 'R':
            exchange = mode == 'always' or (mode == 'receipt' and not eligible)
            staged.append((write_pair(start, pair, exchange), exchange))

    # The callback stages the writer at the actual predicate evaluation. The log
    # and the separate free run below are used only to audit that event.
    held, _, held_log = ordered_step(start, ROOTS, order, True, on_gate=on_gate)
    (written, exchange), = staged
    _, _, free_log = ordered_step(start, ROOTS, order, False)
    historical = gate_entry(free_log)
    clamped = gate_entry(held_log)
    before_bit = local_read(start, SOURCE)
    before_e, before_j = start.carriers[SOURCE]
    candidate = [before_e+1, before_j+1+2*before_bit]
    if not (held.same(start) and candidate == historical['candidate'] == clamped['candidate']
            and historical['eligible'] == clamped['eligible'] == (candidate[0] > abs(candidate[1]))
            and historical['used'] == historical['eligible'] and not clamped['used']):
        raise ValueError('Gate audit failed')
    if not (write_pair(written, pair, exchange).same(held)
            and compare_support(held, written) == ({n:4 for n in pair} if exchange else {})
            and written.carriers == held.carriers and written.totals() == held.totals()):
        raise ValueError('Write support, inverse or conservation failure')

    erased = erase_source(written, SOURCE)
    if not (compare_support(written, erased) == ({SOURCE:4} if before_bit else {})
            and erased.carriers == {**written.carriers, SOURCE:(before_e,0)}):
        raise ValueError('Source reset changed other degrees of freedom')
    e0, p0 = written.totals()
    if erased.totals() != (e0-before_bit, p0-before_bit-before_j):
        raise ValueError('Source reset budget mismatch')
    after = native.transport(erased)
    movement = owners_at_Q(erased, after)
    owner, _ = movement[(READER, 2)]
    if owner != RECEIVE_AT or after.totals() != erased.totals():
        raise ValueError('Unexpected receipt event or transport budget')
    bit = local_read(after, owner)
    cuts = {k:named_snapshot(s) for k,s in (
        ('start', start), ('held', held), ('written', written), ('reset', erased), ('Q0', after))}
    return dict(cuts=cuts, neighbours=pair, exchanged=exchange, receiver=owner, bit=bit,
                receiver_word=dict(after.ring)[owner], receiver_register=after.carriers[owner],
                natural=historical['eligible'], held_gates=held_log, free_gates=free_log)


def group_audit(runs, left, mode, cut):
    # Compare complete states rather than just the local readout or its hash.
    states = {0:{}, 1:{}}
    counts = {0:0, 1:0}
    for row in runs:
        if row['left'] != left or row['mode'] != mode or row['order'] != 'LR':
            continue
        answer = int(row['natural'])
        state = row['cuts'][cut]
        states[answer][json.dumps(state, sort_keys=True)] = state
        counts[answer] += 1
    classes = len(states[0].keys() | states[1].keys())
    differences = None
    if len(states[0]) == len(states[1]) == 1:
        yes, = states[1].values()
        no, = states[0].values()
        same_cycle = [n for n,_ in yes['ring']] == [n for n,_ in no['ring']]
        if same_cycle and yes['carriers']==no['carriers'] and yes['totals']==no['totals']:
            differences = [[n,x,y] for (n,x),(_,y) in zip(yes['ring'], no['ring'], strict=True) if x!=y]
    return dict(histories_by_answer=counts, classes=classes, differences=differences)


def main(profile, trace):
    runs, matrix, groups = [], [], []
    rotations = 0
    for lm, rm, j in product(MASKS, MASKS, IMPULSES):
        initial = prep['prepare'](prep['decorate'](lm,rm), [(3,0),(3,j)])
        scores = {}
        for mode in MODES:
            pair = []
            for order in ORDERS:
                row = run(initial, mode, order)
                row.update(left=lm, right=rm, j=j, mode=mode, order=order)
                runs.append(row)
                pair.append(row)
                if profile == 'deep':
                    for shift in range(1, len(initial.ring)):
                        rotated = native.State(initial.ring[shift:]+initial.ring[:shift], initial.carriers.copy())
                        other = run(rotated, mode, order)
                        if other['cuts'] != row['cuts'] or other['receiver'] != row['receiver'] or other['bit'] != row['bit']:
                            raise ValueError('Ring-origin dependence')
                        rotations += 1
            if any(pair[0][f] != pair[1][f] for f in ('cuts','natural','bit','receiver','neighbours','exchanged')):
                raise ValueError('Different named states or readouts in the two schedules')
            scores[mode] = pair[0]['bit']
        matrix.append(dict(left=lm,right=rm,j=j,candidate=gate_entry(pair[0]['free_gates'])['candidate'],
                           natural=int(pair[0]['natural']),bits=scores))
    for left,mode,cut in product(MASKS,MODES,('reset','Q0')):
        grouped = group_audit(runs,left,mode,cut)
        diff = grouped['differences']
        if mode == 'receipt':
            grouped['matches_plan'] = (grouped['classes']==2 and diff is not None and len(diff)==2
                and all(x^y==4 for _,x,y in diff)
                and (cut!='reset' or {n for n,_,_ in diff}=={('atom',4),('atom',0)}))
        else:
            grouped['matches_plan'] = grouped['classes']==1
        groups.append(dict(left=left,mode=mode,cut=cut,**grouped))
    scores = {o:{m:sum(r['bit']==r['natural'] for r in runs if r['order']==o and r['mode']==m)
                 for m in MODES} for o in ORDERS}
    controls = all(r['bits']['off']==1 and r['bits']['always']==0 for r in matrix)
    forecast = all(r['natural']==r['bits']['receipt']==int(r['right']==1 or r['j']<=0) for r in matrix)
    payload = json.dumps(dict(format=1,trajectories=runs),sort_keys=True,separators=(',',':')).encode()
    if trace:
        trace.write_bytes(lzma.compress(payload))
    deltas = {(r['right'],r['j']):[b-a for a,b in zip(r['cuts']['written']['totals'],r['cuts']['reset']['totals'])]
              for r in runs}
    print(json.dumps(dict(assertions=dict(all_physical_runs=len(runs)==120,both_orders_agree=True,
                     budgets_and_source_erasure=True,full_state_classes=all(g['matches_plan'] for g in groups),control_rows=controls),
                     verdict='supported' if forecast else 'refuted',forecast_met=forecast,
                     scores_by_order=scores,matrix=matrix,full_state_groups=groups,
                     reset_changes=[dict(right=m,j=j,delta=delta) for (m,j),delta in deltas.items()],
                     rotation_checks=rotations,trace_sha256=sha256(payload).hexdigest(),
                     dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__}),indent=2))
    return controls and len(runs)==120 and all(g['matches_plan'] for g in groups)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.add_argument('--trace',type=Path)
    args=parser.parse_args()
    raise SystemExit(0 if main(args.profile,args.trace) else 1)
