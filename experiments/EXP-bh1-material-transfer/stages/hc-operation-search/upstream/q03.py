"""Follow two fixed binary addresses through native R130 rewrites and count local transfers."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
PREVIOUS = runpy.run_path(str(ROOT/'experiments/EXP-q03-split-reservoir/check.py'))
PULSE = PREVIOUS['PULSE']
REF = PREVIOUS['REF']
SHOTS = PREVIOUS['SHOTS']
DELTAS = PREVIOUS['DELTAS']
FORECAST = json.loads((ROOT/'experiments/EXP-q03-split-reservoir/second_period_forecast.json').read_text())
ARCHIVE = json.loads((ROOT/FORECAST['existing_run']).read_text())
HALF = F(1, 2)
A, B = 4, 8


def anchor(name, x):
    tag, *parts = name
    if tag == 'atom':
        return parts[0], x
    if tag == 'v':
        return anchor(parts[0], 2*x) if x < HALF else anchor(parts[1], 2*x-1)
    return anchor(parts[0], (x+(tag == 'r'))/2)


@cache
def coordinate(name, mark):
    tag, *parts = name
    if tag == 'atom':
        return mark[1] if parts[0] == mark[0] else None
    if tag == 'v':
        l, r = (coordinate(child, mark) for child in parts)
        if l is not None and r is not None:
            raise ValueError('Overlapping named children')
        if l is not None:
            return l/2
        return None if r is None else (1+r)/2
    x = coordinate(parts[0], mark)
    if x is None or (x >= HALF) != (tag == 'r'):
        return None
    return 2*x-(tag == 'r')


def hosts(state, marks):
    result = []
    for mark in marks:
        hit, = [u for u, _ in state if coordinate(u, mark) is not None]
        if anchor(hit, coordinate(hit, mark)) != mark:
            raise AssertionError('Local address did not round-trip')
        result.append(hit)
    return tuple(result)


@cache
def display(name):
    tag, *parts = name
    if tag == 'atom':
        return str(parts[0])
    return tag+'('+','.join(display(u) for u in parts)+')'


def digest(state):
    # Each record includes the successor, so rotation preserves the digest and rewiring changes it.
    records = [(display(u), s, display(v)) for (u,s),(v,_) in zip(state,state[1:]+state[:1],strict=True)]
    return sha256(repr(sorted(records)).encode()).hexdigest()


def inventory(state, marks):
    l, r = hosts(state, marks)
    order = [u for u,_ in state]
    i, j = order.index(l), order.index(r)
    span = (j-i) % len(state)+1
    if l == r and coordinate(l, marks[0]) > coordinate(r, marks[1]):
        span = len(state)
    stock = sum((state[(i+k) % len(state)][1] & (A|B)).bit_count() for k in range(span))
    return stock, sum((s & (A|B)).bit_count() for _,s in state), span


def contact(state, marks, bits, enabled, write):
    owners = hosts(state, marks)
    old = dict(state)
    counts = []
    for u, bit, allow in zip(owners, bits, enabled, strict=True):
        occupied = bool(old[u] & bit)
        counts.append(int(allow and (not occupied if write else occupied)))
    for u, bit, change in zip(owners, bits, counts, strict=True):
        if change:
            old[u] = old[u] | bit if write else old[u] & ~bit
    return tuple((u,old[u]) for u,_ in state), counts


def collision_events(state, middle, tick, marks):
    mid = dict(middle)
    before, after = hosts(state, marks), hosts(middle, marks)
    events = []
    for (u,s),(v,t) in zip(state, state[1:]+state[:1], strict=True):
        if (s,t) == (B,A):
            inputs, outputs = [u,v], [REF['join'](u,v)]
            assert mid[outputs[0]] == A|B
        elif s == A|B:
            inputs, outputs = [u], [REF['left'](u),REF['right'](u)]
            assert [mid[z] for z in outputs] == [B,A]
        else:
            continue
        events.append(dict(tick=tick,inputs=list(map(display,inputs)),outputs=list(map(display,outputs)),
                           ports_before=[i for i,u in enumerate(before) if u in inputs],
                           ports_after=[i for i,u in enumerate(after) if u in outputs]))
    return events


def period(initial, marks, start, command):
    n0, total0, _ = inventory(initial, marks)
    requested = (command in ('left','both'),command in ('right','both'))
    state, emitted = contact(initial, marks, (B,A), requested, True)
    absorbed = [0,0]
    reads, events = [], []
    for tick in range(start+1, start+5):
        middle = REF['interact'](state, PULSE['EPS'])
        events.extend(collision_events(state, middle, tick, marks))
        state = REF['transport'](middle, 2)
        if tick % 2:
            continue
        owners = hosts(state, marks)
        state, got = contact(state, marks, (A,B), (True,True), False)
        absorbed = [p+q for p,q in zip(absorbed,got,strict=True)]
        l, r = emitted[0]-absorbed[0], absorbed[1]-emitted[1]
        n, total, span = inventory(state, marks)
        assert l-r == total-total0, 'Whole-ring inventory violated'
        reads.append(dict(tick=tick,ports=list(map(display,owners)),span=span,stock=n,absorbed=got,
                          Q=[l,r],local_residual=l-r-(n-n0)))
    return state, dict(command=command,stock_at_start=n0,emitted=emitted,reads=reads,events=events)


def end(ledger):
    return ledger['reads'][-1]['Q']


def averages(first, second):
    currents = {}
    for d in DELTAS:
        law = PREVIOUS['weights'](d,'independent')
        sums = {'second':[F(0),F(0)],'eight':[F(0),F(0)]}
        mass = F(0)
        for a in SHOTS:
            for b in SHOTS:
                weight = law[a]*law[b]
                mass += weight
                for side in (0,1):
                    inc = end(second[a,b])[side]
                    sums['second'][side] += weight*inc/4
                    sums['eight'][side] += weight*(end(first[a])[side]+inc)/8
        assert mass == 1
        currents[str(d)] = {k:list(map(str,vals)) for k,vals in sums.items()}
    return currents


def measure(free, path, previous_blocks):
    marks = (anchor(path[0],F(1,3)),anchor(path[-1],F(2,3)))
    assert hosts(free[0],marks) == (path[0],path[-1])
    first, second, forks = {}, {}, {}
    archive_matches = True
    for a in SHOTS:
        fork, first[a] = period(free[0],marks,0,a)
        forks[a] = digest(fork)
        if a != 'both':
            assert REF['equal'](fork,free[4]) and hosts(fork,marks) == (path[0],path[-1])
        for b in SHOTS:
            _, second[a,b] = period(fork,marks,4,b)
            assert digest(fork) == forks[a], 'A continuation mutated its common fork'
            if a != 'both' and b != 'both':
                for i, cmd, ledger in [(0,a,first[a]),(1,b,second[a,b])]:
                    observed = [read['Q']+[read['stock']] for read in ledger['reads']]
                    archive_matches &= observed == previous_blocks[i][cmd]['counts']
    d_values = [left-right for left,right in zip(end(second['both','left']),end(second['both','right']),strict=True)]
    currents = averages(first,second)
    compare = {}
    for d in (x for x in DELTAS if x > 0):
        coeff = FORECAST['coefficient_of_D_minus_2'][str(d)]
        item = {}
        for window, key in [('second','second_period_G'),('eight','eight_step_G')]:
            direct = [(F(p)-F(m))/(2*d) for p,m in zip(currents[str(d)][window],currents[str(-d)][window],strict=True)]
            predicted = [F(FORECAST['baseline_G'])+F(coeff[key])*(v-FORECAST['D_for_baseline_G']) for v in d_values]
            item[window] = dict(direct=list(map(str,direct)),predicted=list(map(str,predicted)))
        compare[str(d)] = item
    histories = []
    residuals = Counter()
    max_residual = 0
    for a in SHOTS:
        for b in SHOTS:
            ledgers = (first[a],second[a,b])
            series = [v['local_residual'] for ledger in ledgers for v in ledger['reads']]
            residuals.update(series)
            max_residual = max(max_residual, *map(abs,series))
            histories.append(dict(first=a,second=b,Q1=end(first[a]),Q2=end(second[a,b]),
                                  residuals=series,stock8=second[a,b]['reads'][-1]['stock']))
    return dict(anchors=[[i,str(x)] for i,x in marks],collision_state_after_4F=forks['both'],
                first_collision=first['both'],after_collision={b:second['both',b] for b in ('left','right')},
                D=d_values,J=currents,G=compare,histories=histories,local_residual_counts=dict(residuals),
                max_abs_local_residual=max_residual,matched_archived_free_shots=archive_matches)


def experiment(profile):
    rows, checks = [], {}
    placements = PULSE['PREPS']['placements']
    for placement in (placements if profile == 'deep' else placements[:1]):
        free, paths = PREVIOUS['reference'](placement)
        archived, = [r for r in ARCHIVE['rows'] if r['placement'] == placement['name']]
        for label,path in paths.items():
            row = measure(free,path,archived['path'][label]['blocks_from_free_snapshot'])
            row.update(placement=placement['name'],path=label)
            rows.append(row)
            k = placement['name']+'/'+label
            checks[k+'/old_controls'] = row['matched_archived_free_shots']
            checks[k+'/all_histories'] = len({(h['first'],h['second']) for h in row['histories']}) == 16
            checks[k+'/forecast'] = all(
                v['direct'] == v['predicted'] for bias in row['G'].values() for v in bias.values())
            checks[k+'/all_local_balances_recorded'] = sum(row['local_residual_counts'].values()) == 64
    return dict(profile=profile,rows=rows,assertions=checks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    result = experiment(parser.parse_args().profile)
    print(json.dumps(result,ensure_ascii=False,separators=(',',':')))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
