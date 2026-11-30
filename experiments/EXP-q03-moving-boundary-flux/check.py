"""Measure crossings of both moving ends directly from each native half-step."""
import argparse
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
M = runpy.run_path(str(ROOT/'experiments/EXP-q03-collision-counters/check.py'))
REF, A, B, SHOTS = (M[k] for k in ('REF','A','B','SHOTS'))
PRIOR = json.loads((ROOT/'results/RUN-20261130-ce6920661cc0/stdout.txt').read_text())
CUTS = ((0,F(1,3)), (8,F(1,3)))


def regions(state, marks, cut):
    left, right, far = M['hosts'](state, (*marks,cut))
    names = [u for u,_ in state]
    start = names.index(far)
    names = names[start:]+names[:start]
    l, r = names.index(left), names.index(right)
    if not 0 < l <= r or (l == r and M['coordinate'](left,marks[0]) > M['coordinate'](right,marks[1])):
        raise ValueError('Reference cut entered the measured interval')
    return {u:'L' if i < l else 'R' if i > r else 'I' for i,u in enumerate(names)}


def routes(state, half):
    for i,(u,s) in enumerate(state):
        prev, prev_s = state[i-1]
        nxt, next_s = state[(i+1) % len(state)]
        for bit in (A,B):
            if not s & bit:
                continue
            if half == 'Q':
                v = M['PULSE']['frame'](u,nxt) if bit == B else M['PULSE']['frame'](prev,u)
            elif s == A|B:
                v = REF['left'](u) if bit == B else REF['right'](u)
            elif (s,next_s) == (B,A):
                v = REF['join'](u,nxt)
            elif (prev_s,s) == (B,A):
                v = REF['join'](prev,u)
            else:
                v = u
            yield u,v,bit


def crossings(before, after, marks, tick, half, cuts=CUTS):
    maps = [(regions(before,marks,cut), regions(after,marks,cut)) for cut in cuts]
    slots, log = Counter(), []
    for u,v,bit in routes(before,half):
        slots[v,bit] += 1
        primary, alternate = [src[u]+dst[v] for src,dst in maps]
        code = None
        if 'I' in primary or 'I' in alternate:
            assert primary == alternate, 'The cuts disagree at the measured arc'
            if primary != 'II':
                code = primary
        else:
            changes = [x for x in (primary,alternate) if x[0] != x[1]]
            assert len(changes) < 2, 'Both remote cuts see an unresolved exterior transition'
            if changes:
                code = f'cut{cuts[0][0]}/'+primary if primary[0] != primary[1] else f'cut{cuts[1][0]}/'+alternate
        if code:
            log.append([tick,half,bit,code,M['display'](u),M['display'](v)])
    actual = Counter((u,bit) for u,s in after for bit in (A,B) if s & bit)
    assert slots == actual, 'Route map disagrees with material words'
    return log


def measured_period(initial, marks, start, shot, cuts=CUTS):
    # Run the port-only experiment separately to verify every contact operation.
    expected_state, old = M['period'](initial,marks,start,shot)
    state, issued = M['contact'](initial,marks,(B,A),(shot in ('left','both'),shot in ('right','both')),True)
    initial_stock = M['inventory'](initial,marks)[0]
    exchanged = [issued[0],-issued[1]]
    moves, reads = [], []
    net = Counter()
    checked = 0

    def verify():
        nonlocal checked
        n = M['inventory'](state,marks)[0]
        l = exchanged[0]+net['LI']-net['IL']
        r = exchanged[1]+net['IR']-net['RI']
        assert l-r == n-initial_stock, 'Local inventory disagrees with directed crossings'
        checked += 1
        return dict(Q=[l,r],stock=n)

    verify()
    for tick in range(start+1,start+5):
        for half in ('I','Q'):
            after = REF['interact'](state,M['PULSE']['EPS']) if half == 'I' else REF['transport'](state,2)
            changes = crossings(state,after,marks,tick,half,cuts)
            moves.extend(changes)
            net.update(e[3] for e in changes)
            state = after
            verify()
        if tick % 2 == 0:
            state, got = M['contact'](state,marks,(A,B),(True,True),False)
            exchanged[0] -= got[0]
            exchanged[1] += got[1]
            read = verify()
            previous = old['reads'][len(reads)]
            assert got == previous['absorbed'] and exchanged == previous['Q'] and read['stock'] == previous['stock']
            reads.append(read)
    assert REF['equal'](state,expected_state)
    return state,dict(reads=reads,events=moves,checks=checked,net=net,port=exchanged)


def measure(free, path, archived):
    marks = tuple((i,F(x)) for i,x in archived['anchors'])
    assert M['hosts'](free[0],marks) == (path[0],path[-1])
    first, second, histories = {}, {}, []
    remote_moves = Counter()
    count_checks = 0
    for a in SHOTS:
        fork, first[a] = measured_period(free[0],marks,0,a)
        if a == 'both':
            assert M['digest'](fork) == archived['collision_state_after_4F']
        for b in SHOTS:
            _, second[a,b] = measured_period(fork,marks,4,b)
            stages = (first[a],second[a,b])
            old, = [h for h in archived['histories'] if (h['first'],h['second']) == (a,b)]
            assert [s['port'] for s in stages] == [old['Q1'],old['Q2']]
            for s in stages:
                remote_moves.update({k:n for k,n in s['net'].items() if k.startswith('cut')})
                count_checks += s['checks']
            histories.append(dict(first=a,second=b,Q1=M['end'](first[a]),Q2=M['end'](second[a,b]),
                                  stock8=second[a,b]['reads'][-1]['stock']))
    d = [l-r for l,r in zip(M['end'](second['both','left']),M['end'](second['both','right']),strict=True)]
    currents = M['averages'](first,second)
    comparison = {}
    for bias in (v for v in M['DELTAS'] if v > 0):
        item = {}
        for window,key in [('second','second_period_G'),('eight','eight_step_G')]:
            direct = [(F(p)-F(m))/(2*bias) for p,m in zip(currents[str(bias)][window],currents[str(-bias)][window],strict=True)]
            coeff = F(M['FORECAST']['coefficient_of_D_minus_2'][str(bias)][key])
            predicted = [F(1,4)+coeff*(v-2) for v in d]
            item[window] = dict(direct=list(map(str,direct)),predicted=list(map(str,predicted)))
        comparison[str(bias)] = item
    return dict(path=archived['path'],placement=archived['placement'],D=d,J=currents,G=comparison,histories=histories,
                first_collision=first['both'],after_collision={b:second['both',b] for b in ('left','right')},
                remote_cut_transitions=dict(remote_moves),local_balance_checks=count_checks)


def experiment(profile):
    rows, checks = [], {}
    placements = M['PULSE']['PREPS']['placements']
    for placement in (placements if profile == 'deep' else placements[:1]):
        free, paths = M['PREVIOUS']['reference'](placement)
        for label, path in paths.items():
            prior, = [r for r in PRIOR['rows'] if r['placement']==placement['name'] and r['path']==label]
            row = measure(free,path,prior)
            rows.append(row)
            tag = placement['name']+'/'+label
            checks[tag+'/balance'] = row['local_balance_checks']==16*2*11
            checks[tag+'/forecast'] = all(c['direct']==c['predicted'] for v in row['G'].values() for c in v.values())
    return dict(profile=profile,rows=rows,assertions=checks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    out = experiment(parser.parse_args().profile)
    print(json.dumps(out,ensure_ascii=False,separators=(',',':')))
    raise SystemExit(0 if all(out['assertions'].values()) else 1)
