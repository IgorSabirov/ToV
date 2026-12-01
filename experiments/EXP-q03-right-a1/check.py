"""Cross a single register at the right end of two archived Q4 snapshots."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
LOCAL = runpy.run_path(str(ROOT / 'experiments/EXP-q03-before-i4/check.py'))
M, REF, BIT, EPS = (LOCAL[k] for k in ('M', 'REF', 'BIT', 'EPS'))
FLUX = BIT['FLUX']
A, B = M['A'], M['B']
ARCHIVE = json.loads((ROOT / 'closure/inputs/marked_circle_source23.json').read_text())
CUTS = ((6, Fraction(1, 3)), (12, Fraction(1, 3)))


def snapshots():
    prep, = [p for p in BIT['SWEEP']['DESIGN']['placements'] if p['name'] == 'reference']
    _, paths = M['PREVIOUS']['reference'](prep)
    path = paths['intact']
    marks = tuple(M['anchor'](u, Fraction(x)) for u, x in zip(
        (path[0], path[-1]), BIT['SWEEP']['DESIGN']['baseline_address'], strict=True))
    atom23 = ('atom', 23)
    for phase in ('initial', 'after_initial_I'):
        state = M['PULSE']['prepare'](prep)
        for half in ('initial', 'after_initial_I'):
            if phase == half:
                assert dict(state)[atom23] == 0
                state = tuple((u, 1 if u == atom23 else s) for u, s in state)
            if half == 'initial':
                state = REF['interact'](state, EPS)
        state = REF['transport'](state, 2)
        for tick in range(1, 5):
            state = REF['forward'](state, EPS)
            if tick == 2:
                state, got = M['contact'](state, marks, (A, B), (True, True), False)
                assert got == [0, 0]
        archive = ARCHIVE['cases']['reference']['arms'][phase]
        assert M['digest'](state) == archive['q4_digest']
        assert BIT['arc'](state, marks) == archive['q4_path']
        state, got = M['contact'](state, marks, (A, B), (True, True), False)
        assert got == archive['q4_absorptions'] == [0, 0]
        yield phase, state, marks, archive


def detector_trace(state, marks):
    """Follow actual channel-two transports by identity, including the pre-existing background."""
    labels = {(u, b): 'background/' + M['display'](u) + '/' + str(b)
              for u, s in state for b in (A, B) if s & b}
    trace, detected = [], []
    for tick in range(5, 13):
        if tick in (5, 9):
            enabled = (True, tick == 5)
            owners = M['hosts'](state, marks)
            state, issued = M['contact'](state, marks, (B, A), enabled, True)
            assert issued == list(map(int, enabled))
            for u, b, side, ok in zip(owners, (B, A), ('L', 'R'), enabled, strict=True):
                if ok:
                    assert (u, b) not in labels
                    labels[u, b] = f'{side}{tick-1}'
        for half in ('I', 'Q'):
            after = REF['interact'](state, EPS) if half == 'I' else REF['transport'](state, 2)
            moved = {(v, b): labels[u, b] for u, v, b in FLUX['routes'](state, half)}
            assert len(moved) == len(labels)
            assert moved.keys() == {(u, b) for u, s in after for b in (A, B) if s & b}
            state, labels = after, moved
            left, right = M['hosts'](state, marks)
            reading = dict(tick=tick, half=half, left=M['display'](left), right=M['display'](right),
                           positions={tag: M['display'](u) for (u, _), tag in labels.items()
                                      if not tag.startswith('background/')})
            if (tick, half) in ((5, 'Q'), (6, 'I')):
                reading['words_at_21'] = LOCAL['local_layout'](state)
            trace.append(reading)
        if tick % 2 == 0:
            owners = M['hosts'](state, marks)
            absorbed = [labels.pop((u, b), None) for u, b in zip(owners, (A, B), strict=True)]
            state, got = M['contact'](state, marks, (A, B), (True, True), False)
            assert got == [int(tag is not None) for tag in absorbed]
            detected.append(absorbed)
    return state, trace, detected


def trial(snapshot, marks, toggle):
    _, right = M['hosts'](snapshot, marks)
    word = dict(snapshot)[right]
    state = tuple((u, s ^ int(toggle) if u == right else s) for u, s in snapshot)
    assert [u for u, _ in state] == [v for v, _ in snapshot]
    edits = [[M['display'](u), old, new]
             for (u, old), (_, new) in zip(snapshot, state, strict=True) if old != new]
    assert edits == ([[M['display'](right), word, word ^ 1]] if toggle else [])
    assert M['hosts'](snapshot, marks) == M['hosts'](state, marks)
    path = BIT['arc'](state, marks)
    assert len(path) == 3
    end, trace, detected = detector_trace(state, marks)
    reads, shots = [], []
    balance = 0
    for start, command in ((4, 'both'), (8, 'left')):
        after, flux = FLUX['measured_period'](state, marks, start, command, CUTS)
        port_after, ports = M['period'](state, marks, start, command)
        assert REF['equal'](after, port_after)
        balance += flux['checks']
        shots.append(ports['emitted'])
        for p, f in zip(ports['reads'], flux['reads'], strict=True):
            assert p['stock'] == f['stock']
            reads.append(dict(tick=p['tick'], absorbed=p['absorbed'], stock=f['stock'], boundary_counts=f['Q']))
        state = after
    assert balance == 22 and shots == [[1, 1], [1, 0]]
    assert REF['equal'](state, end)
    assert [[int(x is not None) for x in pair] for pair in detected] == [r['absorbed'] for r in reads]
    return dict(edits=edits, right_word=path[-1][1], q4_path=path, reads=reads, emitted=shots,
                detected=detected, trace=trace, balance_checks=balance, final_digest=M['digest'](state))


def run(profile):
    cases, checks = {}, {}
    for phase, snapshot, marks, archive in snapshots():
        rows = {}
        for arm, toggle in [('control', False), ('crossed', True)]:
            row = trial(snapshot, marks, toggle)
            if profile == 'deep':
                k = len(snapshot) // 2
                checks[f'{phase}/{arm}/rotation'] = row == trial(snapshot[k:] + snapshot[:k], marks, toggle)
            rows[arm] = row
        checks[phase + '/archive'] = all(rows['control'][k] == archive[k]
                                          for k in ('q4_path', 'emitted', 'reads', 'final_digest'))
        checks[phase + '/snapshot'] = M['digest'](snapshot) == archive['q4_digest']
        cases[phase] = dict(q4_digest=archive['q4_digest'], branches=rows)
    comparisons = {}
    for phase, other in [('initial', 'after_initial_I'), ('after_initial_I', 'initial')]:
        crossed = cases[phase]['branches']['crossed']
        opposite = cases[other]['branches']['control']
        own = cases[phase]['branches']['control']
        comparisons[phase] = {}
        for label, target in [('opposite', opposite), ('own', own)]:
            comparisons[phase][label] = {k: [r[k] for r in crossed['reads']] == [r[k] for r in target['reads']]
                                         for k in ('tick', 'absorbed', 'stock', 'boundary_counts')}
    exchange = all(all(c['opposite'][k] for k in ('tick', 'absorbed', 'stock')) for c in comparisons.values())
    return dict(profile=profile, cases=cases, comparisons=comparisons, full_exchange=exchange, assertions=checks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', required=True, choices=['fast', 'deep'])
    report = run(parser.parse_args().profile)
    print(json.dumps(report, ensure_ascii=False, separators=(',', ':'), sort_keys=True))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
