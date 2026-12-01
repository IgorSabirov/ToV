"""Translation-invariant candidate. The release rule has no material mark, clock or n parameter."""
import json
from itertools import product

import independent_preserved as coordinates
from nonabsorbing import ex, run

MODES = ('on', 'source_off', 'signal_off', 'reader_off', 'no_aux', 'old_inlet_off',
         'W_off', 'release_off', 'new_inlet_off', 'at_hit_source_off', 'at_hit_signal_off')


def named_release(ring, _mark, enabled=True):
    size = len(ring)
    flipped = []
    output = []
    for i, (node, word) in enumerate(ring):
        has_signal = any(offset % size and ring[(i + offset) % size][1] & 8 for offset in (2, 3))
        flip = enabled and word & 12 == 12 and has_signal
        if flip:
            flipped.append(node)
        output.append((node, word ^ int(bool(flip))))
    return tuple(output), tuple(flipped), bool(flipped)


def coordinate_release(state, enabled, offsets=(2, 3)):
    if not enabled:
        return
    occupied = {j for j, (w, _) in enumerate(state) if w & 8}
    size = len(state)
    for j, (w, marks) in enumerate(state):
        seen = {((j + q) % size) for q in offsets} - {j}
        if w & 4 and j in occupied and seen & occupied:
            state[j] = (w ^ 1, marks)


def quiet_windows(n):
    observations = []
    def record(ring, mark, enabled):
        if len(observations) in (0, 2, 4):
            node = ex.origin(ring, 4)
            i = [v for v, _ in ring].index(node)
            observations.append([ring[(i + j) % len(ring)][1] for j in range(-3, 4)])
        else:
            observations.append(None)
        return named_release(ring, mark, enabled)
    run(n, 'on', release=record)
    return [v for v in observations[:5] if v]


def main():
    recurrence = {}
    comparisons = cuts = renamed = 0
    for n in range(5, 17):
        runs = {}
        for mode in MODES:
            trial = run(n, mode, release=named_release)
            trace, event = coordinates.simulate(n, mode, coordinate_release)
            assert trace == trial['trace'] and event == trial['at_arrival']
            runs[mode] = trial
            comparisons += 1
            cuts += len(trace)
            if n in (5, 8, 12):
                for i in range(n):
                    assert trial == run(n, mode, [57 - 7*j for j in range(n)], i, named_release)
                    renamed += 1
        recurrence[n] = runs
    extra = []
    for n in range(17, 65):
        for mode in ('on', 'new_inlet_off', 'at_hit_source_off', 'at_hit_signal_off'):
            trace, event = coordinates.simulate(n, mode, coordinate_release)
            assert [v['t'] for v in trace if v['new_O1']] == ([n-2] if mode == 'on' else [])
            assert event['companion_before'] and event['companion_after'] and event['separate_owners']
            assert event['permission_after'] == (mode != 'at_hit_signal_off')
            assert event['source_after'] == (mode in ('new_inlet_off', 'at_hit_signal_off'))
        extra.append([n, n - 2])
    windows = {n: quiet_windows(n) for n in range(5, 17)}
    for n in range(8, 17):
        assert [row[1:6] for row in windows[n]] == [[0, 0, 12, 1, 2]] * 3
        assert [row[-1] for row in windows[n]] == [0, 1, 8]
    truth = []
    for source, signal in product((0,1), repeat=2):
        words = (8 + 4*source, 0, 0, 8*signal, 0, 0, 0, 0)
        ring = ex.r.named(words)
        result, _, _ = named_release(ring, None)
        assert named_release(result, None)[0] == ring
        truth.append([source, signal, result[0][1]&1])
    assert truth == [[0,0,0], [0,1,0], [1,0,0], [1,1,1]]
    variants = {}
    for offsets in ((2,), (3,), (2,3)):
        def cut(state, enabled):
            coordinate_release(state, enabled, offsets)
        observations = {}
        for n in (5, 8, 12, 16):
            trace, event = coordinates.simulate(n, 'on', cut)
            observations[n] = {'hits': [v['t'] for v in trace if v['new_O1']], 'event':event}
        variants[str(offsets)] = observations
    print(json.dumps(dict(compared_runs=comparisons, compared_cuts=cuts, renamed_rotations=renamed,
                          extra=extra, quiet_windows=windows, and_truth_table=truth,
                          variants=variants, runs=recurrence), indent=2))


if __name__ == '__main__':
    main()
