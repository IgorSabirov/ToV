"""Second implementation of the reversible release with material points in site coordinates.

Uses no named-graph simulator, donor port gate, or source histories from the first run.
"""
import json
from pathlib import Path

from independent import D, F, H, Q, clear, geometry, where


def reverse_material_bit(state, enabled):
    target = (where(state, 'gate') + 1) % len(state)
    word, points = state[target]
    if enabled and word & 8:
        state[target] = (word ^ 1, points)


def simulate(n, mode, release=reverse_material_bit):
    words = [1, 2, 0, int(mode != 'no_aux')] + [0] * (n - 5) + [12]
    state = [(word, {}) for word in words]
    state[-1][1].update(center=H, gate=F(5, 16), reader=F(7, 8))
    state[3][1]['old'] = F(1, 8)
    state[n // 2 + 1][1]['new'] = F(7, 8)
    state[0 if n == 5 else n // 2 - 1][1]['longitudinal'] = H
    trace = []
    at_arrival = None
    for t in range(1, n):
        release(state, mode != 'release_off')
        state = geometry(state)
        release(state, mode != 'release_off')
        if t == 2 and mode == 'reader_off':
            clear(state, where(state, 'reader'), 2)
        state = D(state)
        old_site = where(state, 'old')
        old_input = int(mode != 'old_inlet_off' and state[old_site][0] & 9 == 9)
        if old_input:
            clear(state, old_site, 1)
        if t == 2 and mode == 'signal_off':
            clear(state, old_site, 8)
        state = Q(state)
        if t == 2 and mode == 'source_off':
            clear(state, where(state, 'center'), 4)
        p = where(state, 'new')
        s = (p + 1) % len(state)
        companion = where(state, 'longitudinal')
        if t == n - 2:
            if mode == 'at_hit_source_off':
                clear(state, s, 4)
            if mode == 'at_hit_signal_off':
                clear(state, p, 8)
        companion_before = bool(state[companion][0] & 8)
        receiver_word = state[p][0]
        if mode != 'W_off':
            receiver_word = (receiver_word & 10) | ((state[p - 1][0] & 1) << 2) | ((state[s][0] & 4) >> 2)
        received = int(mode != 'new_inlet_off' and receiver_word & 9 == 9)
        if received:
            if mode == 'W_off':
                clear(state, p, 1)
            else:
                clear(state, s, 4)
        if t == n - 2 and mode in ('on', 'new_inlet_off', 'at_hit_source_off', 'at_hit_signal_off'):
            at_arrival = dict(companion_before=companion_before, companion_after=bool(state[companion][0] & 8),
                              permission_after=bool(state[p][0] & 8), source_after=bool(state[s][0] & 4),
                              O1=received, separate_owners=len({p, s, companion}) == 3)
        trace.append(dict(t=t, old_O0=old_input, receiver_input=receiver_word, new_O0=received, new_O1=received))
    return trace, at_arrival


def main():
    records = json.loads(Path(__file__).with_name('nonabsorbing-results.json').read_bytes())['runs']
    runs = cuts = arrival_comparisons = 0
    for size, modes in records.items():
        for mode, named in modes.items():
            trace, arrival = simulate(int(size), mode)
            assert trace == named['trace'] and arrival == named['at_arrival']
            arrival_comparisons += int(arrival is not None)
            runs += 1
            cuts += len(trace)
    extra = []
    for n in range(17, 65):
        for mode in ('on', 'new_inlet_off', 'at_hit_source_off', 'at_hit_signal_off'):
            trace, event = simulate(n, mode)
            arrivals = [r['t'] for r in trace if r['new_O1']]
            assert arrivals == ([n - 2] if mode == 'on' else [])
            assert event['companion_before'] and event['companion_after'] and event['separate_owners']
            assert event['permission_after'] == (mode != 'at_hit_signal_off')
            assert event['source_after'] == (mode in ('new_inlet_off', 'at_hit_signal_off'))
        extra.append([n, n - 2])
    print(json.dumps(dict(matched_named_runs=runs, matched_cuts=cuts,
                          matched_arrival_controls=arrival_comparisons,
                          additional_coordinate_modes_per_size=4,
                          additional_sizes_and_arrival=extra), indent=2))


if __name__ == '__main__':
    main()
