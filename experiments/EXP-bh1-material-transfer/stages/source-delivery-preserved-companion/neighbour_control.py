"""Control where the parity toggle is replaced by borrowing an actual material bit."""
import json
from independent_preserved import simulate


def exchange(state, enabled):
    if not enabled:
        return
    size = len(state)
    # A sending port must lack a2. This makes all simultaneously selected pairs disjoint.
    pairs = []
    for i, (word, _) in enumerate(state):
        j = (i + 1) % size
        remote = any(d % size and state[(i + d) % size][0] & 8 for d in (2, 3))
        if word & 12 == 12 and remote and not state[j][0] & 4:
            pairs.append((i, j))
    assert len({v for pair in pairs for v in pair}) == 2 * len(pairs)
    stock = sum(bool(word & 1) for word, _ in state)
    for i, j in pairs:
        w, m = state[i]
        v, p = state[j]
        state[i] = ((w & ~1) | (v & 1), m)
        state[j] = ((v & ~1) | (w & 1), p)
    assert sum(bool(word & 1) for word, _ in state) == stock


def main():
    results = []
    for n in range(5, 65):
        trace, event = simulate(n, 'on', exchange)
        times = [v['t'] for v in trace if v['new_O1']]
        assert times == [n - 2]
        assert not event['companion_after']
        results.append({'n':n, 'arrivals':times, 'at_original_longitudinal_station':event['companion_after']})
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
