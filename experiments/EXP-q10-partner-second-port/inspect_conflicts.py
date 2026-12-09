"""Post-hoc check of the b2 bit at +2 on the previously scored sample."""
from collections import defaultdict
from itertools import product
import json

from second_port import observe, readout
from replay_pair import trace



def replay_literal_pair():
    count = 0
    for labels in (tuple(range(6)), (54, 11, 83, 32, 7, 28)):
        for offset in range(6):
            a, reader, target, other = trace([1, 13, 2, 1, 13, 2], (-2, 0), 31, labels, offset)
            b, reader2, target2, other2 = trace([1, 5, 2, 1, 5, 2], (0, 0), 283, labels, offset)
            assert reader == reader2 == other == target2 and other2 == target != reader
            assert tuple(c[0] for c in a) == tuple(c[0] for c in b) and len(a) == 8
            assert a[0][1:] == b[0][1:] == (3, (4, 1))
            assert a[2][1:] == (8, None) and b[2][1:] == (0, None)
            count += 1
    return count


def main():
    labels = defaultdict(int)
    with_b2 = defaultdict(int)

    def record(cells, target, truth):
        query = observe(cells, target)
        if query is not None:
            label = 2 if truth else 1
            b2 = bool(cells[2 % len(cells)][1] & 8)
            labels[query] |= label
            with_b2[query, b2] |= label

    rows, period = readout.orbit()
    assert period == (0, 576)
    for cells, target, truth in rows:
        record(cells, target, truth)
    for d, masks, spins, table in product((2, 3), product((1, 3, 5, 7), repeat=2),
                                           product(range(-2, 3), repeat=2), readout.TABLES):
        for _, _, cells, target, _, truth in readout.run_states(d, masks, spins, table, 96):
            record(cells, target, truth)
    mixed = [query for query, values in labels.items() if values == 3]
    details = []
    for key in mixed:
        details.append(dict(query=key, outcomes_by_b2={
            str(int(bit)): [truth for truth in (False, True) if with_b2.get((key, bit), 0) & (2 if truth else 1)]
            for bit in (False, True)}))
    print(json.dumps(dict(pair_representations=replay_literal_pair(), original_keys=len(labels), original_mixed=len(mixed),
                          keys_with_b2=len(with_b2), mixed_with_b2=sum(x==3 for x in with_b2.values()),
                          conflicting_queries=details), indent=2))


if __name__ == '__main__':
    main()
