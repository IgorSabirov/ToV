"""Evaluate the frozen partner reader and search for incompatible observations."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json

from readout import HERE, PREVIOUS, TABLES, answer, fit_reference, measure, orbit, run_states, window


def load_file(path):
    return json.loads(path.read_text())


def outcome(predicted, truth):
    if predicted is None:
        return 'unknown'
    if predicted == truth:
        return 'correct'
    return 'false_positive' if predicted else 'false_negative'


def describe(distance, masks, momenta, table, idx, h, cells, target, truth):
    return dict(distance=distance, masks=masks, initial_momenta=momenta, table=table,
                reader_index=idx, h=h, target=target, ring=cells, truth=truth)


def transfer(profile, lookup, old):
    counts = defaultdict(Counter)
    transitions = defaultdict(Counter)
    first_wrong = None
    full = profile == 'deep'
    spins = range(-2, 3) if full else range(-1, 2)
    masks = (1, 3, 5, 7)
    for d, a, b, j, k, table in product((2, 3), masks, masks, spins, spins, TABLES):
        group = 'source' if (d, a, b, j, k) == (3, 1, 1, 0, 0) else f'other_d{d}'
        for h, idx, cells, target, owner, truth in run_states(d, (a, b), (j, k), table, 24 if full else 12):
            query = measure(cells, target)
            predicted = answer(query, lookup)
            if query is None:
                assert predicted is False and not truth
                counts[group]['empty_correct'] += 1
                continue
            decision = outcome(predicted, truth)
            previous = outcome(old.get(query[0]), truth)
            counts[group][decision] += 1
            transitions[group][previous + '_to_' + decision] += 1
            if predicted is not None:
                assert predicted is old[query[0]]
            if predicted is not None and predicted != truth and first_wrong is None:
                first_wrong = describe(d, (a, b), (j, k), table, idx, h, cells, target, truth)
                first_wrong.update(query=query, prediction=predicted, actual_owner=owner)
    cases = sum(sum(bucket.values()) for bucket in counts.values())
    assert cases == (80000 if full else 14976)
    return dict(samples=cases, counts=counts, occupied_old_to_new=transitions, first_wrong=first_wrong)


def check_representations(rows, profile, lookup):
    checked = 0
    starts = range(6) if profile == 'deep' else (0,)
    for table, labels, offset in product(TABLES, (tuple(range(6)), (54, 11, 83, 32, 7, 28)), starts):
        current, period = orbit(table, labels, offset)
        assert period == (0, 576)
        for (cells, target, truth), (other, partner, expected) in zip(rows, current, strict=True):
            query = measure(other, partner)
            assert truth == expected and query == measure(cells, target)
            assert answer(query, lookup) is expected
        checked += 1
    return checked


def previous_pair(rows, lookup):
    first, target, truth1 = rows[288]
    h, _, second, partner, _, truth2 = next(row for row in run_states(3, (1, 3), (0, -1), 'A', 7)
                                            if row[:2] == (7, 1))
    q1, q2 = measure(first, target), measure(second, partner)
    assert target == partner and tuple(c[0] for c in first) == tuple(c[0] for c in second)
    assert q1[0] == q2[0] and (q1[1], q2[1]) == (1, -2) and truth1 and not truth2
    return [dict(h=h0, j=q[1], truth=truth, prediction=answer(q, lookup))
            for h0, q, truth in ((288, q1, truth1), (h, q2, truth2))]


def collision_search(rows, profile):
    records = {}
    groups = {'five_names_j': {}, 'literal_ring_j_fixed_ports': {}}
    pairs = {}
    occupied = 0

    def add(d, masks, spins, idx, h, cells, target, truth):
        nonlocal occupied
        query = measure(cells, target)
        if query is None:
            return
        occupied += 1
        # The fixed preparation labels in run_states make (d, idx) fix both initial ports.
        keys = (query, (d, idx, target, tuple(c[0] for c in cells), query[1]))
        position = (d, masks, spins, idx, h)
        for (kind, seen), key in zip(groups.items(), keys, strict=True):
            labels = seen.setdefault(key, {})
            if truth not in labels:
                labels[truth] = position
                records[position] = describe(d, masks, spins, 'A', idx, h, cells, target, truth)
            if len(labels) == 2 and kind not in pairs:
                pairs[kind] = [records[labels[t]] for t in (False, True)]

    for h, (cells, target, truth) in enumerate(rows):
        add(3, (1, 1), (0, 0), 1, h, cells, target, truth)
    end = 96 if profile == 'deep' else 24
    extra_samples = 0
    for d, masks, spins in product((2, 3), ((1, 1), (1, 3), (3, 1)),
                                   ((0, 0), (0, -1), (-1, 0), (0, 1), (1, 0))):
        for h, idx, cells, target, _, truth in run_states(d, masks, spins, 'A', end):
            add(d, masks, spins, idx, h, cells, target, truth)
            extra_samples += 1
    assert extra_samples == 60 * (end + 1)
    return dict(extra_samples=extra_samples, occupied_with_source=occupied,
                observations={kind: dict(keys=len(seen), ambiguous=sum(len(v) == 2 for v in seen.values()))
                              for kind, seen in groups.items()}, first_opposites=pairs)


def main(profile):
    lookup = load_file(HERE / 'lookup.json')
    old = load_file(PREVIOUS / 'orbit-lookup.json')['lookup']
    rows, period = orbit()
    assert period == (0, 576) and fit_reference(rows) == lookup
    assert set(lookup) == set(old)
    representations = check_representations(rows, profile, lookup)
    old_pair = previous_pair(rows, lookup)
    primary = transfer(profile, lookup, old)
    secondary = collision_search(rows, profile)
    assert lookup == load_file(HERE / 'lookup.json')
    return dict(profile=profile, assertions=dict(training_reproduced=True, representations_checked=True,
                transfer_complete=True, lookup_unchanged=True, earlier_pair_replayed=True,
                collision_search_complete=True), training=dict(period=period, representations=representations,
                occupied=sum(measure(c,t) is not None for c,t,_ in rows), positive=sum(y for _,_,y in rows),
                keys_by_j=dict(Counter(j for v in lookup.values() for j in v))),
                previous_pair=old_pair, transfer=primary, collision_search=secondary)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', required=True, choices=['fast', 'deep'])
    print(json.dumps(main(parser.parse_args().profile), indent=2))
