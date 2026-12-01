"""Frozen two-port predictions and an independent search for equal observations."""
import argparse
from collections import Counter
from itertools import product
import json

from second_port import MOMENTUM, answer, fit, load_lookup, observe, readout


def result(prediction, actual):
    if prediction is None:
        return 'unknown'
    if prediction == actual:
        return 'correct'
    return 'false_yes' if prediction else 'false_no'


def prepared(d, masks, momenta, table, reader, h):
    return dict(d=d, masks=masks, momenta=momenta, table=table, reader=reader, h=h)


def snap(run):
    stream = readout.run_states(run['d'], run['masks'], run['momenta'], run['table'], run['h'])
    h, idx, cells, target, owner, truth = next(row for row in stream if row[:2] == (run['h'], run['reader']))
    return dict(run=run, ring=cells, target=target, owner=owner, truth=truth, observation=observe(cells, target))


def signatures(run, cells, target, observation):
    fixed = (run['d'], run['reader'], run['table'], target)
    phase = run['h'] % 2
    return {'reader': observation, 'reader_with_phase': (phase, observation),
            'literal_names_both_j': (fixed, tuple(c[0] for c in cells), observation[1:]),
            'literal_material_ring': (fixed, cells), 'literal_material_ring_phase': (fixed, cells, phase)}


class Conflicts:
    def __init__(self):
        self.index = {}
        self.pairs = {}

    def record(self, run, cells, target, truth, observation):
        for kind, key in signatures(run, cells, target, observation).items():
            labels = self.index.setdefault(kind, {}).setdefault(key, {})
            labels.setdefault(truth, run)
            if len(labels) == 2 and kind not in self.pairs:
                self.pairs[kind] = [labels[False], labels[True]]

    def report(self):
        examples = {}
        for kind, pair in self.pairs.items():
            a, b = (snap(run) for run in pair)
            def key(row):
                return signatures(row['run'], row['ring'], row['target'], row['observation'])[kind]
            assert key(a) == key(b) and not a['truth'] and b['truth']
            examples[kind] = [a, b]
        return dict(classes={k: dict(total=len(seen), mixed=sum(len(v) == 2 for v in seen.values()))
                             for k, seen in self.index.items()}, examples=examples)


def transfer(profile, rows, lookup, old):
    full = profile == 'deep'
    cutoff, end = (24, 96) if full else (12, 24)
    spins = range(-2, 3) if full else range(-1, 2)
    masks = (1, 3, 5, 7)
    census = Conflicts()
    for h, (cells, target, truth) in enumerate(rows):
        query = observe(cells, target)
        if query is not None:
            census.record(prepared(3, (1, 1), (0, 0), 'A', 1, h), cells, target, truth, query)
    scores = {stage: {} for stage in ('early', 'late')}
    changes = {stage: {} for stage in scores}
    for d, a, b, j, k, table in product((2, 3), masks, masks, spins, spins, readout.TABLES):
        group = 'source' if (d, a, b, j, k) == (3, 1, 1, 0, 0) else f'other_d{d}'
        for h, idx, cells, target, _, truth in readout.run_states(d, (a,b), (j,k), table, end):
            stage = 'early' if h <= cutoff else 'late'
            counts = scores[stage].setdefault(group, Counter())
            transitions = changes[stage].setdefault(group, Counter())
            query = observe(cells, target)
            guess = answer(query, lookup)
            if query is None:
                assert guess is False and not truth
                counts['empty_correct'] += 1
                continue
            before = readout.answer(query[:2], old)
            if guess is not None:
                assert before is guess
            outcome = result(guess, truth)
            counts[outcome] += 1
            transitions[result(before, truth) + '_to_' + outcome] += 1
            census.record(prepared(d, (a,b), (j,k), table, idx, h), cells, target, truth, query)
    size = {s: sum(sum(c.values()) for c in groups.values()) for s, groups in scores.items()}
    trajectories = 2 * len(masks)**2 * len(spins)**2 * len(readout.TABLES) * 2
    assert size == {'early': trajectories * (cutoff + 1), 'late': trajectories * (end - cutoff)}
    return dict(half_steps={'early': [0,cutoff], 'late': [cutoff+1,end]}, samples=size,
                scores=scores, occupied_transitions=changes, collisions=census.report())


def verify_training(rows, lookup, profile):
    count = 0
    origins = range(6) if profile == 'deep' else (0,)
    for table, labels, offset in product(readout.TABLES, (tuple(range(6)), (54,11,83,32,7,28)), origins):
        variant, period = readout.orbit(table, labels, offset)
        assert period == (0, 576)
        for (cells, target, truth), (sites, partner, actual) in zip(rows, variant, strict=True):
            key = observe(sites, partner)
            assert key == observe(cells, target) and answer(key, lookup) is actual is truth
        count += 1
    return count


def main(profile):
    rows, period = readout.orbit()
    lookup = load_lookup()
    old = json.loads((MOMENTUM / 'lookup.json').read_text())
    assert period == (0,576) and fit(rows) == lookup
    representations = verify_training(rows, lookup, profile)
    old_pair = []
    for masks, spins, h in [((1,1), (0,0), 288), ((3,1), (-1,0), 7)]:
        point = snap(prepared(3, masks, spins, 'A', 1, h))
        key = point['observation']
        old_pair.append(dict(h=h, query=key, truth=point['truth'], prediction=answer(key, lookup)))
    a,b = old_pair
    assert a['query'][:2] == b['query'][:2] and (a['query'][2], b['query'][2]) == (1,-2)
    assert a['truth'] and not b['truth']
    checks = transfer(profile, rows, lookup, old)
    assert lookup == load_lookup()
    return dict(profile=profile, assertions=dict(source_orbit_rebuilt=True, relabeling_and_rotations=True,
                previous_pair_replayed=True, all_rows_scored=True, collision_witnesses_replayed=True,
                frozen_table_preserved=True), period=period, representations=representations, training_keys=len(lookup),
                previous_pair=old_pair, transfer=checks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', required=True, choices=['fast','deep'])
    print(json.dumps(main(parser.parse_args().profile), indent=2))
