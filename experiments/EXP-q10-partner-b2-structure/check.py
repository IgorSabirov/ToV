"""Blind transfer to unused initial words; truth labels never enter the reader."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json

from structure import Reader, load_lookup, observation, readout

OLD = {1, 3, 5, 7}
SPINS = ((0, 0), (-2, 0), (0, -2), (-1, 1), (1, -1))


def outcome(predicted, truth):
    if predicted is None:
        return 'unknown'
    if predicted == truth:
        return 'correct_yes' if truth else 'correct_no'
    return 'false_yes' if predicted else 'false_no'


def packet(ref, labels=tuple(range(6)), offset=0):
    h, d, a, b, j, k, table, idx = ref
    row = next(r for r in readout.run_states(d, (a,b), (j,k), table, h, labels, offset)
               if r[:2] == (h,idx))
    _, _, cells, target, owner, truth = row
    return dict(h=h, d=d, masks=(a,b), momenta=(j,k), table=table, reader=idx, target=target,
                owner=owner, truth=truth, ring=cells, key=observation(cells, target))


def literal(ref, cells, key):
    h, d, _, _, _, _, table, idx = ref
    return d, table, idx, h % 2, tuple(c[0] for c in cells), key[1:]


class Crossings:
    def __init__(self):
        self.indices = {'five_names': {}, 'literal_ring_same_phase': {}}
        self.examples = {}

    def add(self, ref, cells, obs, truth):
        for kind, key in (('five_names', obs), ('literal_ring_same_phase', literal(ref, cells, obs))):
            labels = self.indices[kind].setdefault(key, {})
            if truth not in labels or ref < labels[truth]:
                labels[truth] = ref
            if (not truth) not in labels:
                continue
            other = labels[not truth]
            if other[1:6] == ref[1:6]:
                continue
            category = (kind, ref[1], obs[-2] is None, obs[-1])
            rank = (max(other[0], ref[0]), other[0] + ref[0], min(other, ref), max(other, ref))
            old = self.examples.get(category)
            if old is None or rank < old[0]:
                self.examples[category] = (rank, (ref, other) if not truth else (other, ref))

    def report(self):
        counts = {}
        for kind, index in self.indices.items():
            counts[kind] = dict(keys=len(index), mixed=sum(len(v) == 2 for v in index.values()))
        samples = []
        for (kind, d, empty, b2), (_, refs) in sorted(self.examples.items()):
            a,b = [packet(r) for r in refs]
            assert not a['truth'] and b['truth'] and a['key'] == b['key']
            if kind == 'literal_ring_same_phase':
                assert literal(refs[0],a['ring'],a['key']) == literal(refs[1],b['ring'],b['key'])
                assert a['target'] == b['target']
            samples.append(dict(kind=kind, d=d, empty_remote=empty, b2=b2, pair=[a,b]))
        return dict(classes=counts, distinct_preparation_examples=samples)


def train(profile):
    lookup = load_lookup()
    reader = Reader(lookup)
    rows, period = readout.orbit()
    assert period == (0,576)
    occupied = Counter()
    seen = {}
    for cells, target, truth in rows:
        key = observation(cells, target)
        if key is not None:
            occupied[str(int(key[-1]))] += 1
            assert not key[-1]
            seen[key[:3]] = truth
        assert reader.predict(key) == (truth,truth)
    assert seen == lookup
    offsets = range(6) if profile == 'deep' else (0,)
    reps = 0
    for table, labels, offset in product(readout.TABLES, (tuple(range(6)),(54,11,83,32,7,28)), offsets):
        variant, repeat = readout.orbit(table, labels, offset)
        assert repeat == period
        for (cells,t,y), (other,target,truth) in zip(rows, variant, strict=True):
            assert y == truth and observation(cells,t) == observation(other,target)
        reps += 1
    return reader, lookup, dict(period=period, keys=len(lookup), occupied_by_b2=occupied, representations=reps)


def run(profile):
    reader, lookup, training = train(profile)
    full = profile == 'deep'
    masks = range(16) if full else (0,1,3,8)
    pairs = [(a,b) for a,b in product(masks, repeat=2) if not (a in OLD and b in OLD)]
    spins, tables, end = (SPINS, tuple(readout.TABLES), 128) if full else (SPINS[:3], ('A',), 24)
    scores = defaultdict(Counter)
    occupied_details = defaultdict(Counter)
    unseen = defaultdict(Counter)
    gains = defaultdict(Counter)
    conflict = Crossings()
    for d in (2,3):
        reference_words = {tuple(readout.spatial['setup'](d, p)[0]) for p in product(OLD, repeat=2)}
        new_words = {tuple(readout.spatial['setup'](d, p)[0]) for p in pairs}
        assert len(new_words) == len(pairs) and new_words.isdisjoint(reference_words)
        for (a,b), (j,k), table in product(pairs, spins, tables):
            for h,idx,cells,target,owner,truth in readout.run_states(d, (a,b), (j,k), table, end):
                assert truth == (owner == cells[0][0])
                key = observation(cells,target)
                guess, base = reader.predict(key)
                if key is None:
                    assert not truth and guess is False and base is False
                    scores[d]['empty_correct'] += 1
                    continue
                decision = outcome(guess,truth)
                scores[d][decision] += 1
                occupied_details[f'd{d}_b2_{int(key[-1])}'][decision] += 1
                if key[-1] or key[:3] not in lookup:
                    unseen[d][decision] += 1
                gains[d][outcome(base,truth) + '_to_' + decision] += 1
                conflict.add((h,d,a,b,j,k,table,idx),cells,key,truth)
    expected = 2 * len(pairs) * len(spins) * len(tables) * 2 * (end + 1)
    assert sum(sum(c.values()) for c in scores.values()) == expected
    assert load_lookup() == lookup
    return dict(assertions=dict(calibration_reproduced=True, representation_invariance=True,
                prepared_words_held_out=True, transfer_complete=True, direct_owner_check=True, table_unchanged=True),
                profile=profile, training=training, new_pairs=len(pairs), window=[0,end], slices=expected,
                scores=scores, occupied_by_b2=occupied_details, unobserved_calibration_inputs=unseen,
                control_to_b2=gains, conflicts=conflict.report())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', required=True, choices=['fast','deep'])
    print(json.dumps(run(parser.parse_args().profile), indent=2))
