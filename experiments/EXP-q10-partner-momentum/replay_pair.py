"""Replay both b1 owners in the published pair without either lookup table."""
import json
from pathlib import Path
import sys

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / 'EXP-q10-local-arrival'))
from arrival import State, TABLES, contact, owners_at_I, owners_at_Q, prepare, transport


def trace(word, momenta, stop, labels, offset):
    atoms = [('atom', v) for v in labels]
    initial = prepare(word, [(3, j) for j in momenta])
    ring = tuple(zip(atoms, word, strict=True))
    state = State(ring[offset:] + ring[:offset], {atoms[n[1]]: v for n, v in initial.carriers.items()})
    reader, target, other = (atoms[4], 1), (atoms[2], 2), (atoms[5], 2)
    passage_parity = False
    for h in range(stop + 1):
        if h % 2:
            updated = transport(state)
            successor = owners_at_Q(state, updated)
        else:
            updated = contact(state, shell_for_cost=TABLES['A'])
            successor = owners_at_I(state, updated)
        reader, target, other = (successor[p] for p in (reader, target, other))
        words = dict(updated.ring)
        if h % 2 and words[reader[0]] & 2:
            passage_parity = not passage_parity
        assert (passage_parity and bool(words[reader[0]] & 2)) == (target[0] == reader[0])
        state = updated
    start = next(i for i, (name, _) in enumerate(state.ring) if name == reader[0])
    cells = tuple((n, w, state.carriers.get(n)) for n, w in state.ring[start:] + state.ring[:start])
    return cells, reader[0], target[0], other[0]


def compare(labels, offset):
    yes, reader, target, other = trace([1, 5, 2, 1, 5, 2], (0, 0), 288, labels, offset)
    no, reader2, target2, other2 = trace([1, 13, 2, 1, 5, 2], (-1, 0), 7, labels, offset)
    assert (reader, target, other) == (reader2, other2, target2)
    assert target != other
    assert tuple(c[0] for c in yes) == tuple(c[0] for c in no)
    assert len(yes) == 4 and yes[0][1:] == no[0][1:] == (3, (4, 1))
    assert yes[1] == no[1] and yes[3] == no[3]
    assert yes[2][1:] == (3, (4, 1)) and no[2][1:] == (7, (4, -2))
    return dict(reader=reader, target_at_288=target, target_at_7=target2, h288=yes, h7=no)


if __name__ == '__main__':
    labels = tuple(range(6))
    pair = compare(labels, 0)
    for prepared_labels in (labels, (54, 11, 83, 32, 7, 28)):
        for origin in range(6):
            compare(prepared_labels, origin)
    print(json.dumps(dict(representation_runs=12, pair=pair), indent=2))
