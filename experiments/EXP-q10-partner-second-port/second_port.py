"""Read a carrier two current oriented edges away, preserving the empty-port symbol."""
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
MOMENTUM = HERE.parent / 'EXP-q10-partner-momentum'
sys.path.insert(0, str(MOMENTUM))
import readout


def observe(cells, target):
    local = readout.measure(cells, target)
    if local is None:
        return None
    _, word, carrier = cells[2 % len(cells)]
    assert bool(word & 2) == (carrier is not None)
    remote = None if carrier is None else carrier[1]
    return (*local, remote)


def fit(rows):
    lookup = {}
    for cells, target, truth in rows:
        key = observe(cells, target)
        if key is None:
            assert not truth
        elif lookup.setdefault(key, truth) != truth:
            raise ValueError('Opposite labels for the same training key')
    return lookup


def serialize(lookup):
    # Keep JSON null distinct from every integer, including zero.
    return [[*key, truth] for key, truth in lookup.items()]


def load_lookup():
    rows = json.loads((HERE / 'lookup.json').read_text())
    lookup = {(names, local, remote): truth for names, local, remote, truth in rows}
    assert len(lookup) == len(rows)
    return lookup


def answer(key, lookup):
    return False if key is None else lookup.get(key)


if __name__ == '__main__':
    rows, period = readout.orbit()
    assert period == (0, 576)
    print(json.dumps(serialize(fit(rows)), indent=2))
