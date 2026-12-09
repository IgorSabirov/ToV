"""Train on the designated orbit, then query a fixed five-name and momentum table."""
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / 'EXP-q10-partner-neighborhood'
sys.path.insert(0, str(PREVIOUS))
from reader import signature

spatial = runpy.run_path(str(PREVIOUS / 'check.py'))
orbit = spatial['orbit']
window = spatial['window']
run_states = spatial['run_states']
TABLES = spatial['TABLES']


def measure(cells, target):
    name, word, register = cells[0]
    if not word & 2:
        assert register is None
        return None
    return signature(window(cells, 2), target), register[1]


def answer(query, lookup):
    if query is None:
        return False
    names, momentum = query
    return lookup.get(names, {}).get(str(momentum))


def fit_reference(rows):
    lookup = {}
    for cells, target, truth in rows:
        query = measure(cells, target)
        if query is None:
            assert not truth
            continue
        names, momentum = query
        by_momentum = lookup.setdefault(names, {})
        previous = by_momentum.setdefault(str(momentum), truth)
        if previous != truth:
            raise ValueError('Ambiguous training observation')
    return lookup


if __name__ == '__main__':
    rows, period = orbit()
    assert period == (0, 576)
    print(json.dumps(fit_reference(rows), sort_keys=True, indent=2))
