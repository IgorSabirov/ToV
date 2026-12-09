"""Read the initial reader and target atoms as two named anchors in a current window."""
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / 'EXP-q10-partner-b2-structure'
sys.path.insert(0, str(PRIOR))
from structure import Reader, load_lookup, readout
from empty_port import snap, trajectory


@lru_cache(maxsize=32768)
def names_key(names, target, reader=None):
    if reader is None:
        return readout.signature(names, target)
    assert reader != target and reader[0] == target[0] == 'atom'
    anchored = readout.signature((reader, *names), target)
    prefix, window = anchored.split('/', 1)
    assert prefix == '1'
    return window


def observations(cells, target, reader):
    if not cells[0][1] & 2:
        return None, None
    names = readout.window(cells, 2)
    _, word, carrier = cells[2 % len(cells)]
    assert bool(word & 2) == (carrier is not None)
    material = (cells[0][2][1], None if carrier is None else carrier[1], bool(word & 8))
    return ((names_key(names,target), *material), (names_key(names,target,reader), *material))


def fit_origin():
    rows, period = readout.orbit()
    assert period == (0,576)
    anchored, control = {}, {}
    for cells, target, truth in rows:
        old, new = observations(cells, target, ('atom',4))
        if new is not None:
            assert not new[-1]
            assert anchored.setdefault(new[:3], truth) == truth
            assert control.setdefault(old[:3], truth) == truth
    assert control == load_lookup()
    return anchored, control
