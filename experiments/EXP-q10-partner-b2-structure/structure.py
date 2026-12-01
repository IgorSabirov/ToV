"""A fixed structural reader of five ordered name trees and the two port readings."""
import ast
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SECOND = HERE.parent / 'EXP-q10-partner-second-port'
sys.path.insert(0, str(SECOND))
from second_port import load_lookup, observe, readout


def observation(cells, target):
    original = observe(cells, target)
    if original is None:
        return None
    return (*original, bool(cells[2 % len(cells)][1] & 8))


@lru_cache(maxsize=32768)
def tree_symbols(signature):
    """Positions distinguish both window offsets and ordered child branches."""
    symbols = set()

    def add(position, node):
        if isinstance(node, ast.Constant) and type(node.value) is int:
            symbols.add((position, node.value))
            return
        op = node.func.id
        assert op in ('l', 'r', 'v') and len(node.args) == (2 if op == 'v' else 1)
        symbols.add((position, op))
        for i, child in enumerate(node.args):
            add((*position, i), child)

    for i, name in enumerate(signature.split('/')):
        add((i,), ast.parse(name, mode='eval').body)
    return frozenset(symbols)


class Reader:
    def __init__(self, reference):
        universe = set().union(*(tree_symbols(s) for s, _, _ in reference))
        self.codes = {symbol: 1 << i for i, symbol in enumerate(sorted(universe, key=repr))}
        self.templates = [(self.encode(s)[0], j, remote, truth)
                          for (s, j, remote), truth in reference.items()]

    @lru_cache(maxsize=32768)
    def encode(self, signature):
        pattern = outside = 0
        for token in tree_symbols(signature):
            bit = self.codes.get(token)
            if bit is None:
                outside += 1
            else:
                pattern |= bit
        return pattern, outside

    @lru_cache(maxsize=65536)
    def nearest(self, signature, local, remote):
        pattern, outside = self.encode(signature)
        best = float('inf')
        votes = 0
        for previous, j, second, truth in self.templates:
            distance = (pattern ^ previous).bit_count() + outside + 2 * ((local != j) + (remote != second))
            label = 2 if truth else 1
            if distance < best:
                best, votes = distance, label
            elif distance == best:
                votes |= label
        return {1: False, 2: True, 3: None}[votes]

    def predict(self, key):
        if key is None:
            return False, False
        signature, local, remote, b2 = key
        base = self.nearest(signature, local, remote)
        return (None if base is None else base ^ b2), base
