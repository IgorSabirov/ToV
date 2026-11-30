"""Stateless lookup for five ordered names at a reader with a local b1 contact."""
import json
from pathlib import Path


def signature(names, target):
    labels = {target[1]:0}

    def visit(name):
        if name[0] == 'atom':
            return str(labels.setdefault(name[1],len(labels)))
        return name[0]+'('+','.join(visit(child) for child in name[1:])+')'

    return '/'.join(visit(name) for name in names)


def answer(names, target, occupied, lookup):
    if len(names) != 5 or target[0] != 'atom':
        raise ValueError('Expected five ordered site names and an initial target atom')
    if not occupied:
        return False
    return lookup.get(signature(names,target))


def load_lookup():
    return json.loads(Path(__file__).with_name('orbit-lookup.json').read_text())['lookup']
