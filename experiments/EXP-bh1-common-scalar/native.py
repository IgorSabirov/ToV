"""Read the post-I and post-Q port pattern and test nearest-neighbour distances."""
from collections import Counter
from importlib.util import spec_from_file_location, module_from_spec
from itertools import combinations
from pathlib import Path

import numpy as np


def module(name, path):
    spec = spec_from_file_location(name, Path(__file__).resolve().parents[1]/path)
    result = module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


r130 = module('r130_reference', 'EXP-r130-crosscheck/r130_reference.py')
gram = module('cycle_gram', 'EXP-space-ring-gram/check.py')


def survey(depth):
    ring = r130.named((1, 2, 12))
    atom = ring[2][0]
    right = r130.right(atom)
    reunions = 0
    inertia = Counter()
    patterns = Counter()
    for index in range(depth+1):
        middle = r130.interact(ring, (1,-1))
        observed, = (name for name,word in middle if word & 4)
        if observed != right:
            raise ValueError('Detector left the predicted material cylinder')
        # Interleave current vertices with physical transport seam names.
        seams = r130.transport(middle, 2)
        stations = [name for pair in zip(middle, seams) for name, _ in pair]
        if len(set(stations)) != len(stations):
            raise ValueError('Duplicate station')
        n = len(stations)
        for vertices in combinations(range(n),4):
            matrix = gram.twice_gram_from_cycle(n, vertices)
            inertia[gram.exact_inertia(matrix)] += 1
        first = sorted(w & 12 for _,w in middle if w & 12)
        second = sorted(w & 12 for _,w in seams if w & 12)
        patterns[str((first,second))] += 1
        if index < depth:
            reunions += (first == [4,8] and second == [12])
        ring = seams
        right = r130.left(right)
    regular_unit = np.eye(3,dtype=int) + np.ones((3,3),dtype=int)
    return dict(cuts=depth+1, stations=n, reunions=reunions, patterns=patterns,
                tested=sum(inertia.values()), positive=inertia[(3,0,0)],
                inertia={str(k):v for k,v in sorted(inertia.items())},
                unit_tetrahedron_pass=gram.exact_inertia(regular_unit)==(3,0,0))
