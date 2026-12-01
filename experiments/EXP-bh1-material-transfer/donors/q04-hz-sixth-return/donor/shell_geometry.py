"""Oriented shell construction and separate Cartesian and radial instruments."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, sqrt

HUB = (4, 1, 1, 6)
APEX = (4, 1, 1, 12)
GRID = 1024
BASE = ['OXPY', 'OXPZ']


def boundary(oriented):
    counts = Counter()
    for word, sign in oriented.items():
        for i in range(len(word)):
            face = word[:i] + word[i+1:]
            parity = sum(a > b for a, b in combinations(face, 2))
            counts[''.join(sorted(face))] += sign * (-1)**(i + parity)
    return {k: v for k, v in counts.items() if v}


# The two four-simplices share A O X P with opposite incidence.
SHELL = boundary({'AOXPY': 1, 'AOXPZ': -1})


def vertices(detent):
    y, z = detent
    return dict(O=(0,0,0,0), X=(12,0,0,0), P=(6,4,4,0),
                Y=(3,8,0,0) if y else (0,12,0,0),
                Z=(2,3,9,0) if z else (0,0,12,0), A=APEX)


def contract(points):
    return {name: tuple(F(u + h, 2) for u, h in zip(point, HUB))
            for name, point in points.items()}


def gridpoint(point):
    coords = [GRID * x for x in point]
    if any(int(x) != x for x in coords):
        raise ValueError('Edge gauge below its grid resolution')
    return tuple(map(int, coords))


def axis_packet(points, facet):
    # Four calibrated projection rods per pair. The latches are round trips.
    packet = {}
    for a, b in combinations(facet, 2):
        p, q = gridpoint(points[a]), gridpoint(points[b])
        packet[a+b] = [2*abs(v-u) for u, v in zip(p, q)]
    return packet


def radial_packet(points):
    # Separate spherical pulse from the hub. The tip echoes on its first
    # receiving tick; the return has the same integer delay.
    echoes = {}
    for name, coords in points.items():
        norm2 = F(GRID**2 * sum((a-b)**2 for a,b in zip(HUB,coords)))
        tick = isqrt(norm2.numerator // norm2.denominator)
        echoes[name] = 2*(tick + (tick*tick < norm2))
    return echoes


def radial_read(echoes, rod):
    if set(echoes) != set('OXPYZA'):
        return None
    return max(echoes.values()) / rod


def determinant(matrix):
    if not matrix:
        return 1
    return sum((-1)**i * a * determinant([r[:i]+r[i+1:] for r in matrix[1:]])
               for i, a in enumerate(matrix[0]))


def gram(word, lengths):
    def d(a,b):
        return lengths[''.join(sorted((a,b)))] if a != b else 0
    o, *outer = word
    return [[F(d(o,a) + d(o,b) - d(a,b), 2) for b in outer] for a in outer]


def cell_volume(word, lengths):
    g = gram(word, lengths)
    if any(determinant([row[:n] for row in g[:n]]) <= 0 for n in (1,2,3)):
        raise ValueError('Collapsed or indefinite cell')
    return sqrt(determinant(g))/6


def surface_read(packets, rod):
    # Incidence is an assembly input. Repeated triangular readings must agree
    # on all three edges; a missing facet or reversed incidence is rejected.
    incidence = defaultdict(list)
    cells = {}
    for facet, (orientation, latches) in packets.items():
        lengths = {k:F(sum(t*t for t in v), rod**2) for k,v in latches.items()}
        cells[facet] = cell_volume(facet, lengths)
        for face, s in boundary({facet: orientation}).items():
            signature = tuple(lengths[a+b] for a,b in combinations(face,2))
            incidence[face].append((s, signature))
    if any(len(v)!=2 or v[0][0]+v[1][0] or v[0][1]!=v[1][1]
           for v in incidence.values()):
        raise ValueError('Open, misoriented or inconsistent face')
    return cells, len(incidence)


def gather(points):
    return {f:(s,axis_packet(points,f)) for f,s in SHELL.items()}


def base_audit(source):
    rows = []
    for row in source['detents']:
        observed = {}
        for pair, reciprocal in row['clocks'].items():
            deltas = [stop-start for start,stop in reciprocal]
            if deltas[0] != deltas[1]:
                raise ValueError('Opposing range readings disagree')
            observed[''.join(sorted(pair))] = F(196*(deltas[0]-2),source['rod_roundtrip']-2)
        abstract = {''.join(f):cell_volume(f, observed) for f in combinations('OPXYZ',4)}
        rows.append(dict(detent=row['state'],abstract_five_volumes=abstract,
                         observed_pair_volume=sum(abstract[''.join(sorted(w))] for w in BASE),
                         ambient_gram_determinant_sign=sign(determinant(gram('OXPYZ',observed)))))
    return rows


def sign(x):
    return (x > 0) - (x < 0)
