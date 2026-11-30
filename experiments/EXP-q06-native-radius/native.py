"""Port histories, local phases and exchange amplitudes on the named R130 ring."""
import cmath
from collections import Counter
from functools import lru_cache
import math

from freeze import add, atom


def active(ring):
    return frozenset(name for name, word in ring if word)


def triples(ring):
    bits = [int(bool(word)) for _, word in ring]
    return [(bits[i-1], bits[i], bits[(i+1)%len(bits)]) for i in range(len(bits))]


def blank(ring):
    return tuple((name, 0) for name, word in ring)


@lru_cache(maxsize=None)
def history(length, offset, steps):
    seeds = ((0,offset), (), (0,), (offset,))
    initial = [add.named(tuple(int(i in seed) for i in range(length))) for seed in seeds]
    rings = initial.copy()
    slices = []
    hits = 0
    irregular = 0
    first_witness = None
    for t in range(steps):
        pair = rings[0]
        assert all([u for u,_ in r] == [u for u,_ in pair] for r in rings)
        assert all(add.equal(add.interact(r,(1,-1)), r) for r in rings)
        assert active(pair) == active(rings[2]) | active(rings[3])
        patterns = [triples(r) for r in rings]
        for j, (both, vac, one, other) in enumerate(zip(*patterns)):
            if Counter((both,vac)) != Counter((one,other)):
                irregular += 1
                if first_witness is None:
                    first_witness = dict(step=t+1, list_index=j, patterns=[both,vac,one,other])
        # Recover each directed one-particle move from an independently marked input.
        move = {}
        for source, _ in pair:
            marked = tuple((u,int(u==source)) for u,_ in pair)
            out = add.forward(marked,(1,-1))
            target, = active(out)
            move[source] = target
        rings = [add.forward(r,(1,-1)) for r in rings]
        assert len(set(move.values())) == length and set(move.values()) == {u for u,_ in rings[0]}
        assert active(rings[0]) == frozenset(move[u] for u in active(pair))
        assert all(add.equal(blank(r),blank(rings[0])) for r in rings)
        centers = [u for (u,_), (left,_,right) in zip(pair,patterns[0]) if left and right]
        hits += len(centers)
        slices.append((move, centers, active(rings[0])))
    assert add.equal(initial[0], rings[0])
    ends = [atom(next(iter(active(r)))) for r in rings[2:]]
    stats = dict(steps=steps, pair_endpoints=ends, center_hits=hits, site_times=length*steps,
                 nonfactorizing_site_times=irregular, first_witness=first_witness)
    return slices, stats


def readout(ref, wave, g):
    assert abs(sum(abs(z)**2 for z in ref.values())-1) < 1e-11
    assert abs(sum(abs(z)**2 for z in wave.values())-1) < 1e-11
    keys = ref.keys() | wave.keys()
    return [sum(abs(ref.get(k,0)+phase*g*wave.get(k,0))**2 for k in keys)/4 for phase in (1,-1j)]


def plate(names, p, q):
    return math.prod(p if atom(name)==0 else q for name in names)


def native_read(length, offset, steps, phases, kappa):
    g,p,q = phases
    first,second = ("atom",0), ("atom",offset)
    occupied = frozenset((first,second))
    local = 1+0j
    ref = {(first,second): math.sqrt(0.5), (second,first): -math.sqrt(0.5)}
    wave = ref.copy()
    slices, stats = history(length,offset,steps)
    for t, (move, centers, dest) in enumerate(slices, 1):
        for _ in centers:
            local *= cmath.exp(1j*kappa)
        wave = {(move[u],move[v]): z for (u,v),z in wave.items()}
        if t%2 == 0:
            local *= plate(dest,p,q)
            wave = {modes: z*plate(modes,p,q) for modes,z in wave.items()}
    return {"neighbour": readout({occupied:1}, {dest:local}, g), "fock": readout(ref,wave,g)}
