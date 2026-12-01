"""Freeze the four- and eight-step forecasts using only vacuum and one-particle paths."""
import json
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-r130-crosscheck"))
import r130_reference as add

ROOTS = (1, 1j, -1, -1j)
PREPS = {"vac": {None: 1}, "X": {0: 2**-0.5, 2: 2**-0.5},
         "Y": {0: 2**-0.5, 2: 1j*2**-0.5}, "site0": {0: 1}, "site2": {2: 1}}


def cases():
    yield from ((f"q{n:02}", phases) for n, phases in enumerate(product(ROOTS, repeat=3)))
    yield "off_grid", ((3+4j)/5, (5+12j)/13, (-8+15j)/17)


def encode(z):
    return [round(z.real+0.0, 14), round(z.imag+0.0, 14)]


def amplitude(probs):
    return (2*probs[0]-1) + 1j*(2*probs[1]-1)


def predictions(block4, block8):
    a0, x, y = (amplitude(block4[k]) for k in ("vac", "X", "Y"))
    reference8 = amplitude(block8["vac"])
    if min(abs(a0), abs(reference8)) < 1e-10:
        raise ValueError("vacuum comparison is singular")
    exchange = (x*x+y*y)/a0
    twice = amplitude(block8["site0"])*amplitude(block8["site2"])/reference8
    if min(abs(exchange), abs(twice)) < 1e-10:
        raise ValueError("pair phase is unresolved")
    return {"unsigned4": encode(exchange), "fock4": encode(-exchange), "both8": encode(twice)}


def endpoint(site):
    ring = add.named([int(i == site) for i in range(4)])
    for _ in range(4):
        ring = add.forward(ring, (1, -1))
    dest, = (name for name, word in ring if word)
    return dest[1]


def one_body_read(ket, repeats, phases, ends):
    ref, at0, at2 = phases
    evolved = ket.copy()
    for _ in range(repeats):
        evolved = {ends[site]: z*{None: 1, 0: at0, 2: at2}[ends[site]]
                   for site, z in evolved.items()}
    overlap = ref*sum(z.conjugate()*evolved.get(site, 0) for site, z in ket.items())
    return [round((1+v)/2, 14) for v in (overlap.real, overlap.imag)]


def freeze():
    ends = {None: None, 0: endpoint(0), 2: endpoint(2)}
    assert ends[0] == 2 and ends[2] == 0
    rows = []
    for name, phases in cases():
        c4 = {k: one_body_read(PREPS[k], 1, phases, ends) for k in ("vac", "X", "Y")}
        c8 = {k: one_body_read(PREPS[k], 2, phases, ends) for k in ("vac", "site0", "site2")}
        rows.append(dict(id=name, controls4=c4, controls8=c8, forecast=predictions(c4,c8)))
    return rows


if __name__ == "__main__":
    for row in freeze():
        print(json.dumps(row, separators=(",", ":")))
