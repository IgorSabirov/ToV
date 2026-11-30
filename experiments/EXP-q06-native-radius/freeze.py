"""Predict the pair signal using only named vacuum and one-particle histories."""
import json
import math
import sys
from pathlib import Path

EXPS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXPS / "EXP-q06-calibrated-exchange"))
import calibrate as meter

add = meter.add
# name, length, initial separation, duration, exchange?
PREPS = (("C4_exchange", 4, 2, 4, True), ("C6_exchange", 6, 3, 6, True),
         ("C6_double", 6, 3, 12, False), ("C6_near", 6, 2, 12, False))
KAPPA = math.pi/8


def atom(name):
    if name[0] != "atom":
        raise ValueError("The phase plate requires a named atomic site")
    return name[1]


def history(length, site, steps):
    ring = add.named(tuple(int(i == site) for i in range(length)))
    checkpoints = []
    for t in range(1, steps+1):
        ring = add.forward(ring, (1,-1))
        if t % 2 == 0:
            name, = (name for name, word in ring if word)
            checkpoints.append(atom(name))
    return checkpoints


def probs(overlap):
    return [round((1+x)/2, 14) for x in (overlap.real, overlap.imag)]


def freeze():
    for label, length, offset, steps, exchange in PREPS:
        traces = {i: history(length, i, steps) for i in (0, offset)}
        endpoints = [path[-1] for path in traces.values()]
        assert endpoints == ([offset, 0] if exchange else [0, offset])
        for case, (g, p, q) in meter.cases():
            weights = [math.prod(p if j == 0 else q for j in path) for path in traces.values()]
            u, v = weights
            vac = probs(g)
            if exchange:
                x = probs(g*(u+v)/2)
                y = probs(1j*g*(v-u)/2)
                controls = dict(vac=vac, X=x, Y=y)
                positive = (meter.amplitude(x)**2+meter.amplitude(y)**2)/meter.amplitude(vac)
            else:
                a, b = probs(g*u), probs(g*v)
                controls = dict(vac=vac, first=a, second=b)
                positive = meter.amplitude(a)*meter.amplitude(b)/meter.amplitude(vac)
            assert abs(positive) > 0.99999999999
            # Closed predictions fixed by the analytic hit count and exchange parity.
            neighbour_ratio = {"C4_exchange": -1, "C6_exchange": 1,
                               "C6_double": 1, "C6_near": -1j}[label]
            yield dict(prep=label, case=case, controls=controls, baseline=meter.encode(positive),
                       fock=meter.encode((-1 if exchange else 1)*positive),
                       neighbour=meter.encode(neighbour_ratio*positive))


if __name__ == "__main__":
    for row in freeze():
        print(json.dumps(row, separators=(",", ":")))
