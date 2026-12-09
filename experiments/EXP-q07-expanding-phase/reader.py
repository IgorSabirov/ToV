"""Decode a single phase record from three arrays on stdin."""
import json
import math
import sys


def phase(clock, q0, q90):
    if len(clock) < 2 or not (len(clock) == len(q0) == len(q90)):
        raise ValueError("Expected aligned clock and quadrature arrays")
    if not all(math.isfinite(v) for row in (clock, q0, q90) for v in row):
        raise ValueError("Non-finite reading")
    if any(b <= a for a, b in zip(clock, clock[1:])):
        raise ValueError("Clock stamps must increase")
    z = [complex(x, y) for x, y in zip(q0, q90)]
    minimum = min(abs(v) for v in z)
    if minimum < 1e-8:
        raise ValueError("Unresolved phase near zero signal")
    turns = [b * a.conjugate() for a, b in zip(z, z[1:])]
    increments = [math.atan2(v.imag, v.real) for v in turns]
    largest = max(abs(v) for v in increments)
    if largest >= math.pi / 2:
        raise ValueError("Phase increment outside sampling window")
    return dict(phase_rad=math.fsum(increments), minimum_signal=minimum,
                max_abs_increment_rad=largest, samples=len(clock), elapsed=clock[-1] - clock[0])


if __name__ == "__main__":
    record = json.load(sys.stdin)
    if set(record) != {"clock", "q0", "q90"}:
        raise ValueError("Reader accepts only clock, q0 and q90")
    print(json.dumps(phase(**record), allow_nan=False))
