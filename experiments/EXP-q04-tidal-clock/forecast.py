"""Fit one A interval, then bound B ticks using only the independent geometry survey."""
import json
import math
from pathlib import Path
from geometry import analytic_tide, levels, prepare, survey

RATE = 32768


def inspect(momentum):
    ring, start = prepare(momentum)
    mesh, distances, gates = survey(ring, start)
    indices = {r: i for i, name in enumerate(mesh) if (r := distances[name]) in (4, 3, 2)}
    fields = [analytic_tide(levels(ring), indices[r]) for r in (4, 3, 2)]
    return {'ring': ring, 'anchor': mesh[(mesh.index(start)+4) % len(mesh)],
            'cuts': {r: gates[r] for r in (4, 2, 1)}, 'E': [str(x) for x in fields]}, fields


def duration(fields, gain):
    return sum(math.pi/(2*math.sqrt(1+gain*float(e))) for e in fields)


def invert(fields, target):
    lo, hi = 0., 1.
    if not duration(fields, lo) <= target <= duration(fields, hi):
        raise ValueError('A interval outside declared gain range')
    for _ in range(60):
        mid = (lo+hi)/2
        if duration(fields, mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def predict(calibration):
    a, ea = inspect(0)
    b, eb = inspect(2)
    if not (ea[0] == 0 and -1 < ea[1] < 0 and min(eb) > 0):
        raise ValueError('Required monotonicity failed on named preparation')
    t0, t1 = calibration
    count = t1-t0
    # Launch at a tick boundary; the floor latch gives a one-sided one-tick bin.
    gains = [invert(ea[:2], (count+k)/RATE) for k in (-1, 2)]
    # One further tick on either side covers numerical integration.
    # Both durations on B decrease with gain. Outward bound, including differences
    # of floor latches with unknown residual phase at the middle cut.
    def enclosure(edges):
        small, large = [RATE*duration(edges, g) for g in reversed(gains)]
        return [math.floor(small)-1, math.ceil(large)+1]
    n1, n2 = enclosure(eb[:2]), enclosure(eb[2:])
    last = enclosure(eb)
    return {'A_survey': a, 'B_survey': b, 'A_calibration': calibration,
            'gain_interval': gains, 'B_interval_ticks': [n1, n2],
            'B_marks_from_launch': [[0, 0], n1, last],
            'B_ratio': [n2[0]/n1[1], n2[1]/n1[0]],
            'uncoupled_continuous_ratio': 0.5,
            'B_nominal_ratio': duration(eb[2:], sum(gains)/2)/duration(eb[:2], sum(gains)/2)}


if __name__ == '__main__':
    from receiver import acquire
    # Acquisition stops at S1 in A. No B receiver is invoked during forecasting.
    marks = acquire(0, calibration_only=True)['latched']
    print(json.dumps(predict(marks), indent=2, ensure_ascii=False))
