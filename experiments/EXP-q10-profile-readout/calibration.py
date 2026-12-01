"""Produce three area-only calibration records, without instantiating a receiver."""
import json
import math
from pathlib import Path
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / 'results/RUN-20261130-fe055dbb1d65/stdout.txt'


def propagate(state, duration, curvature):
    sol = solve_ivp(lambda t, y: (y[1], -curvature*y[0]/2), (0, duration), state,
                    method='DOP853', rtol=2e-13, atol=2e-15)
    if not sol.success or min(sol.y[1]) <= 0:
        raise ValueError('Calibration leaves the expanding sheet')
    return sol.y[:, -1]


def area_records():
    # Read only the named area fields from the previously published run.
    optics = json.loads(ARCHIVE.read_text())['optical']
    a2 = optics['d2_iq1.0'][1]['first_pulse']['on']['area']
    a3 = optics['d3_iq1.0'][1]['first_pulse']
    standard = [a2, a3['on']['area'], a3['off']['area']]
    null = [*standard[:2], optics['d3_iq1.0'][0]['first_pulse']['off']['area']]
    q = math.asin(math.sqrt(3/16)/2)/math.sqrt(3/16)
    onset = propagate((0, 1), 2.5*q, 3/8)
    end = propagate(onset, 1.5*q, 3/8 + 0.7*3/16)
    return {'reference': standard, 'second': [a2, onset[0]**2, end[0]**2], 'null': null}


if __name__ == '__main__':
    print(json.dumps(area_records(), indent=2))
