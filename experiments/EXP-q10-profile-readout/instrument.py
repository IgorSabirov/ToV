"""Independent synthetic apparatus. No access to fitted couplings or forecasts."""
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

RADII = (.20, .45, .75, 1.10, 1.60)
SETTINGS = {'reference': (1., 1.), 'second': (.5, .7), 'null': (1., 0.)}
# Case keys and labels live on the source side; the clock scorer takes four ticks.
TRIALS = {'reference': {'K7': 'late', 'M2': 'full', 'R9': 'early'},
          'second': {'H5': 'early', 'J8': 'late', 'W1': 'full'},
          'null': {'V4': 'full'}}


def integrate(start, end, state, active, strength, events=None):
    curvature = 3/8 + (strength*3/16 if active else 0.)
    sol = solve_ivp(lambda t, z: (z[1], -curvature*z[0]/2), (start, end), state,
                    events=events, method='DOP853', max_step=.12, rtol=8e-14, atol=2e-15)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def source(case, shape):
    iq, reference_strength = SETTINGS[case]
    q = math.asin(math.sqrt(3/16)*.5)/math.sqrt(3/16)
    i = q*iq
    # Replay alternating Q,I durations to named arrival h=3 and separation h=5.
    h = np.r_[0., np.cumsum(([q, i]*9))]
    on, off = h[3], h[5]
    mid = (on+off)/2
    arrival = integrate(0, on, (0., 1.), False, 0.).y[:, -1]
    target = integrate(on, off, arrival, True, reference_strength).y[0, -1]
    switches = {'early': (True, False), 'full': (True, True), 'late': (False, True)}[shape]

    def difference(strength):
        state = arrival
        for t, stop, active in zip((on, mid), (mid, off), switches, strict=True):
            state = integrate(t, stop, state, active, strength).y[:, -1]
        return state[0]-target

    strength = 0. if reference_strength == 0 else brentq(difference, 0, 5)
    stages = [(0., on, False), (on, mid, switches[0]), (mid, off, switches[1]),
              (off, h[17], False)]
    return stages, strength


def synthetic_receipts(case, shape):
    stages, strength = source(case, shape)

    def crossing(radius):
        def event(t, z):
            return z[0]-radius
        event.direction = 1
        return event

    def turn(t, z):
        return z[1]
    turn.terminal = True
    turn.direction = -1
    events = [crossing(r) for r in RADII]+[turn]
    cuts = {}
    state = (0., 1.)
    for u, end, active in stages:
        sol = integrate(u, end, state, active, strength, events)
        cuts.update({r: float(ts[0]) for r, ts in zip(RADII, sol.t_events[:-1], strict=True) if len(ts)})
        state = sol.y[:, -1]
        if sol.status == 1 or len(cuts) == len(RADII):
            break
    if len(cuts) != len(RADII):
        raise ValueError('Synthetic detector missed a required cut')

    def receive(four):
        # Direct null returns to a timelike worldline, absorbing once at index 1.
        p = np.array([3., 1.])/math.sqrt(8.)
        clock = np.zeros(2)
        back = np.array([1., -1.])
        photon = back*((1/8)/(p[0]+p[1]))
        proper = 0.
        marks = []
        for index, u in enumerate(four):
            vel = p/math.sqrt(p[0]**2-p[1]**2)
            light, dt = np.linalg.solve(np.column_stack((back, -vel)), clock-np.array([u,u]))
            if min(light, dt) <= 0:
                raise ValueError('Noncausal detector intersection')
            clock += vel*dt
            proper += dt
            marks.append(float(proper))
            if index == 1:
                p += photon
        return marks

    return {str(last): receive([cuts[r] for r in (*RADII[:3], last)]) for last in RADII[-2:]}
