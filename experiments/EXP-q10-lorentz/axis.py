"""Re-solve the pencil, switch and recoiling receiver in each longitudinal frame."""
import math

import numpy as np
from scipy.integrate import solve_ivp

ETA = np.diag([-1., 1.])
K = np.array([1., 1.])
RETURN = np.array([1., -1.])
W = np.array([3., 1.]) / math.sqrt(8)
REST = np.array([1., 0.])
SEPARATION = 0.25


def boost(b):
    return np.array([[1., -b], [-b, 1.]]) / math.sqrt(1-b*b)


def dot(v, w):
    return float(v @ ETA @ w)


def projection(tensor, v):
    return float(v @ ETA @ tensor @ ETA @ v)


def matrix(components):
    a, f, d = map(float, components)
    return np.array([[a, f], [f, d]])


def intersect(point, tangent, covector, level):
    return point + tangent * ((level - covector @ point) / (covector @ tangent))


def outward_cuts(k, front, level, curvatures, radii):
    # The parameter below is this observer's coordinate time. Initial dρ/du=1.
    direction = k/k[0]
    switch = level / (front @ direction)
    state = (0., 1./k[0])
    cuts = {}
    switch_radius = None
    for start, end, ricci in [(0., switch, curvatures[0]),
                              (switch, 1.5*k[0], curvatures[1])]:
        if end <= start:
            raise ValueError('Switch outside the optical integration window')

        def rhs(t, y):
            return y[1], -0.5 * ricci * y[0] / k[0]**2

        def crossing(radius):
            def event(t, y):
                return y[0]-radius
            event.direction = 1
            return event

        sol = solve_ivp(rhs, (start, end), state, method='DOP853',
                        rtol=2e-13, atol=2e-15, events=[crossing(r) for r in radii])
        if not sol.success or min(sol.y[1]) <= 0:
            raise ValueError('Lost the expanding sheet')
        for i, (times, states) in enumerate(zip(sol.t_events, sol.y_events, strict=True)):
            for t, (_, slope) in zip(times, states, strict=True):
                if i in cuts:
                    raise ValueError('Repeated cut')
                cuts[i] = (t*direction, slope*k[0])
        state = sol.y[:, -1]
        if switch_radius is None:
            switch_radius = float(state[0])
    if sorted(cuts) != list(range(len(radii))):
        raise ValueError('Missing receiver cut')
    return cuts, switch_radius, direction*switch


def trial(b, components, branch, settings, *, gravity=True, reset=None, receiver=W):
    transform, inverse = boost(b), boost(-b)
    k, back, w = (transform @ v for v in (K, RETURN, receiver))
    tensors = [transform @ matrix(components[name]) @ transform.T for name in ('before', branch)]
    curvatures = [projection(t, k) * gravity for t in tensors]
    # Analytic first radius setting, in port time. No receiver data enter this trigger.
    half_ricci = projection(matrix(components['before']), K)*gravity/2
    s = settings['switch_radius']
    tc = math.asin(s*math.sqrt(half_ricci))/math.sqrt(half_ricci) if half_ricci else s
    port_time = np.array([1., 0.]) @ inverse
    positions = [tc, tc+SEPARATION]
    front, level = port_time, tc
    if reset is not None:
        # Replace the plane by t'=constant through one of the two original events.
        front = np.array([1., 0.])
        level = (transform @ [tc, positions[reset]])[0]
    events = {}
    for name, x in zip(('I(2,3)', 'I(4,5)'), positions, strict=True):
        events[name] = intersect(transform @ [0., x], transform @ REST, front, level)
    cuts, rho, events['switch/+x'] = outward_cuts(k, front, level, curvatures, settings['radii'])
    momentum = w.copy()  # Initial mass M=1.
    chi = settings['chi']
    photon = back * (chi / -dot(w, back))
    clock = np.zeros(2)
    delays = []
    for i, (emission, _) in sorted(cuts.items()):
        events[f'cut/{i}'] = emission
        # The future return ray and receiver have two unknown line parameters.
        speed = momentum / math.sqrt(-dot(momentum, momentum))
        distance, elapsed = np.linalg.solve(np.column_stack((back, -speed)), clock-emission)
        if min(distance, elapsed) <= 0:
            raise ValueError('Past intersection')
        reception = clock + elapsed*speed
        if i:
            delays.append(math.sqrt(-dot(reception-clock, reception-clock)))
        events[f'receive/{i}'] = reception
        clock = reception
        if i == 1:
            momentum += photon
    return dict(events={key:v.tolist() for key,v in events.items()}, tau=delays,
                J=delays[1]/(delays[0]*math.sqrt(1+2*chi)), switch_rho=rho,
                slopes=[cuts[i][1] for i in sorted(cuts)],
                final_mass=math.sqrt(-dot(momentum, momentum)))
