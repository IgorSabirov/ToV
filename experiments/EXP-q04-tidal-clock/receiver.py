"""Acquire three latches by moving one b-port spectator at each spring release."""
import math
from geometry import R, levels, local_tide, prepare, survey

RATE = 32768
# Apparatus settings. The forecasting program receives no coupling value.
DEVICE_GAIN = 0.5


def discharge(tide, gain, step):
    # Velocity Verlet, then linear interpolation of the descending zero.
    omega2 = 1 + gain*float(tide)
    if omega2 <= 0:
        raise ValueError('Spring has no restoring force')
    q, v = 1., 0.
    for n in range(math.ceil(8 / step)):
        v -= step*omega2*q/2
        following = q + step*v
        if following <= 0:
            return step*(n + q/(q-following))
        v -= step*omega2*following/2
        q = following
    raise ValueError('No release in acquisition window')


def acquire(momentum, *, flat=False, uncoupled=False, step=1/1024, rotation=0, labels=None,
            initial_tick=0, calibration_only=False, omit_pulse=None):
    ring, start = prepare(momentum, rotation, labels)
    mesh, distances, gates = survey(ring, start)
    values = [1]*len(ring) if flat else levels(ring)
    shadow = tuple((u, 2 if u == start else 0) for u, _ in ring)
    elapsed = 0.
    counter, emitted, missed = initial_tick, 0, 0
    events, trace = [], []
    for _ in range(len(mesh)):
        name, = (u for u, w in shadow if w == 2)
        end = math.floor(RATE*elapsed)
        failed = int(omit_pulse is not None and emitted < omit_pulse <= end)
        counter += end - emitted - failed
        missed += failed
        emitted = end
        r = distances[name]
        if gates.get(r) == name:
            events.append({'r': r, 'name': name, 'tick': counter})
        if r == (2 if calibration_only else 1):
            return {'events': events, 'trace': trace, 'lost_ticks': missed,
                    'latched': [e['tick'] for e in events]}
        field = local_tide(values, mesh.index(name))
        wait = discharge(field, 0 if uncoupled else DEVICE_GAIN, step)
        trace.append({'departure': name, 'r': r, 'E': str(field), 'dwell': wait})
        elapsed += wait
        shadow = R['transport'](shadow)
    raise ValueError('Did not reach all stations')


def read(latches, lost_ticks):
    if lost_ticks or len(latches) != 3 or any(type(n) is not int for n in latches):
        raise ValueError('Incomplete clock packet')
    t0, t1, t2 = latches
    if not t0 < t1 < t2:
        raise ValueError('Disordered or unresolved clock interval')
    return (t2-t1)/(t1-t0)
