"""Invert only the three calibration areas; predict receivers on the expanding sheet."""
import json
import math
from pathlib import Path
from scipy.optimize import brentq

F = math.sqrt(3/16)
SHAPES = {'full': (0., 1.), 'early': (0., .5), 'late': (.5, 1.)}
RADII = (.20, .45, .75, 1.10, 1.60)


def advance(state, t, frequency):
    rho, v = state
    co, si = math.cos(frequency*t), math.sin(frequency*t)
    return rho*co+v*si/frequency, v*co-rho*frequency*si


def history(q, i, shape, coupling):
    on, width = 2*q+i, q+i
    left, right = SHAPES[shape]
    bounds = (0., on+left*width, on+right*width, on+width, 9*q+8*i)
    freqs = (F, math.sqrt((3/8+coupling*3/16)/2), F, F)
    state = (0., 1.)
    for u, end, freq in zip(bounds, bounds[1:], freqs):
        yield u, end, freq, state
        state = advance(state, end-u, freq)


def calibrated(areas, shape):
    near, far, off = areas
    if not (0 < near < far < 1/F**2 and off > far):
        raise ValueError('Areas outside the declared calibration domain')
    q, on = (math.asin(F*math.sqrt(a))/F for a in (near, far))
    i = on-2*q
    if i <= 0:
        raise ValueError('Nonpositive I duration')

    def endpoint(coupling):
        return list(history(q, i, shape, coupling))[-1][3]

    def residual(coupling):
        return endpoint(coupling)[0]-math.sqrt(off)

    coupling = 0. if abs(residual(0)) < 3e-13 else brentq(residual, 0., 5., xtol=2e-14)
    if endpoint(coupling)[1] <= 0:
        raise ValueError('Contact ends after the first turning point')
    cuts = {}
    for u, end, f, state in history(q, i, shape, coupling):
        turn = math.atan2(state[1], f*state[0])/f
        span = min(end-u, turn)
        upper = advance(state, span, f)[0]
        for r in RADII:
            if r not in cuts and state[0] <= r <= upper:
                dt = brentq(lambda t: advance(state, t, f)[0]-r, 0., span, xtol=1e-15)
                cuts[r] = u+dt
        if turn <= end-u:
            break
    if set(cuts) != set(RADII):
        raise ValueError('Cut missing before turning point or next contact')
    windows = {}
    for r in RADII[-2:]:
        times = [cuts[k] for k in (*RADII[:3], r)]
        stamps = [math.sqrt(2)*t if n < 2 else math.sqrt(2)*times[1]
                  + math.sqrt(2.5)*(t-times[1]) for n, t in enumerate(times)]
        ratio = (stamps[3]-stamps[2])/(stamps[1]-stamps[0])
        windows[str(r)] = {'stamps': stamps, 'D_over_C': ratio}
    return {'q': q, 'i': i, 'lambda': coupling, 'windows': windows}


def forecasts(areas):
    return {case: {shape: calibrated(values, shape) for shape in SHAPES}
            for case, values in areas.items()}


if __name__ == '__main__':
    areas = json.loads(Path(__file__).with_name('areas.json').read_text())
    print(json.dumps(forecasts(areas), indent=2))
