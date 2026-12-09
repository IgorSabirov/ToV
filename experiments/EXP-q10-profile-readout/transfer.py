"""Transfer a single near-contact calibration to two schedules of the far contact."""
import json
import math
import sys
from pathlib import Path

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from calibration import ARCHIVE
from forecast import F, SHAPES, advance

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/'EXP-q10-meeting-pulse'), str(HERE.parent/'EXP-q10-lorentz')]
from optics import reception


def segments(start, width, amplitude, shape, strength):
    left, right = SHAPES[shape]
    yield 0., start+left*width, F
    yield start+left*width, start+right*width, math.sqrt((3/8+strength*amplitude)/2)
    yield start+right*width, start+width, F


def endpoint(parts):
    state = (0., 1.)
    for start, end, frequency in parts:
        state = advance(state, end-start, frequency)
    return state


def read_far(parts, next_contact):
    off = parts[-1][1]
    state = (0., 1.)
    num = (0., 1.)
    cuts, ode_cuts = {}, {}
    radii = (.2, .45, .75, 1.6)

    def crossing(radius):
        def event(t,z):
            return z[0]-radius
        event.direction = 1
        return event

    def turn(t,z):
        return z[1]
    turn.terminal = True
    turn.direction = -1
    for start,end,f in [*parts, (off,next_contact,F)]:
        if end == start:
            continue
        span = min(end-start, math.atan2(state[1], f*state[0])/f)
        upper = advance(state, span, f)[0]
        for r in radii:
            if r not in cuts and state[0] <= r <= upper:
                cuts[r] = start+brentq(lambda dt: advance(state, dt, f)[0]-r, 0., span, xtol=1e-15)
        sol = solve_ivp(lambda t,z: (z[1],-f*f*z[0]), (start,end), num, events=
                        [crossing(r) for r in radii]+[turn], method='DOP853',
                        max_step=.15, rtol=1e-13, atol=2e-15)
        if not sol.success:
            raise RuntimeError(sol.message)
        for r, times in zip(radii, sol.t_events[:-1], strict=True):
            if len(times):
                ode_cuts.setdefault(r,float(times[0]))
        state = advance(state,span,f)
        num = sol.y[:,-1]
        if end == off:
            assert not sol.t_events[-1].size and state[1] > 0
            area, ode_area = state[0]**2, float(num[0]**2)
        if len(sol.t_events[-1]) or (end >= off and len(cuts) == len(radii)):
            break
    assert set(cuts) == set(ode_cuts) == set(radii)
    marks = reception([cuts[r] for r in radii], 0.)
    times = [ode_cuts[r] for r in radii]
    numeric = [math.sqrt(2)*u if j < 2 else math.sqrt(2)*times[1]+math.sqrt(2.5)*(u-times[1])
               for j,u in enumerate(times)]
    error = max(abs(area-ode_area), *(abs(a-b) for a,b in zip(marks,numeric,strict=True)))
    assert error < 1e-10
    return dict(area_off=area, marks=marks, D_over_C=(marks[3]-marks[2])/(marks[1]-marks[0]),
                max_two_solver_error=error)


def run():
    archive = json.loads(ARCHIVE.read_text())
    # The only optical calibration data come from the near preparation.
    near = archive['optical']['d2_iq1.0'][1]['first_pulse']
    q = math.asin(F*math.sqrt(near['on']['area']))/F
    area_near = near['off']['area']
    for distance, bounds, amplitude in ((2,(1,2),'9/64'),(3,(3,5),'3/16')):
        for table in 'AB':
            native = archive['native'][f'{distance}_{table}_native']
            assert (native['first']['hit'],native['first']['end']) == bounds
            assert native['carrier_kk_at_hit'] == amplitude
            if distance == 3:
                assert next(row['h'] for row in native['trace'][5:] if row['overlap']) == 17
    results = {}
    for shape in SHAPES:
        def residual(lam):
            rho,_ = endpoint(segments(q,q,9/64,shape,lam))
            return rho-math.sqrt(area_near)
        lam = brentq(residual, 0., 5., xtol=2e-14)
        far = {}
        for ratio in (1., .125):
            i = ratio*q
            parts = list(segments(2*q+i,i+q,3/16,shape,lam))
            assert endpoint(parts)[1] > 0
            far[str(ratio)] = read_far(parts,9*q+8*i)
        results[shape] = dict(coupling_from_near=lam,far=far)
    # Now check the previously published full-profile numerical control.
    for ratio, calc in results['full']['far'].items():
        old = archive['optical'][f'd3_iq{ratio}'][1]
        assert abs(calc['area_off']-old['first_pulse']['off']['area']) < 1e-10
        assert max(abs(a-b) for a,b in zip(calc['marks'],old['receiver']['1.6']['proper_stamps'],
                                          strict=True)) < 1e-10
    return dict(origin='retrospective conditional model transfer', near_on=near['on']['area'],
                near_off=area_near, q=q, far_radii=[.2,.45,.75,1.6], cases=results,
                physical_area=None, physical_ticks=None)


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
