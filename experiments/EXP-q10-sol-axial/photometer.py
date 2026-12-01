"""Generate clock stamps from an ADM Hamiltonian and a test null ray on the Sol axis.

This module receives initial preparations, a launch time and station addresses.
It does not import the predictor or read its output.
"""
import argparse
import json
import math

PERIOD = 2 * math.log((1 + math.sqrt(5)) / 2)


def initial(tag):
    # (log a, log c, P_aLog, P_cLog, phi, P_phi); a=c=V=1 at launch of the run.
    if tag == 'A':
        return (0., 0., -4., -2., 0., 2.)
    if tag == 'B':
        return (0., 0., -4., -2., 2., 0.)
    raise ValueError(f'Unknown preparation {tag}')


def canonical(state):
    alpha, gamma, pa, pc, field, pf = state
    volume = math.exp(2*alpha + gamma)
    kinetic = (pc**2 - 2*pa*pc + 2*pf**2)/(4*volume)
    curvature = volume * math.exp(-2*gamma)
    potential = volume * field**2 / 2
    flow = (-pc/(2*volume), (pc-pa)/(2*volume),
            2*(kinetic-curvature-potential), kinetic+curvature-potential,
            pf/volume, -volume*field)
    return flow, kinetic+curvature+potential


def midpoint(flow, state, interval, steps):
    h = interval / steps
    for _ in range(steps):
        start = flow(state)
        mid_state = tuple(x+h*d/2 for x,d in zip(state,start,strict=True))
        deriv = flow(mid_state)
        state = tuple(x+h*d for x,d in zip(state,deriv,strict=True))
    return state


def advance(flow, state, interval, steps):
    coarse = midpoint(flow, state, interval, steps)
    fine = midpoint(flow, state, interval, 2*steps)
    return tuple(y+(y-x)/3 for x,y in zip(coarse,fine,strict=True))


def records(tag, time, denominators, launch_steps, stationary=False):
    # Directly integrate the initial-value problem in proper time up to emission.
    def flow(x):
        return (0.,)*6 if stationary else canonical(x)[0]

    start = advance(flow, initial(tag), time, launch_steps)
    constraints = [abs(canonical(start)[1])]
    # From emission on, integrate in fractional winding q=z/ell. State[6] is a clock.
    def with_ray(state):
        dt_dq = PERIOD * math.exp(state[1])
        return tuple(dt_dq * v for v in flow(state[:6])) + (dt_dq,)

    events = []
    for n in denominators:
        state = (*start, time)
        stamps = [time]
        for _ in range(2):
            state = advance(with_ray, state, 1/n, 12)
            stamps.append(state[-1])
            constraints.append(abs(canonical(state[:6])[1]))
        events.append(dict(N=n, proper_times=stamps))
    return events, max(constraints)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--steps', type=int, required=True)
    parser.add_argument('--time', type=float, required=True)
    parser.add_argument('--stations', nargs='+', type=int, required=True)
    args = parser.parse_args()
    if args.steps <= 0 or min(args.stations) < 3 or args.time < 0:
        parser.error('Positive integration steps, distinct sites and nonnegative launch time required')
    out = {}
    for tag in ('A','B'):
        events, residual = records(tag, args.time, args.stations, args.steps)
        out[tag] = dict(events=events, max_sampled_constraint=residual)
    out['fixed_background'] = {
        tag: records(tag,args.time,args.stations,args.steps,stationary=True)[0] for tag in ('A','B')}
    print(json.dumps(out, indent=2, allow_nan=False))
