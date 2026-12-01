"""Synthetic instrument: evolve the timelike geodesic in proper time; detect 3-volumes."""

from math import pi, sqrt

# These electronics parameters are private to the instrument, outside the forecaster.
TICK_RATE = 2**23
PHASE = 0.317


def orbital_volume(r):
    return 2*pi**2*r**3


def local_metric(r, horizon, coupling):
    # The independently prepared spherical metric is labelled by its horizon.
    mu = horizon**2*(1+horizon**2)
    f = 1 + r*r - mu/r**2
    df = 2*r + 2*mu/r**3
    d2f = 2 - 6*mu/r**4
    d3f = 24*mu/r**5
    angular = (1-f)/r**2
    mixed = df/r
    curvature = d2f*d2f + 6*mixed*mixed + 12*angular*angular
    gradient = (2*d2f*d3f + 12*mixed*(d2f/r-df/r**2)
                + 24*angular*(-df/r**2-2*angular/r))
    return f, df, 1+coupling*curvature, coupling*gradient


def hermite_position(u, a, da, b, db, step):
    return ((2*u**3-3*u**2+1)*a + (u**3-2*u**2+u)*step*da
            + (-2*u**3+3*u**2)*b + (u**3-u**2)*step*db)


def record(horizon, outer, energy, coupling, steps_per_unit, crossings=3):
    # Start outside the first detector. x=r/outer, s=tau*speed_at_launch/outer.
    start = 1.125
    f, _, b, _ = local_metric(start*outer, horizon, coupling)
    speed2 = (energy/b)**2 - f/b
    time_unit = outer/sqrt(speed2)
    thresholds = [orbital_volume(outer/k) for k in (1,2,4)][:crossings]
    step = 1/steps_per_unit
    position, speed = start, -1.
    stamps = []
    max_constraint_error = 0.
    for j in range(40*steps_per_unit):
        def acceleration(x):
            f, df, b, db = local_metric(x*outer,horizon,coupling)
            return outer/(2*speed2)*(-2*(energy/b)**2*db/b - df/b + f*db/b**2)

        a1 = acceleration(position)
        v2 = speed + step*a1/2
        a2 = acceleration(position+step*speed/2)
        v3 = speed + step*a2/2
        a3 = acceleration(position+step*v2/2)
        v4 = speed + step*a3
        a4 = acceleration(position+step*v3)
        new_x = position+step*(speed+2*v2+2*v3+v4)/6
        new_v = speed+step*(a1+2*a2+2*a3+a4)/6
        if not 0 < new_x < position or new_v >= 0:
            raise ArithmeticError('invalid ingoing step')

        f, _, b, _ = local_metric(new_x*outer,horizon,coupling)
        expected = (energy/b)**2 - f/b
        max_constraint_error = max(max_constraint_error, abs(new_v**2*speed2/expected-1))
        while len(stamps)<len(thresholds) and orbital_volume(new_x*outer) <= thresholds[len(stamps)]:
            lo, hi = 0.,1.
            for _ in range(48):
                mid = (lo+hi)/2
                x = hermite_position(mid,position,speed,new_x,new_v,step)
                if orbital_volume(x*outer) > thresholds[len(stamps)]:
                    lo = mid
                else:
                    hi = mid
            tau = (j+(lo+hi)/2)*step*time_unit
            stamps.append(180019+round(tau*TICK_RATE+PHASE))
        if len(stamps)==len(thresholds):
            return {'stamps':stamps,'surface_volumes':thresholds,
                    'steps':j+1,'max_relative_constraint_error':max_constraint_error}
        position, speed = new_x,new_v
    raise ArithmeticError('third crossing not registered')
