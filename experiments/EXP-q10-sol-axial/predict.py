"""Commit the axial-length prediction before generating detector records."""
import json
import math


def expansion_rates(state):
    c, u, w, field, velocity = state
    s = 1 / (c*c)
    theta = 2*u + w
    p = (velocity**2 - field**2) / 2
    du = -(p + 3*u*u + s) / 2
    return (c*w, du, du + theta*(u-w) + 2*s, velocity, -theta*velocity-field)


def offset(state, direction, step):
    return tuple(x + step*d for x, d in zip(state, direction, strict=True))


def forecast(preparation, time, steps):
    state = (1., 1., 1., 0., 2.) if preparation == 'A' else (1., 1., 1., 2., 0.)
    h = time / steps
    max_constraint = 0.
    for _ in range(steps):
        a = expansion_rates(state)
        b = expansion_rates(offset(state, a, h/2))
        c = expansion_rates(offset(state, b, h/2))
        d = expansion_rates(offset(state, c, h))
        state = tuple(x+h*(i+2*j+2*k+l)/6 for x,i,j,k,l in zip(state,a,b,c,d,strict=True))
        axis, u, w, field, velocity = state
        max_constraint = max(max_constraint, abs(u*u + 2*u*w - axis**-2 - (field**2+velocity**2)/2))
    ell = 2*math.log((1+math.sqrt(5))/2)
    return ell*state[0], max_constraint


def prediction():
    time = .15
    length0 = 2 * math.log((1 + math.sqrt(5)) / 2)
    rows = {}
    for tag in ('A','B'):
        length, residual = forecast(tag, time, 1024)
        coarse, _ = forecast(tag, time, 512)
        if residual > 1.e-10 or abs(coarse-length) > 1.e-11:
            raise ValueError('Prediction failed its constraint or refinement test')
        rows[tag] = dict(length=length, change=length-length0)
    return dict(proper_time=time, length0=length0, predictions=rows,
                contrast_A_minus_B=rows['A']['length']-rows['B']['length'],
                local_arc_denominators=[128,256,512,1024],
                extrapolation='(4*estimate[1024]-estimate[512])/3',
                absolute_tolerance_per_length=1.e-8, absolute_tolerance_contrast=2.e-8)


if __name__ == '__main__':
    print(json.dumps(prediction(), indent=2, allow_nan=False))
