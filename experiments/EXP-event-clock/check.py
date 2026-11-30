"""Test a normalized null-cone clock and the independent ADD clock controls."""
import argparse
import cmath
import json
import math
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TOLERANCE = 2e-9


def integrate_clock(a, b, dz, steps, initial_slope=1.0):
    """Integrate the optical equation for p=d(radius)/du and the affine u."""
    def rhs(radius, slope):
        return -radius * dz(radius)**2 * slope / 4, 1 / slope

    slope, affine = initial_slope, 0.0
    h = (b - a) / steps
    for i in range(steps):
        x = a + i*h
        s1, u1 = rhs(x, slope)
        s2, u2 = rhs(x + h/2, slope + h*s1/2)
        s3, u3 = rhs(x + h/2, slope + h*s2/2)
        s4, u4 = rhs(x + h, slope + h*s3)
        slope += h*(s1 + 2*s2 + 2*s3 + s4)/6
        affine += h*(u1 + 2*u2 + 2*u3 + u4)/6
    return initial_slope / slope, initial_slope * affine


def main(deep):
    steps = 1024 if deep else 256
    dz = lambda radius: 2 / radius
    b01, d01 = integrate_clock(.25, .5, dz, steps)
    b12, d12 = integrate_clock(.5, 1, dz, steps)
    b02, d02 = integrate_clock(.25, 1, dz, steps)
    _, rescaled = integrate_clock(.25, 1, dz, steps, initial_slope=7)
    _, zero_shear = integrate_clock(1, 2, lambda r: 0.0, steps)
    # z=sin²(pi*(r-1)): both z and dz vanish at the two cuts.
    bump_b, bump_d = integrate_clock(1, 2, lambda r: math.pi*math.sin(2*math.pi*(r-1)), steps)
    widths = []
    brackets = []
    for cells in (2, 4, 8, 16):
        width = .75 / cells
        # For dz/dr=2/r the exact p0/p(r)=r/(1/4).
        left = sum((.25 + i*width) / .25 * width for i in range(cells))
        right = sum((.25 + (i+1)*width) / .25 * width for i in range(cells))
        widths.append(right - left)
        brackets.append((left, right))

    word_model = runpy.run_path(str(HERE.parent/'EXP-charge-orbits'/'check.py'))
    words = word_model['calculate'](16)
    lengths = [len(w) for w in words['periodic_words']]
    growing = (1, 12, 2)
    sizes = [len(growing)]
    for _ in range(10):
        growing = word_model['step'](growing)
        sizes.append(len(growing))
    named = runpy.run_path(str(HERE.parent/'EXP-r130-crosscheck'/'r130_reference.py'))
    seed = state = named['named']((1, 0, 0))
    orbit = []
    while named['canonical'](state) not in orbit and len(orbit) < 7:
        orbit.append(named['canonical'](state))
        state = named['forward'](state, (1,-1))
    # At either step duration, and on different logarithm branches, restore U in site basis.
    def shift_error(duration, winding):
        phases = [2*math.pi*k/6 for k in range(6)]
        energies = [(phase + 2*math.pi*winding*k)/duration for k, phase in enumerate(phases)]
        return max(abs(sum(cmath.exp(1j*(phase*(i-j) - energy*duration))
                           for phase, energy in zip(phases, energies))/6 - ((i-j)%6 == 1))
                   for i in range(6) for j in range(6))

    errors = [shift_error(s, w) for s, w in [(1.0, 0), (3.25, 0), (1.0, 1)]]
    checks = {
        'exact_example': max(abs(x-y) for x,y in zip([b01,b12,b02,d01,d12,d02],
                                                      [2,2,4,3/8,3/4,15/8])) < TOLERANCE,
        'transport_and_composition': abs(d01 + b01*d12 - d02) < TOLERANCE and abs(b01*b12 - b02) < TOLERANCE,
        'naive_local_sum_fails': abs(d01+d12-d02) > .7,
        'affine_gauge': abs(rescaled - d02) < TOLERANCE,
        'endpoint_shapes_insufficient': abs(zero_shear-1) < TOLERANCE and bump_d > 1.5,
        'bounds_and_refinement': all(l < d02 < r for l,r in brackets)
            and all(abs(w-2*v) < TOLERANCE for w,v in zip(widths,widths[1:])),
        'ADD_size_counterexample': lengths == [3,4,4,3] and words['assertions']['same_sector']
            and all(n == t+4 for t,n in enumerate(sizes) if t >= 2),
        'named_period': len(orbit) == 6 and named['equal'](state, seed),
        'spectral_scale_and_alias': max(errors) < TOLERANCE,
    }
    return dict(assertions=checks, steps=steps, segments=[d01,d12], transported=d02,
                naive=d01+d12, expansion_ratios=[b01,b12,b02], brackets=brackets,
                equal_endpoint_profiles=[zero_shear,bump_d], bump_expansion_ratio=bump_b,
                ADD_word_lengths=lengths, ADD_growing_lengths=sizes, named_period=len(orbit),
                spectral_matrix_errors=errors)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast','deep'], required=True)
    result = main(parser.parse_args().profile == 'deep')
    print(json.dumps(result, sort_keys=True))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
