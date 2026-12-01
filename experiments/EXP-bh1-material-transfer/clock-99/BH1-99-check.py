"""BH1 and PR 99, independent dimensionless controls. Run with Python 3.11+."""
import argparse
from bisect import bisect_right
import cmath
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from urllib.request import urlopen
from fractions import Fraction as F


def simpson(func, a, b, panels=1024):
    h = (b - a) / panels
    odd = math.fsum(func(a + h*i) for i in range(1, panels, 2))
    even = math.fsum(func(a + h*i) for i in range(2, panels, 2))
    return h * (func(a) + 4*odd + 2*even + func(b)) / 3


def curvature_from_sections(r, mu):
    """Unit AdS radius, f=1+r²-mu/r², round S³. Independent curvature contraction."""
    f = 1 + r*r - mu/r**2
    df = 2*r + 2*mu/r**3
    ddf = 2 - 6*mu/r**4
    return ddf**2 + 6*(df/r)**2 + 12*((1-f)/r**2)**2


def ads_shell(mu, radius, gamma=0.01, energy=2, panels=1024):
    def lapse(r):
        f = 1 + r*r - mu/r**2
        b = 1 + gamma*(40 + 72*mu**2/r**8)
        return b / math.sqrt(energy**2 - b*f)
    return simpson(lapse, radius/2, radius, panels)


def check_ads():
    for mu in (F(0), F(5, 16), F(2)):
        for r in (F(1, 4), F(1, 2), F(1)):
            assert curvature_from_sections(r, mu) == 40 + 72*mu**2/r**8
    for x in (F(1, 2), F(1)):
        assert (2*x*x + 1) / x == 3  # 2*pi*LT is the same
    rows = []
    for radius in (0.25, 1/16, 1/64, 1/1024):
        entry = {'r_over_L': radius}
        times = []
        for name, mu in [('thermal_AdS', 0), ('small_BH', 5/16), ('large_BH', 2)]:
            ts = [ads_shell(mu, r) for r in (radius, radius/2)]
            for r, t in zip((radius, radius/2), ts):
                assert abs(ads_shell(mu, r, panels=2048)/t - 1) < 5e-11
            entry[name] = ts[1]/ts[0]
            times.append(ts[0])
        entry['large_over_small_interval'] = times[2]/times[1]
        rows.append(entry)
    last = rows[-1]
    for name, target in [('thermal_AdS', .5), ('small_BH', 4), ('large_BH', 4),
                         ('large_over_small_interval',math.sqrt(32/5))]:
        assert abs(last[name] - target) < 2e-5
    return rows


def radiation_field_basis(ratio, panels):
    """Real fundamental solutions (1,0),(0,1) of homogeneous KG; reusable for all modes."""
    def rhs(u, state):
        a, da, b, db = state
        friction = 1.5/u
        frequency2 = 1 + u**-4
        return (da, -friction*da-frequency2*a, db, -friction*db-frequency2*b)
    u = 1.0
    state = (1.0, 0.0, 0.0, 1.0)
    records = [(u, state)]
    for stop in (ratio, ratio*ratio):
        start = u
        step = (stop-start)/panels
        for j in range(panels):
            u = start + j*step
            k1 = rhs(u, state)
            k2 = rhs(u+step/2, [a+step*k/2 for a,k in zip(state,k1)])
            k3 = rhs(u+step/2, [a+step*k/2 for a,k in zip(state,k2)])
            k4 = rhs(u+step, [a+step*k for a,k in zip(state,k3)])
            state = tuple(a+step*(i+2*j2+2*k+l)/6 for a,i,j2,k,l in zip(state,k1,k2,k3,k4))
            records.append((start+(j+1)*step, state))
        u = stop
    return records


def matched_modes(ratio, panels):
    records = radiation_field_basis(ratio, panels)
    a1, _, b1, _ = records[panels][1]
    assert a1 > 0 and b1 > 0
    result = []
    for v in (0, 1):
        # An exact first-interval match using only the midpoint basis.
        w = (a1 + v*b1)/a1
        z = complex(v,w)
        phases = []
        rates = []
        current_errors = []
        phase = 0.0
        previous = 1+0j
        for u,(a,da,b,db) in records:
            phi = a + z*b
            derivative = da + z*db
            phase += cmath.phase(phi/previous)
            previous = phi
            phases.append(phase)
            rates.append(w/(u**1.5*abs(phi)**2))
            current_errors.append(abs(u**1.5*(phi.conjugate()*derivative).imag/w-1))
        intervals = [phases[panels], phases[-1]-phases[panels]]
        for start, width, exact in [(0,ratio-1,intervals[0]),(panels,ratio*ratio-ratio,intervals[1])]:
            part = rates[start:start+panels+1]
            integ = (part[0]+part[-1]+4*sum(part[1:-1:2])+2*sum(part[2:-1:2]))*width/(3*panels)
            assert abs(integ-exact) < 1e-9
        assert max(current_errors) < 1e-9
        result.append(dict(v=v,w=w,first=intervals[0],second=intervals[1],
                           ratio=intervals[1]/intervals[0],max_relative_flux_error=max(current_errors)))
    assert abs(result[0]['first']-result[1]['first']) < 1e-10
    assert abs(result[0]['ratio']-result[1]['ratio']) > .1
    return result


BACKGROUND = ('https://raw.githubusercontent.com/IgorSabirov/vm-lab/'
              'd503ee0f1f89c99c8560803dc46277d544ef15ba/reproductions/'
              'BBN_COSMO_20261120/results/44719756079/output_background.tsv')
BACKGROUND_SHA = 'b8ad6f56e718df65306dec8327859c4df93df315526d9ee0bef2a3a6a79b0527'


def archived_clocks(data, scale_ratio, start_mev, stride, alpha=None):
    """Read geometric cuts on the pinned tabulation. The plasma is a spectator."""
    assert hashlib.sha256(data).hexdigest() == BACKGROUND_SHA
    rows = list(csv.DictReader(io.StringIO(data.decode()), delimiter='\t'))[::stride]
    temps = [-math.log(float(row['T [MeV]'])) for row in rows]
    a = [math.log(float(row['a [1]'])) for row in rows]
    t = [math.log(float(row['t [s]'])) for row in rows]
    h = [math.log(float(row['H [s^-1]'])) for row in rows]

    def index(axis, x):
        if not axis[0] <= x < axis[-1]:
            raise ValueError('cut outside tabulation')
        return bisect_right(axis, x)-1

    def slope(axis, values, j):
        return (values[j+1]-values[j])/(axis[j+1]-axis[j])

    def interpolate(axis, values, x):
        j = index(axis, x)
        return values[j] + (x-axis[j])*slope(axis,values,j)

    lo = interpolate(temps, a, -math.log(start_mev))
    cuts = [lo + j*math.log(scale_ratio)/2 for j in range(3)]
    times = [math.exp(interpolate(a,t,x)) for x in cuts]

    def kretschmann(j, x):
        log_h = h[j] + (x-a[j])*slope(a,h,j)
        exponent = slope(a,h,j)
        return 12*math.exp(4*log_h)*(1+(1+exponent)**2)

    first_k = kretschmann(index(a,lo), lo)

    def interval(left, right, beta):
        points = [left] + [x for x in a if left < x < right] + [right]
        pieces = []
        for x0,x1 in zip(points,points[1:]):
            j = index(a,(x0+x1)/2)
            def rate(x):
                log_h = h[j] + (x-a[j])*slope(a,h,j)
                return math.sqrt(1+beta*kretschmann(j,x)/first_k)*math.exp(-log_h)
            pieces.append(simpson(rate,x0,x1,16))
        return math.fsum(pieces)

    ratios = {}
    for label,beta in [('background',0), ('unit_at_each_start',1),
                       ('shared_alpha',first_k*alpha if alpha is not None else 1)]:
        vals = [interval(x0,x1,beta) for x0,x1 in zip(cuts,cuts[1:])]
        ratios[label] = vals[1]/vals[0]
    from_t = (times[2]-times[1])/(times[1]-times[0])
    return dict(T_start_MeV=start_mev, stride=stride, times_s=times, K0_per_s4=first_k,
                ratio_from_tabulated_times=from_t, ratio_via_H=ratios)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--background', type=Path, help='pinned output_background.tsv')
    source.add_argument('--archived-bbn', action='store_true', help='fetch the pinned BBN table')
    args = parser.parse_args()
    s = (1.471/.2928)**(1/3)
    curves = {}
    for beta in (0,.01,1,100):
        factor = lambda u: math.sqrt(1+beta/u**4)
        curves[beta] = simpson(factor,s,s*s)/simpson(factor,1,s)
    modes = matched_modes(s,1024)
    finer = matched_modes(s,2048)
    for a,b in zip(modes,finer):
        for k in ('first','second','ratio','w'):
            assert abs(a[k]-b[k]) < 1e-9
    mpl = 1.2209e22  # MeV, unreduced, natural units
    H = 1.66*math.sqrt(10.75)/mpl  # at T_gamma = 1 MeV
    beta_example = 24*H**4/mpl**2  # unit coupling, m_probe = 1 MeV
    result = dict(ads5=check_ads(), radiation=dict(entropy_ratio=s**3,
                  scale_ratio=s,time_ratio=s*s,duration_H0=(s*s-1)/2,
                  baseline=s,curvature_dominated=1/s,interpolating_clock=curves,
                  matched_KG_modes=finer,beta_at_one_MeV=beta_example))
    if args.background or args.archived_bbn:
        if args.background:
            data = args.background.read_bytes()
        else:
            with urlopen(BACKGROUND, timeout=30) as response:
                data = response.read()
        alpha = 1/archived_clocks(data, s, 1., 1)['K0_per_s4']
        result['shared_alpha_s4'] = alpha
        result['archived_background'] = [archived_clocks(data,s,temperature,stride,alpha)
                                         for temperature in (4,1,.5) for stride in (1,2)]
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
