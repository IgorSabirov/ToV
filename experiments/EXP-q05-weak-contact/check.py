"""Enclose the four full Hamiltonian evolutions by fixed-point scaling and squaring."""
import argparse
from fractions import Fraction as F
from itertools import pairwise
import json
from math import factorial, isqrt
from operator import mul
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
control = runpy.run_path(str(ROOT/'experiments/EXP-q05-squared-contact/check.py'))
solver = control['solver']
DENOMINATORS = (8, 16, 32, 64)
SCALE = 10**40
ORDER = 32
AMP_BUDGET = F(1, 10**24)


def sqrt_bounds(q):
    scaled = isqrt(q.numerator*SCALE**2 // q.denominator)
    return F(scaled,SCALE), F(scaled+1,SCALE)


def atan_inverse_bounds(q):
    terms = [F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(40)]
    partial = sum(terms)
    return partial, partial + F(1,81*q**81)


def timing(modes, bsites):
    """T has the singular values of the overlap on the two visited B sites."""
    def compression(keys):
        return tuple(sum(F(modes[k][i]*modes[k][j], solver['dot'](modes[k],modes[k]))
                         for k in keys) for i,j in ((bsites[0],bsites[0]),bsites,(bsites[1],bsites[1])))
    a,b,c = old = compression(('common','old_bright'))
    x,y,z = new = compression(('common','new_bright'))
    trace = a*x+2*b*y+c*z
    det = solver['determinant'](old)*solver['determinant'](new)
    dl,du = sqrt_bounds(det)
    sum_lo, sum_hi = sqrt_bounds(trace+2*dl)[0], sqrt_bounds(trace+2*du)[1]
    diff_lo, diff_hi = sqrt_bounds(trace-2*du)[0], sqrt_bounds(trace-2*dl)[1]
    sigma_lo = ((sum_lo-diff_hi)/2, (sum_hi-diff_lo)/2)
    sigma_hi = ((sum_lo+diff_lo)/2, (sum_hi+diff_hi)/2)
    al,au = atan_inverse_bounds(5)
    bl,bu = atan_inverse_bounds(239)
    theta = (7*(16*al-4*bu)/sum_hi, 7*(16*au-4*bl)/sum_lo)
    angle = (theta[0]*sigma_lo[0], theta[1]*sigma_lo[1])
    u = F(((angle[0]+angle[1])*SCALE//2), SCALE)
    assert 0 < angle[0] <= angle[1] < 2
    sin_u = sum((-1)**k*u**(2*k+1)/factorial(2*k+1) for k in range(25))
    err = F(2**51,factorial(51)) + max(abs(u-a) for a in angle)
    assert sin_u > err
    return theta, ((sin_u-err)**2, (sin_u+err)**2), sigma_lo, sigma_hi


def exponential(rows, d, theta):
    """Return integer entries representing SCALE times exp(theta B/2); B=2d A_epsilon."""
    n = len(rows)
    half = n//2
    b = [[(j, w*(d if (i<half)==(j<half) else 1)) for j,w in row] for i,row in enumerate(rows)]
    bnorm = max(sum(abs(w) for _,w in row) for row in b)
    mid = F((theta[0]+theta[1])*SCALE//2, SCALE)
    squarings = 0
    while mid*bnorm > 2**squarings:
        squarings += 1
    step = mid/(2*2**squarings)
    assert step*bnorm <= F(1,2)
    term = [[SCALE*int(i==j) for j in range(n)] for i in range(n)]
    total = [row[:] for row in term]
    for k in range(1,ORDER+1):
        term = [[(sum(w*term[h][j] for h,w in row)*step.numerator)//(k*step.denominator)
                 for j in range(n)] for row in b]
        total = [[x+y for x,y in zip(p,q)] for p,q in zip(total,term)]
    for _ in range(squarings):
        cols = list(zip(*total))
        total = [[sum(map(mul,a,col))//SCALE for col in cols] for a in total]
    # The true exponential is orthogonal. A square propagates an error e<=1
    # by at most 3e, and entrywise flooring adds at most n/SCALE in operator norm.
    rounding = F(n,SCALE)
    tail = F(2,2**(ORDER+1)*factorial(ORDER+1))
    bound = 3**squarings*(tail+(2*ORDER+1)*rounding)
    bound += max(abs(mid-t) for t in theta)*bnorm/2
    assert bound < AMP_BUDGET
    return total, squarings


def outward(bounds):
    grid = solver['GRID']
    lower,upper = bounds
    return solver['render']((lower*grid//1, -((-upper*grid)//1)))


def distance(a,b):
    return (max(0, a[0]-b[1], b[0]-a[1]), max(abs(a[0]-b[1]),abs(a[1]-b[0])))


def measure(graph, modes, rows, d, theta, forecast):
    n, na = len(graph['sites']), graph['n_A']
    unitary, squarings = exponential(rows,d,theta)
    g,x,y = [[0]*na+modes[key] for key in ('common','old_bright','new_bright')]
    dot = solver['dot']
    metric = (dot(g,g), 0, dot(x,x))
    assert dot(g,x)==dot(g,y)==0
    # On sheet 1 the B components of both input columns share a common -i.
    switched = [[F(dot(row[:n],v), SCALE) for row in unitary[n:]] for v in (g,x)]
    pairs = ((0,0),(0,1),(1,1))
    s = tuple(dot(switched[i],switched[j]) for i,j in pairs)
    good = tuple(sum(dot(switched[i],w)*dot(switched[j],w)/dot(w,w) for w in (g,y))
                 for i,j in pairs)
    leak = solver['add'](s,good,-1)
    err = tuple(q*(2*AMP_BUDGET+AMP_BUDGET**2) for q in metric)
    def extremum(form, minimum, denominator=metric, denom_error=(0,0,0)):
        return solver['render'](solver['enclose'](form,denominator,err,denom_error,minimum))
    pmin = extremum(s,True)
    lmax = extremum(leak,False)
    p_range = tuple(map(F,pmin))
    l_range = tuple(map(F,lmax))
    return dict(epsilon=f'1/{d}', s=outward((theta[0]*d,theta[1]*d)),
                p_min_switch=pmin, max_joint_leakage=lmax,
                min_joint_target=extremum(good,True), min_conditional_target=extremum(good,True,s,err),
                abs_switch_error=outward(distance(p_range,forecast)),
                leakage_over_epsilon_squared=outward((l_range[0]*d*d,l_range[1]*d*d)),
                scaling_squarings=squarings)


def change(left,right):
    a,b = map(F,left)
    c,d = map(F,right)
    if d < a:
        return 'decreases'
    if c > b:
        return 'increases'
    return 'unresolved'


def run():
    graph = control['read']('q05_chiral_sector')
    modes = control['read']('q05_sector_transport')['vectors_on_B']
    config = control['read']('q05_squared_contact')
    edges = [tuple(edge) for edge in config['control']['contacts']]
    rows = control['squared_contact_generator'](graph,edges)
    theta,forecast,sigma_lo,sigma_hi = timing(modes, tuple(b-graph['n_A'] for _,b in edges))
    results = [measure(graph,modes,rows,d,theta,forecast) for d in DENOMINATORS]
    changes = [dict(pair=[a['epsilon'],b['epsilon']],
                    max_joint_leakage=change(a['max_joint_leakage'],b['max_joint_leakage']),
                    abs_switch_error=change(a['abs_switch_error'],b['abs_switch_error']))
               for a,b in pairwise(results)]
    checks = dict(four_frozen_denominators=len(results)==4, common_timing=theta[1]-theta[0]<F(1,10**35),
                  two_coupled_modes=sigma_lo[0]>0, forecast_precision=forecast[1]-forecast[0]<F(1,10**30),
                  bounded_exponentials=True)
    out = dict(producer='Q-05',recipient='Q10',interface='IF-Q05-Q10-CHIRAL',
               input_contact='q05_squared_contact', time_unit='s=t*tau/hbar',
               protocol='Theta=7*pi/(sigma_min+sigma_max); s=Theta/epsilon',
               theta=outward(theta), sigma_min=outward(sigma_lo), sigma_max=outward(sigma_hi),
               projected_switch_probability=outward(forecast), amplitude_error_upper='1e-24',
               interval_format='closed lower/upper bounds; probabilities are fractions of one',
               row_results=results, adjacent_changes=changes)
    return dict(assertions=checks,outputs={'q05_weak_contact':out} if all(checks.values()) else {})


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.parse_args()
    report=run()
    print(json.dumps(report,ensure_ascii=False))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
