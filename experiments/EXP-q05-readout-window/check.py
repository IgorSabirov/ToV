"""Certify both time edges for all detunings and all old zero modes."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from heapq import heappop, heappush
from math import ceil, comb, factorial, isqrt, lcm
from pathlib import Path
import json
import runpy

parent = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'EXP-q05-detuning-window/check.py'))
weak = parent['weak']
read, dot, outward = (parent[k] for k in ('read','dot','outward'))
Z = parent['Z']
D = F(1, 20000)
Q = F(99, 100)
GRID = 10**26
DEG = 8
ORDER = 40
ANCHOR = F(1, 10**20)
# Error of x-interpolation in normalized operator norm: |sD| <= 1/5.
# Equispaced Lagrange weights sum in modulus to at most (2m)^m / m!.
# The last term covers conversion and <= 30 subdivisions of integer Bernstein controls.
INTERP = F(1, 5**(DEG+1)*factorial(DEG+1)) + F((2*DEG)**DEG, factorial(DEG))*ANCHOR
ERR = ceil(GRID*INTERP) + 10000


def inverse_collocation():
    """Map the values at j/m to degree-m Bernstein controls, with exact weights."""
    rows = []
    for j in range(DEG+1):
        x = F(j, DEG)
        rows.append([comb(DEG,i)*x**i*(1-x)**(DEG-i) for i in range(DEG+1)]
                    + [F(i==j) for i in range(DEG+1)])
    for j,row in enumerate(rows):
        pivot = row[j]
        assert pivot
        row[:] = [a/pivot for a in row]
        for i,other in enumerate(rows):
            if i != j:
                factor = other[j]
                rows[i] = [a-factor*b for a,b in zip(other,row)]
    weights = []
    for row in rows:
        vals = row[DEG+1:]
        denom = lcm(*(v.denominator for v in vals))
        weights.append(([int(v*denom) for v in vals],denom))
    return weights


class DetuningCurve:
    """Two full propagated source columns at one fixed physical detuning."""
    def __init__(self, h, d, theta, delta, source, target):
        n = len(h)//2
        self.target = target
        self.norms = [dot(w,w) for w in target]
        self.n = n
        self.den = lcm(2*d,2*delta.denominator)
        shift = int(delta*self.den/2)
        self.rows = [[(j,w*(self.den//(2 if (i<n)==(j<n) else 2*d))) for j,w in row]
                     + [(i,-shift if i<n else shift)] for i,row in enumerate(h)]
        assert max(sum(abs(w) for _,w in row) for row in self.rows) <= 4*self.den
        slo,shi = [t*d for t in theta]
        smid = F((slo+shi)*Z//2,Z)
        assert max(abs(smid-s) for s in (slo,shi))*delta < F(1,10**28)
        re,im = parent['evolution'](h,d,theta,smid*delta)
        start = [[dot(row[:n],v) for row in mat] for v in source for mat in (re,im)]
        self.states = {(sign,0): start for sign in (-1,1)}
        self.polynomials = {}

    def polynomial(self, sign, k):
        """Taylor coefficients of the eight source/target overlaps on a unit cell."""
        key = (sign,k)
        if key not in self.polynomials:
            if key not in self.states:
                self.polynomial(sign,k-1)
            power = self.states.pop(key)
            total = [v[:] for v in power]
            coeff = []
            for order in range(ORDER+1):
                coeff.append([dot(w,v[self.n:]) for w in self.target for v in power])
                if order == ORDER:
                    break
                den = self.den*(order+1)
                power = [[sum(weight*vec[j] for j,weight in row)*direction//den for row in self.rows]
                         for vec,direction in ((power[1],sign),(power[0],-sign),
                                               (power[3],sign),(power[2],-sign))]
                for i,col in enumerate(power):
                    total[i] = [a+b for a,b in zip(total[i],col)]
            self.states[sign,k+1] = total
            self.polynomials[key] = coeff
        return self.polynomials[key]

    def gram(self, h):
        k = abs(h).__floor__()
        assert k < 100
        x = abs(h)-k
        coeff = self.polynomial(-1 if h<0 else 1,k)
        value = coeff[0] if x==0 else coeff[-1]
        if x:
            for row in reversed(coeff[:-1]):
                value = [a+b*x.numerator//x.denominator for a,b in zip(row,value)]
        summed = [F(0)]*4
        for i,norm in enumerate(self.norms):
            a,c,b,e = value[4*i:4*i+4]
            for j,v in enumerate((a*a+c*c,a*b+c*e,a*e-c*b,b*b+e*e)):
                summed[j] += F(v*GRID,norm*Z**2)
        return tuple(v.__floor__() for v in summed)


def low(form, metric):
    """Integer lower bound for GRID times the smallest normalized eigenvalue (error < 2)."""
    a,r,i,b = form
    m,n = metric
    disc = (a*n-b*m)**2+4*m*n*(r*r+i*i)
    return (a*n+b*m-isqrt(disc)-1)//(2*m*n)


def split(controls):
    left, right = [], []
    while len(controls)>1:
        left.append(controls[0])
        right.append(controls[-1])
        controls = [tuple((a+b)//2 for a,b in zip(p,q)) for p,q in zip(controls,controls[1:])]
    mid = controls[0]
    return left+[mid], [mid]+right[::-1]


def energy_minimum(forms, metric, weights):
    """Bound the true minimum on the *entire* energy band; retain a violating witness."""
    controls = [tuple(dot(w,col)//den for col in zip(*forms)) for w,den in weights]
    upper,j = min((low(form,metric)+2+ceil(ANCHOR*GRID),j) for j,form in enumerate(forms))
    witness = F(j,DEG)
    def cell(c,a,b,depth):
        return (min(low(p,metric) for p in c)-ERR,a,b,depth,c)
    heap = [cell(controls,F(0),F(1),0)]
    while upper-heap[0][0] > GRID//10**10:
        _,a,b,depth,c = heappop(heap)
        assert depth < 30
        left,right = split(c)
        x = (a+b)/2
        mid_upper = low(left[-1],metric)+2+ERR
        if mid_upper < upper:
            upper,witness = mid_upper,x
        heappush(heap,cell(left,a,x,depth+1))
        heappush(heap,cell(right,x,b,depth+1))
    return F(heap[0][0],GRID), F(upper,GRID), witness


def cover(bounds, h0, h1, curvature, depth=0):
    lower = min(bounds(h0)[0],bounds(h1)[0])-curvature*(h1-h0)**2/8
    if lower >= Q:
        return 1,lower
    assert depth < 40, 'Interior time strip does not certify'
    mid = (h0+h1)/2
    a,b = cover(bounds,h0,mid,curvature,depth+1),cover(bounds,mid,h1,curvature,depth+1)
    return a[0]+b[0],min(a[1],b[1])


def edge(sign, s0, bounds, curvature):
    # Bisection proposes endpoints; the complete interior is independently covered.
    lo,hi = F(0),F(1)
    while bounds(sign*hi)[1] >= Q:
        lo,hi = hi,2*hi
        assert hi < 100
    while hi-lo > F(1,10000):
        mid = (lo+hi)/2
        lower,upper,_ = bounds(sign*mid)
        if lower >= Q:
            lo = mid
        elif upper < Q:
            hi = mid
        else:
            # Certification of the padded final bracket is independent of this proposal.
            lo,hi = mid-F(1,10000),mid+F(1,10000)
            break
    def decimal(r):
        return F(round(10**5*r),10**5)
    inner,outer = decimal(lo-F(1,5000)),decimal(hi+F(1,5000))
    assert 0 < inner < outer and outer-inner <= F(1,1000)
    cells,lower = cover(bounds,*sorted((F(0),sign*inner)),curvature)
    out_lo,out_hi,x = bounds(sign*outer)
    assert out_hi < Q
    return dict(offset_inner_outer=[outward((r,r))[0] for r in (inner,outer)],
                relative_percent_inner_outer=outward((100*inner/s0[1],100*outer/s0[0])),
                guaranteed_relative_percent=outward((100*inner/s0[1],100*inner/s0[0]))[0],
                exterior_detuning_witness=str(D*x), exterior_witness_upper=outward((out_hi,out_hi))[1],
                exterior_band_min=outward((out_lo,out_hi)), certified_time_cells=cells,
                rectangle_minimum_lower=outward((lower,lower))[0])


def evaluate(d, theta, h, source, target, baseline):
    s0 = tuple(t*d for t in theta)
    row = dict(epsilon=f'1/{d}',nominal_s=outward(s0))
    metric = [dot(v,v) for v in source]
    if d == 8:
        control = DetuningCurve(h,d,theta,F(0),source,target)
        p = F(low(control.gram(F(0)),metric),GRID)
        interval = outward((p-ANCHOR,p+ANCHOR+F(2,GRID)))
        assert F(interval[1])<Q
        return dict(row,status='empty_at_nominal_resonance',nominal_resonance=interval)
    assert F(baseline['halfwidth_bracket'][0])>=D
    assert (s0[1]+100)*D <= F(1,5)
    curves = [DetuningCurve(h,d,theta,D*j/DEG,source,target) for j in range(DEG+1)]
    weights = inverse_collocation()
    @lru_cache(maxsize=None)
    def bounds(offset):
        return energy_minimum([c.gram(offset) for c in curves],metric,weights)
    nominal = bounds(F(0))
    assert nominal[0] >= Q
    curvature = 4*(F(1,d)+D/2)**2
    early,late = (edge(sign,s0,bounds,curvature) for sign in (-1,1))
    first,last = F(early['offset_inner_outer'][0]),F(late['offset_inner_outer'][0])
    # Round the absolute usable readout interval inward, accounting for nominal-time uncertainty.
    usable = [outward((s0[1]-first,s0[1]-first))[1],outward((s0[0]+last,s0[0]+last))[0]]
    row.update(status='certified',nominal_band_min=outward(nominal[:2]),early=early,late=late,
               guaranteed_readout_s=usable)
    if d == 64:
        pilots = {}
        for eta in (F(1,1000),F(1,500)):
            off = eta*(s0[0]+s0[1])/2
            p = F(low(curves[-1].gram(off),metric),GRID)
            err = ANCHOR + F(2,GRID) + 8*eta*(s0[1]-s0[0])
            pilots[str(eta)] = outward((p-err,p+err))
        row['projection_pass_fail_order_reproduced'] = F(pilots['1/1000'][0])>Q>F(pilots['1/500'][1])
        row['joint_at_positive_band_edge_relative_lateness'] = pilots
    return row


def run():
    graph = read('q05_chiral_sector')
    modes = read('q05_sector_transport')['vectors_on_B']
    na = graph['n_A']
    edges = [tuple(p) for p in read('q05_squared_contact')['control']['contacts']]
    theta = weak['timing'](modes,tuple(j-na for _,j in edges))[0]
    signed = weak['control']['squared_contact_generator'](graph,edges)
    h = [[(j,abs(w)) for j,w in row] for row in signed]
    g,x,y = [[0]*na+modes[k] for k in ('common','old_bright','new_bright')]
    assert dot(g,x)==dot(g,y)==0
    # In normalized input coordinates the source and target frames are isometries.
    # Local errors add under exact unitary unit steps. A truncated Taylor remainder
    # for skew-Hermitian time evolution is bounded by ||K||^(k+1)/(k+1)!.
    local = 2*F(4**(ORDER+1),factorial(ORDER+1)) + (ORDER+1)*55*F(1000,Z)
    amp = F(2,10**24) + 101*local + F(1000,Z)
    assert amp < 1 and 2*amp+amp**2+F(4,GRID)<ANCHOR
    existing = read('q05_detuning_window')['row_results']
    rows = []
    for d,ref in zip(weak['DENOMINATORS'],existing,strict=True):
        assert ref['epsilon']==f'1/{d}'
        rows.append(evaluate(d,theta,h,(g,x),(g,y),ref))
    common = {}
    for side in ('early','late'):
        v = min(F(r[side]['guaranteed_relative_percent']) for r in rows if r['status']=='certified')
        common[side] = outward((v,v))[0]
    out = dict(producer='Q-05',recipient='Q10',interface='IF-Q05-Q10-CHIRAL',
               reference_input='q05_detuning_window', threshold='0.99', delta_band=['-0.00005','0.00005'],
               observable='min joint probability of register 1 and new kernel over all complex old inputs',
               nominal_time='s0=Theta/epsilon; s=t*tau/hbar', theta=outward(theta),
               offset_convention='positive magnitudes; s0-early <= s <= s0+late',
               energy_symmetry='f(s,-delta)=f(s,delta) at every readout time',
               time_edge_resolution_s='0.001', common_allowed_percent_for_16_32_64=common, row_results=rows)
    return dict(assertions=dict(negative_control=True,full_rectangles_certified=True,
                                exterior_failures_certified=True,projected_pilot_signs_checked=True),
                outputs={'q05_readout_window':out})


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.parse_args()
    print(json.dumps(run(),ensure_ascii=False))
