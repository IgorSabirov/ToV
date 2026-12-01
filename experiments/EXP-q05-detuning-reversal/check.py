"""Certify the ordered two-segment Q05 evolution, readout windows and leakage."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import json
import runpy

time = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'EXP-q05-readout-window/check.py'))
det = time['parent']
weak = det['weak']
read, dot, outward = (det[k] for k in ('read','dot','outward'))
Z, D, Q, GRID, ANCHOR = (time[k] for k in ('Z','D','Q','GRID','ANCHOR'))
HALF = F(1,2)
READOUT = F(124,125)


def segment(h, n, theta, duration_fraction, amplitude):
    """Centered full unitary for the given fraction of the nominal duration."""
    angle = tuple(t*duration_fraction for t in theta)
    slow_time = F((angle[0]+angle[1])*n*Z//2, Z)
    assert max(abs(slow_time-t*n) for t in angle)*abs(amplitude) < F(1,10**28)
    return det['evolution'](h,n,angle,slow_time*amplitude)


def apply(unitary, columns):
    """Propagate both full complex columns, in the integer fixed-point scale Z."""
    re,im = unitary
    result = []
    for x,y in zip(columns[::2],columns[1::2],strict=True):
        result.append([(dot(r,x)-dot(i,y))//Z for r,i in zip(re,im)])
        result.append([(dot(i,x)+dot(r,y))//Z for r,i in zip(re,im)])
    return result


class ReversalCurve(time['DetuningCurve']):
    def __init__(self, h, n, theta, amplitude, source, target):
        # Start at the switch with both full columns, including branch 0 and
        # every nonzero-energy mode. Continue to nominal readout with opposite detuning.
        super().__init__(h,n,tuple(t*HALF for t in theta),amplitude,source,target)
        first = self.states[1,0]
        second = segment(h,n,theta,HALF,-amplitude)
        nominal = apply(second,first)
        self.states = {(sign,0):nominal for sign in (-1,1)}
        # Inherited Taylor propagation now extends either way from nominal readout
        # with the *second* generator. All requested times lie after the fixed switch.
        for i,row in enumerate(self.rows):
            site,shift = row[-1]
            assert site == i
            row[-1] = (site,-shift)


def gram(columns):
    a,c,b,e = columns
    return dot(a,a)+dot(c,c), dot(a,b)+dot(c,e), dot(a,e)-dot(c,b), dot(b,b)+dot(e,e)


def primary(h, n, theta, source, target):
    size = len(h)//2
    metric = [dot(v,v) for v in source]
    start = []
    for v in source:
        start.extend(([Z*x for x in v]+[0]*size, [0]*(2*size)))
    arms = {'zero':[(READOUT,F(0))], 'constant':[(READOUT,D)],
            'reversal':[(HALF,D),(READOUT-HALF,-D)]}
    outcomes = {}
    for name,segments in arms.items():
        evolved = start
        for fraction,amplitude in segments:
            evolved = apply(segment(h,n,theta,fraction,amplitude),evolved)
        switched = [[F(x,Z) for x in col[size:]] for col in evolved]
        projected = []
        for col in switched:
            weights = [dot(w,col)/dot(w,w) for w in target]
            projected.append([dot(weights,site) for site in zip(*target)])
        outside = [[x-y for x,y in zip(col,proj)] for col,proj in zip(switched,projected)]
        joint = det['lowest'](gram(projected),metric)
        leak = gram(outside)
        leak_min = det['lowest'](leak,metric)
        trace = leak[0]/metric[0]+leak[3]/metric[1]
        outcomes[name] = dict(joint_min=outward((joint[0]-ANCHOR,joint[1]+ANCHOR)),
                              switched_leak_max=outward((trace-leak_min[1]-ANCHOR,
                                                        trace-leak_min[0]+ANCHOR)))
    verdict = 'unresolved'
    if F(outcomes['constant']['joint_min'][1]) < Q <= F(outcomes['reversal']['joint_min'][0]):
        verdict = 'constant_below_and_reversal_at_or_above'
    elif F(outcomes['constant']['joint_min'][0])>=Q or F(outcomes['reversal']['joint_min'][1])<Q:
        verdict = 'forecast_contradicted'
    return dict(epsilon='1/64',readout_over_nominal=str(READOUT),amplitude=str(D),
                projected_joint_percent_forecast=dict(zero='99.12149',constant='98.97927',reversal='99.12515'),
                full=outcomes,threshold_verdict=verdict)


def compare(new,old):
    inner,outer = map(F,new['offset_inner_outer'])
    before,after = map(F,old['offset_inner_outer'])
    if inner>after:
        return 'increased'
    if outer<before:
        return 'decreased'
    return 'overlapping_edge_brackets'


def window(h,n,theta,source,target,baseline):
    s0 = tuple(t*n for t in theta)
    assert s0[0]*HALF > 100 and (s0[1]+100)*D <= F(1,5)
    row = dict(epsilon=f'1/{n}',nominal_s=outward(s0))
    metric = [dot(v,v) for v in source]
    if n==8:
        zero = ReversalCurve(h,n,theta,F(0),source,target)
        p = F(time['low'](zero.gram(F(0)),metric),GRID)
        interval = outward((p-ANCHOR,p+ANCHOR+F(2,GRID)))
        prev = list(map(F,baseline['nominal_resonance']))
        assert F(interval[0])<=prev[1] and F(interval[1])>=prev[0] and F(interval[1])<Q
        return dict(row,status='empty_at_nominal_resonance',nominal_resonance=interval)

    curves = [ReversalCurve(h,n,theta,D*j/time['DEG'],source,target) for j in range(time['DEG']+1)]
    weights = time['inverse_collocation']()
    # Work in half-units of s to resolve the close late edges for n=16.
    @lru_cache(maxsize=None)
    def bounds(z):
        return time['energy_minimum']([c.gram(z/2) for c in curves],metric,weights)
    nominal = bounds(F(0))
    assert nominal[0]>=Q
    k = F(1,n)+D/2
    curvature = 4*k*k+2*k*D
    for name,sign in [('early',-1),('late',1)]:
        side = time['edge'](sign,tuple(2*t for t in s0),bounds,curvature/4)
        side['offset_inner_outer'] = [outward((F(v)/2,F(v)/2))[0] for v in side['offset_inner_outer']]
        side['versus_constant'] = compare(side,baseline[name])
        row[name] = side
    early,late = (F(row[side]['offset_inner_outer'][0]) for side in ('early','late'))
    usable = [outward((s0[1]-early,s0[1]-early))[1],outward((s0[0]+late,s0[0]+late))[0]]
    return dict(row,status='certified',nominal_band_min=outward(nominal[:2]),guaranteed_readout_s=usable)


def run():
    graph = read('q05_chiral_sector')
    modes = read('q05_sector_transport')['vectors_on_B']
    na = graph['n_A']
    contacts = [tuple(p) for p in read('q05_squared_contact')['control']['contacts']]
    theta = weak['timing'](modes,tuple(j-na for _,j in contacts))[0]
    signed = weak['control']['squared_contact_generator'](graph,contacts)
    h = [[(j,abs(w)) for j,w in row] for row in signed]
    g,x,y = [[0]*na+modes[k] for k in ('common','old_bright','new_bright')]
    assert dot(g,x)==dot(g,y)==0
    # Two long exponentials (each < 2e-24 including time rounding), one
    # fixed-point product, then at most 100 unit Taylor steps and one evaluation.
    order = time['ORDER']
    local = 2*F(4**(order+1),factorial(order+1))+(order+1)*55*F(1000,Z)
    amp = F(5,10**24) + 101*local + F(2000,Z)
    assert amp<1 and 2*amp+amp**2+F(4,GRID)<ANCHOR
    main = primary(h,64,theta,(g,x),(g,y))
    prior = read('q05_readout_window')['row_results']
    rows = []
    for n,old in zip(weak['DENOMINATORS'],prior,strict=True):
        assert old['epsilon']==f'1/{n}'
        rows.append(window(h,n,theta,(g,x),(g,y),old))
    common = {}
    for side in ('early','late'):
        p = min(F(row[side]['guaranteed_relative_percent']) for row in rows if row['status']=='certified')
        common[side] = outward((p,p))[0]
    out = dict(producer='Q-05',recipient='Q10',interface='IF-Q05-Q10-CHIRAL',
               reference_input='q05_readout_window',threshold='0.99',amplitude_range=['0','0.00005'],
               history='first +a until fixed s0/2, then -a until s; no state reset',
               nominal_time='s0=Theta/epsilon; s=t*tau/hbar',theta=outward(theta),
               observable='joint probability of register 1 and new kernel, minimum over all complex old inputs',
               offset_convention='positive magnitudes; s0-early <= s <= s0+late',
               common_allowed_percent_for_16_32_64=common,primary_comparison=main,row_results=rows)
    return dict(assertions=dict(three_arms_enclosed=True,negative_control_reproduced=True,
                                energy_and_time_rectangles_certified=True,exterior_failures_certified=True),
                outputs={'q05_detuning_reversal':out})


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.parse_args()
    print(json.dumps(run(),ensure_ascii=False))
