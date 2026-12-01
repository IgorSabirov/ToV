"""Certify a continuous switch-time window at fixed readout over the full amplitude band."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from operator import mul
from pathlib import Path
import json
import runpy

rev = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'EXP-q05-detuning-reversal/check.py'))
time,weak,det = (rev[k] for k in ('time','weak','det'))
D,Q,GRID,ANCHOR = (rev[k] for k in ('D','Q','GRID','ANCHOR'))
read,dot,outward = (rev[k] for k in ('read','dot','outward'))
N = 10**7  # clock ticks per nominal s0; guarantees between ticks are analytic
END = int(rev['READOUT']*N)
MID = N//2
FRAME_SCALE = 10**27
LONG_SCALE = rev['Z']


def columns(basis, second, scale):
    cols = []
    for v in basis:
        empty = [0]*len(v)
        active = [scale*entry for entry in v]
        cols.extend((empty+active if second else active+empty, empty+empty))
    return cols


def propagate(matrix, frame):
    re,im = matrix
    result = []
    for x,y in zip(frame[::2],frame[1::2],strict=True):
        result.append([(sum(map(mul,r,x))-sum(map(mul,i,y)))//FRAME_SCALE for r,i in zip(re,im)])
        result.append([(sum(map(mul,i,x))+sum(map(mul,r,y)))//FRAME_SCALE for r,i in zip(re,im)])
    return result


class SwitchTime:
    def __init__(self, h, theta, amplitude, source, target, grade):
        self.h, self.theta, self.amplitude = h,theta,amplitude
        self.grade = grade
        self.initial = [columns(source,False,FRAME_SCALE),columns(target,True,FRAME_SCALE)]
        self.target_norms = [dot(w,w) for w in target]

    @lru_cache(maxsize=None)
    def jump(self, ticks):
        parts = rev['segment'](self.h,64,self.theta,F(ticks,N),self.amplitude)
        return [[[z*FRAME_SCALE//LONG_SCALE for z in row] for row in mat] for mat in parts]

    @lru_cache(maxsize=None)
    def frame(self, ticks, target):
        if not ticks:
            return self.initial[target]
        bit = ticks & -ticks
        return propagate(self.jump(bit),self.frame(ticks-bit,target))

    @lru_cache(maxsize=None)
    def gram(self, k):
        if self.amplitude==0 and k!=MID:
            return self.gram(MID)
        # For centered generators J H+ J = -H-. The backward target is
        # J exp(-i H+ (S-c)) J W; on the target frame the second J is a global sign.
        src = self.frame(k,False)
        dest = self.frame(END-k,True)
        aa = rr = ii = bb = F(0)
        for j,norm in enumerate(self.target_norms):
            u,v = [[a*b for a,b in zip(self.grade,row)] for row in dest[2*j:2*j+2]]
            pairs = [(dot(u,x)+dot(v,y),dot(u,y)-dot(v,x))
                     for x,y in zip(src[::2],src[1::2],strict=True)]
            (a,c),(b,e) = pairs
            den = FRAME_SCALE**4*norm
            aa += F((a*a+c*c)*GRID,den)
            rr += F((a*b+c*e)*GRID,den)
            ii += F((a*e-c*b)*GRID,den)
            bb += F((b*b+e*e)*GRID,den)
        return tuple(q.__floor__() for q in (aa,rr,ii,bb))


def point_interval(form, metric):
    p = F(time['low'](form,metric),GRID)
    return outward((p-ANCHOR,p+ANCHOR+F(2,GRID)))


def direct_control(h,theta,source,target,k):
    size = len(h)//2
    state = columns(source,False,LONG_SCALE)
    for duration,delta in [(F(k,N),D),(F(END-k,N),-D)]:
        state = rev['apply'](rev['segment'](h,64,theta,duration,delta),state)
    switched = [[F(z,LONG_SCALE) for z in col[size:]] for col in state]
    projected = []
    for col in switched:
        weights = [dot(col,w)/dot(w,w) for w in target]
        projected.append([dot(weights,site) for site in zip(*target)])
    residual = [[a-b for a,b in zip(col,p)] for col,p in zip(switched,projected)]
    metric = [dot(v,v) for v in source]
    joint = det['lowest'](rev['gram'](projected),metric)
    form = rev['gram'](residual)
    small = det['lowest'](form,metric)
    trace = form[0]/metric[0]+form[3]/metric[1]
    return dict(joint_min=outward((joint[0]-ANCHOR,joint[1]+ANCHOR)),
                switched_leak_max=outward((trace-small[1]-ANCHOR,trace-small[0]+ANCHOR)))


def intersects(a,b):
    return max(F(a[0]),F(b[0])) <= min(F(a[1]),F(b[1]))


def find_edge(bounds, outside, curvature):
    inside = MID
    assert bounds(inside)[0]>=Q>bounds(outside)[1]
    while abs(outside-inside)>5:
        mid = (inside+outside)//2
        lo,hi,_ = bounds(mid)
        if lo>=Q:
            inside = mid
        elif hi<Q:
            outside = mid
        else:
            direction = 1 if outside>inside else -1
            inside,outside = mid-5*direction,mid+5*direction
            break
    direction = 1 if outside>inside else -1
    inside -= 12*direction
    outside += 12*direction
    assert abs(inside-outside)<=100
    lo,hi,witness = bounds(outside)
    assert hi<Q

    def cover(a,b):
        width = F(b-a,N)
        lower = min(bounds(a)[0],bounds(b)[0])-curvature*width**2/8
        if lower>=Q:
            return 1,lower
        m = (a+b)//2
        assert a<m<b, 'Time strip fails the continuum threshold'
        left,right = cover(a,m),cover(m,b)
        return left[0]+right[0],min(left[1],right[1])
    cells,lower = cover(*sorted((MID,inside)))
    return dict(inner_tick=inside,outer_tick=outside,exterior_amplitude=str(D*witness),
                exterior_witness_upper=outward((hi,hi))[1],exterior_band_min=outward((lo,hi)),
                interior_probability_lower=outward((lower,lower))[0],certified_cells=cells)


def run():
    graph = read('q05_chiral_sector')
    modes = read('q05_sector_transport')['vectors_on_B']
    na = graph['n_A']
    contacts = [tuple(e) for e in read('q05_squared_contact')['control']['contacts']]
    theta = weak['timing'](modes,tuple(j-na for _,j in contacts))[0]
    s0 = tuple(t*64 for t in theta)
    signed = weak['control']['squared_contact_generator'](graph,contacts)
    h = [[(j,abs(w)) for j,w in row] for row in signed]
    n = len(h)//2
    grade = [-1]*na+[1]*(n-na)
    grade += [-v for v in grade]
    assert all(grade[i]==-grade[j] for i,row in enumerate(h) for j,_ in row)
    g,x,y = [[0]*na+modes[k] for k in ('common','old_bright','new_bright')]
    assert dot(g,x)==dot(g,y)==0
    source,target = (g,x),(g,y)
    metric = [dot(v,v) for v in source]
    # In normalized frames each jump has spectral error <2e-24 plus conversion
    # of the complex matrix and rounding of the two propagated complex columns.
    step = F(2,10**24)+F(2*len(h),FRAME_SCALE)
    error = F(0)
    for _ in range(END.bit_length()):
        error += step*(1+error)+F(4*len(h),FRAME_SCALE)
    overlap_error = 2*error+error**2
    assert 2*overlap_error+overlap_error**2+F(4,GRID)<ANCHOR
    assert rev['READOUT']*s0[1]*D <= F(1,5)
    curves = [SwitchTime(h,theta,D*j/time['DEG'],source,target,grade) for j in range(time['DEG']+1)]
    weights = time['inverse_collocation']()
    @lru_cache(maxsize=None)
    def bounds(k):
        assert 0<=k<=END
        return time['energy_minimum']([c.gram(k) for c in curves],metric,weights)

    reference = read('q05_detuning_reversal')['primary_comparison']['full']
    controls = {}
    for k,forecast in [(N//20,'98.98803'),(N//10,'99.01311')]:
        result = direct_control(h,theta,source,target,k)
        assert intersects(result['joint_min'],point_interval(curves[-1].gram(k),metric))
        result['projected_joint_percent_forecast'] = forecast
        controls[str(F(k,N))] = result
    for k,arm in [(0,'constant'),(END,'constant'),(MID,'reversal')]:
        assert intersects(point_interval(curves[-1].gram(k),metric),reference[arm]['joint_min'])
    assert intersects(point_interval(curves[0].gram(MID),metric),reference['zero']['joint_min'])
    centre = bounds(MID)
    err = F(314,10000)
    assert F(1,10)>D*s0[1]*err and (F(1,10)-D*s0[1]*err)**2>=1-centre[0]
    kappa = F(1,64)+D/2
    curvature = (2*D**2+4*kappa*D)*s0[1]**2
    left,right = (find_edge(bounds,limit,curvature) for limit in (0,END))
    def gridstr(k):
        return f'{k//N}.{k%N:07d}'
    L,R = left['inner_tick'],right['inner_tick']
    assert L<=MID-N*err and MID+N*err<=R
    for edge in (left,right):
        edge['inner_r'] = gridstr(edge.pop('inner_tick'))
        edge['outer_r'] = gridstr(edge.pop('outer_tick'))
    passes = F(controls['1/20']['joint_min'][1])<Q<=F(controls['1/10']['joint_min'][0])
    output = dict(producer='Q-05',recipient='Q10',interface='IF-Q05-Q10-CHIRAL',
                  reference_input='q05_detuning_reversal',epsilon='1/64',amplitude_range=['0','0.00005'],
                  threshold='0.99',nominal_s=outward(s0),fixed_readout_over_nominal='124/125',
                  history='one change +a to -a at r*s0, full state retained',
                  controls_at_max_amplitude=controls,forecast_order_reproduced=passes,
                  band_minimum_at_midpoint=outward(centre[:2]),conservative_midpoint_radius_r='0.0314',
                  guaranteed_switch_fraction=[gridstr(L),gridstr(R)],
                  allowed_fraction_before_after_midpoint=[gridstr(MID-L),gridstr(R-MID)],
                  left_edge=left,right_edge=right)
    return dict(assertions=dict(previous_arms_reproduced=True,two_controls_enclosed=True,
                                interior_rectangle_certified=True,exterior_failures_certified=True),
                outputs={'q05_reversal_time':output})


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.parse_args()
    print(json.dumps(run(),ensure_ascii=False))
