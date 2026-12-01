"""Follow physical port events in R130, the held #99 ring, and both #100 metrics."""
import argparse
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
import math
from pathlib import Path
import sys
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent/'EXP-q04-tidal-clock'))
from geometry import R, analytic_tide, levels, local_tide, prepare, survey
from receiver import DEVICE_GAIN, RATE, discharge


def address(name, atom):
    bits = []
    while name[0] in ('l', 'r'):
        bits.append('0' if name[0] == 'l' else '1')
        name = name[1]
    if name != atom:
        raise ValueError('Expected a single cylinder on the original marked atom')
    return ''.join(reversed(bits))


def field(ring, label):
    i, = (i for i, (_, word) in enumerate(ring) if word == label)
    return local_tide(levels(ring), 2*i)


def radiation_pattern(ring):
    # Only the two radiation ports are visible to this detector.
    return sorted(bits & 12 for _, bits in ring if bits & 12)


class ReunionClock:
    def __init__(self):
        self.armed = False
        self.count = 0

    def observe(self, pattern):
        if pattern == [4,8]:
            self.armed = True
        elif pattern == [12]:
            if self.armed:
                self.count += 1
            self.armed = False
        else:
            raise ValueError('Lost or duplicated radiation marker')


def active_orbit(depth, rotation=0, atoms=(0, 1, 2)):
    ring = tuple((('atom', i), s) for i, s in zip(atoms, (1,2,12)))
    ring = ring[rotation:]+ring[:rotation]
    atom, = (u for u, s in ring if s == 12)
    seen, errors = set(), 0
    stamps, samples = [], []
    material = ReunionClock()
    elapsed = 0.
    for t in range(depth+1):
        middle = R['interact'](ring, (1,-1))
        material.observe(radiation_pattern(middle))
        errors += (material.count != t)
        left, = (u for u,s in middle if s == 8)
        right, = (u for u,s in middle if s == 4)
        p, q = address(left, atom), address(right, atom)
        errors += (p != '0'+'1'*t or q != '1'+'0'*t)
        seen.add(q)
        stamps.append(math.floor(elapsed*RATE))
        nxt = R['transport'](middle, 2)
        center, = (u for u,s in nxt if s == 12)
        errors += (center != R['join'](R['right'](left),R['left'](right))
                   or not R['equal'](nxt,R['forward'](ring,(1,-1))))
        # Cut is seen just AFTER I: wait at the 4 port for Q, then at 12 for I.
        e_q, e_i = field(middle, 4), field(nxt, 12)
        errors += (e_q != Fraction(-6,11) or e_i != Fraction(-12,7))
        if t in (0, 1, 2, depth):
            samples.append(dict(t=t, b2_prefix=p, a2_prefix=q, material_tick=material.count,
                                electronic_mark=stamps[-1], E_before_Q=str(e_q), E_before_I=str(e_i)))
        elapsed += discharge(e_q,DEVICE_GAIN,1/2048)+discharge(e_i,DEVICE_GAIN,1/2048)
        if t < depth:
            material.observe(radiation_pattern(nxt))
        ring = nxt
    exact = math.pi*(math.sqrt(7)+math.sqrt(11/8))/2
    gaps = [b-a for a,b in zip(stamps, stamps[1:])]
    return dict(depth=depth, unique_right_cuts=len(seen), registered_reunions=material.count,
                errors=errors, samples=samples,
                first_mark=stamps[0], last_mark=stamps[-1], tick_gap_range=[min(gaps),max(gaps)],
                clock_period=exact, mean_numerical_period=elapsed/(depth+1),
                max_continuous_mark_error=max(abs(mark-RATE*t*exact) for t,mark in enumerate(stamps)))


def held_return(momentum):
    ring, start = prepare(momentum)
    mesh, distances, _ = survey(ring,start)
    shadow = tuple((u, 2 if u == start else 0) for u,_ in ring)
    elapsed = 0.
    path = []
    for i in range(len(mesh)+1):
        u, = (u for u,w in shadow if w == 2)
        path.append({'half_step':i,'name':u,'d':distances[u],'tick':math.floor(RATE*elapsed)})
        elapsed += discharge(local_tide(levels(ring),mesh.index(u)), DEVICE_GAIN,1/1024)
        shadow = R['transport'](shadow)
    return path


def cap_curvature(k, cutoff):
    # Common C2 response for both black holes, with derivative w.r.t. K.
    if k <= cutoff:
        return k, 1.
    if k >= 2*cutoff:
        return 1.5*cutoff, 0.
    u = (k-cutoff)/cutoff
    return cutoff*(1+u-u**3+u**4/2), 1-3*u*u+2*u**3


def bh_comparison(profile):
    folder = HERE.parent/'EXP-bh1-two-energy-clock'
    spec = spec_from_file_location('bh1_receiver',folder/'receiver.py')
    receiver = module_from_spec(spec)
    spec.loader.exec_module(receiver)
    original_metric = receiver.local_metric
    cfg = json.loads((folder/'setup.json').read_text())
    run = {'fast':'RUN-20261201-175cb2189dac', 'deep':'RUN-20261201-6b654636f2d7'}[profile]
    archived = json.loads((ROOT/'results'/run/'stdout.txt').read_text())
    min_cut = min(p['outer']/4 for p in archived['packets'])
    max_mu = max(z*z*(1+z*z) for z in cfg['horizon_radii'].values())
    cutoff = 40+72*max_mu**2/(min_cut/2)**8
    alpha = cfg['coupling']
    max_k_sampled = 0.
    def capped_metric(r, horizon, coupling):
        nonlocal max_k_sampled
        f, df, k1, dk = original_metric(r,horizon,1.)
        k = k1-1
        max_k_sampled = max(max_k_sampled,k)
        if k <= cutoff:
            return original_metric(r,horizon,coupling)
        val, slope = cap_curvature(k,cutoff)
        return f,df,1+coupling*val,coupling*slope*dk

    matched = []
    with patch.object(receiver,'local_metric',capped_metric):
        for item in archived['packets']:
            z = cfg['horizon_radii'][item['branch']]
            g = 0 if item['control'] == 'coupling_off' else alpha
            rec = receiver.record(z,item['outer'],cfg['probe_energy'],g,
                                  {'fast':2048,'deep':4096}[profile])
            matched.append(dict(branch=item['branch'],control=item['control'],outer=item['outer'],
                                stamps=rec['stamps'],same=rec['stamps']==item['stamps']))
    # Compare normalized shell times below the cutoff (no extrapolation from the 11 packets).
    tails = []
    for branch,z in cfg['horizon_radii'].items():
        mu = z*z*(1+z*z)
        def shell(r, capped):
            def dt(u):
                x = r*u
                f = 1+x*x-mu/x**2
                k = 40+72*mu**2/x**8
                b = 1+alpha*(cap_curvature(k,cutoff)[0] if capped else k)
                return r*math.sqrt(b)/math.sqrt(cfg['probe_energy']**2/b-f)
            n = 256
            h = .5/n
            return h/3*(dt(.5)+dt(1)+sum((2 if j%2==0 else 4)*dt(.5+j*h) for j in range(1,n)))
        r = min_cut/32
        row = dict(branch=branch,outer=r)
        for label, capped in [('power',False),('capped',True)]:
            a,b = shell(r,capped),shell(r/2,capped)
            row[label] = dict(first=a,second=b,D=b/a)
        tails.append(row)
    return dict(source_run=run,cutoff=cutoff,min_cut=min_cut,max_sampled_over_cutoff=max_k_sampled/cutoff,
                matches=matched,tails=tails)


def run(profile):
    n = {'fast':12, 'deep':64}[profile]
    native = active_orbit(n)
    rotated = active_orbit(n,1,(19,5,53))
    held = {k:held_return(p) for k,p in [('A',0),('B',2)]}
    donor = bh_comparison(profile)
    fields = {analytic_tide(c,j) for c in product((1,2,3), repeat=4) for j in (2,3)}
    e1,e2 = min(fields),max(fields)
    half_bounds = [math.pi/(2*math.sqrt(1+DEVICE_GAIN*float(e))) for e in (e2,e1)]
    duplicate = ReunionClock()
    for pattern in ([12], [4,8], [4,8], [12], [12], [12]):
        duplicate.observe(pattern)
    checks = dict(
        reunion_detector=duplicate.count==1 and native['registered_reunions']==n,
        native_recurrence_and_two_ports=native['errors']==0 and native['unique_right_cuts']==n+1,
        atom_rename_and_rotation=rotated==native,
        spring_time=abs(native['mean_numerical_period']-native['clock_period'])<2e-7,
        all_clock_gaps_positive=min(native['tick_gap_range'])>0,
        curvature_bounds=(e1,e2)==(Fraction(-12,7),Fraction(12,5)),
        held_99_primary_and_next=all([p[i]['tick'] for i in (0,2,3,4)] == ticks for p,ticks in
                                  [(held['A'],[0,106538,166895,218366]),(held['B'],[0,85374,128438,179910])]),
        finite_held_return=all(p[0]['name']==p[-1]['name'] and len(p)==nmesh+1 and
                               [e['d'] for e in p]==[(4-j)%nmesh for j in range(nmesh+1)]
                               for p,nmesh in [(held['A'],12),(held['B'],8)]),
        all_BH1_stamps_match=len(donor['matches'])==11 and all(r['same'] for r in donor['matches']),
        capped_law_beyond_registered_range=donor['max_sampled_over_cutoff']<1,
        deep_tail_discrimination=all(abs(r['power']['D']-4)<2e-8 and
                                     abs(r['capped']['D']-.25)<2e-8 for r in donor['tails']),
        smooth_join=all(cap_curvature(k,1.)==s for k,s in [(1.,(1.,1.)),(2.,(1.5,0.))]))
    return dict(assertions=checks,active=native,held=held,bh1=donor,
                E_bounds=[str(e1),str(e2)],half_wait_bounds=half_bounds)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    result = run(parser.parse_args().profile)
    print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
