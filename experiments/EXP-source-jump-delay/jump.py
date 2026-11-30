"""Move one Ricci step between the three existing ADD cuts of the held-out delay."""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import runpy

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
DELAY = runpy.run_path(str(ROOT/'experiments/EXP-total-source-delay/check.py'))
SHELL = runpy.run_path(str(ROOT/'experiments/EXP-contact-shell-comparison/compare.py'))
FROZEN_RUN = ROOT/'results/RUN-20261130-16f2b3d55a3b/stdout.txt'


def landau(tensor):
    """Independent mixed-tensor eigenpair check in the (+x)-directed optical tetrad."""
    a,b,d = (tensor[k] for k in ('T00','T0x','Txx'))
    trace, det = d-a,b*b-a*d
    disc = trace**2-4*det
    gap = math.sqrt(disc)
    density = (gap-float(trace))/2
    pressure = (gap+float(trace))/2
    beta = 2*float(b)/(float(a+d)+gap)
    gamma = 1/math.sqrt(1-beta*beta)
    u = np.array([gamma,gamma*beta,0,0])
    eta = np.diag([-1,1,1,1])
    matrix = np.array([[a,b,0,0],[b,d,0,0],[0,0,0,0],[0,0,0,0]],dtype=float) @ eta
    targets = [-density,0,0,pressure]
    omega = gamma*(1-beta)
    return dict(trace=str(trace),determinant_tx=str(det),discriminant=str(disc),density=density,
                pressure=pressure,beta=beta,u=u.tolist(),norm=float(u @ eta @ u),
                eigen_error=float(max(abs(np.sort(np.linalg.eigvals(matrix))-targets))),
                normalized_eigenvector_error=float(max(abs(matrix@u+density*u))),
                null_projection_error=abs((density+pressure)*omega**2-float(tensor['Tkk'])))


def matched_cut(radius, switch, before, after):
    """Continue both u and p=d(rho)/du at a finite step in Rkk."""
    k0,k1 = before/2,after/2
    if radius<=switch:
        return DELAY['arrival'](radius,before), math.sqrt(1-k0*radius**2)
    p_at_step = math.sqrt(1-k0*switch**2)
    constant = p_at_step**2+k1*switch**2
    frequency = math.sqrt(k1)
    factor = frequency/math.sqrt(constant)
    du = (math.asin(radius*factor)-math.asin(switch*factor))/frequency
    return DELAY['arrival'](switch,before)+du, math.sqrt(constant-k1*radius**2)


def trajectory(radii, switch, before, after, chi):
    # Each pair gives the right endpoint and the curvature in the open shell to its left.
    shells = [(r,before if r<=switch else after) for r in radii]
    numerical = DELAY['CONTROL']['crossed_cuts'](shells,weyl=0.)
    arrivals = {r:s['u'] for r,s in zip(radii,numerical,strict=True)}
    exact = [matched_cut(r,switch,before,after) for r in radii]
    u0,u1,u2 = [t for t,p in exact]
    errors = [abs(v['u']-t) for v,(t,p) in zip(numerical,exact,strict=True)]
    slopes = [s['p'] for s in numerical]
    slope_error = max(abs(p-ref[1]) for p,ref in zip(slopes,exact,strict=True))
    return dict(shell_Rkk=[ricci for r,ricci in shells],cut_u=list(arrivals.values()),cut_p=slopes,
                receiver=DELAY['read_detector'](arrivals,radii,chi),analytic_J=(u2-u1)/(u1-u0),
                max_u_error=max(errors),max_p_error=slope_error)


def main():
    frozen = json.loads(FROZEN_RUN.read_text())
    chi = frozen['chi']
    radii = frozen['J_radii']['ADD']
    saved = json.loads(DELAY['SHELL_RUN'].read_text())['full_steps']
    w = SHELL['decorate'](5,5)
    x = SHELL['prepare'](w)
    init = dict(word=w, masks=[5,5], initial_j=[0,0], directions=[4,0],
                carriers=list(x.carriers.values()), totals=list(x.totals()))
    tensors = {'before':DELAY['source'](init)}
    for name in ('old','absorption'):
        tensors[name] = DELAY['source'](saved[name]['55'])
    spectral = {key:landau(t) for key,t in tensors.items()}
    before = float(tensors['before']['Tkk'])
    shifts = []
    for switch in radii:
        pair = {name:trajectory(radii,switch,before,float(tensors[name]['Tkk']),chi)
                for name in ('old','absorption')}
        old,new = (pair[key]['receiver'] for key in ('old','absorption'))
        shifts.append(dict(switch=switch,**pair,delta_J=old['J']-new['J'],
                           relative_J=old['J']/new['J']-1,
                           delta_corrected_second=old['corrected_second']-new['corrected_second']))
    paths = [s[key] for s in shifts for key in ('old','absorption')]
    eta_scale = frozen['common_scale']
    reference = frozen['old_minus_absorption']['ADD']['J_relative']
    checks = dict(
        original_preparation=x.totals()==(10,4) and tensors['before']['Txx']==Fraction(1,4)
            and tensors['before']['Tkk']==Fraction(3,8),
        same_final_sources=all(tensors[k]['Tkk']==Fraction(frozen['sources'][k]['Tkk'])
                               for k in ('old','absorption')),
        mixed_tensor=all(max(v['eigen_error'],v['normalized_eigenvector_error'],
                             abs(v['norm']+1),v['null_projection_error'])<1e-12 for v in spectral.values())
                     and [v['discriminant'] for v in spectral.values()]==['33/64','833/1024','369/1024'],
        same_three_cuts=radii==[0.2,0.45,0.75] and [s['switch'] for s in shifts]==radii
                        and chi==1/8 and frozen['W']==0,
        analytic_vs_event_solver=all(max(p['max_u_error'],p['max_p_error'],
                  abs(p['analytic_J']-p['receiver']['J']))<1e-10 and min(p['cut_p'])>0 for p in paths),
        common_prefix=all(s['old']['cut_u'][:i+1]==s['absorption']['cut_u'][:i+1] and
                          s['old']['cut_p'][:i+1]==s['absorption']['cut_p'][:i+1] for i,s in enumerate(shifts)),
        receiver_correction=all(abs(p['receiver']['corrected_second']-eta_scale*p['receiver']['du2'])<1e-12
            and abs(p['receiver']['J']-p['receiver']['affine_ratio'])<1e-12 for p in paths),
        early_or_middle=all(s['delta_J']>0 and s['delta_corrected_second']>0 for s in shifts[:2]),
        terminal_step=shifts[-1]['delta_J']==shifts[-1]['delta_corrected_second']==0
                      and shifts[-1]['old']['analytic_J']==shifts[-1]['absorption']['analytic_J'])
    print(json.dumps(dict(assertions=checks, radii=radii, Rkk={k:str(t['Tkk']) for k,t in tensors.items()},
              W=0,chi=chi,reference_frozen_relative_J=reference,steps=shifts,landau=spectral,
              dependencies={'numpy':np.__version__,'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    parser.parse_args()
    raise SystemExit(0 if main() else 1)
