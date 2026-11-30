"""Response of the same eight-species channel, with the small derivative integrated directly."""
import argparse
import json
from pathlib import Path
import runpy

import numpy as np
import scipy
from scipy.integrate import solve_ivp

BASE = runpy.run_path(str(Path(__file__).resolve().parents[1]/'EXP-bbn-binding-feedback'/'check.py'))


def tangent(inputs, coupling, tolerance, method, photon_fraction=1.):
    f, y0, logt, start, end = BASE['rate_system'](inputs, photon_fraction)
    data = inputs['doc']
    temp = np.log(data['history']['T_gamma_MeV'])
    knots = np.r_[inputs['plasma']['weak_T_MeV'],
                  np.array(data['rates']['reactions'][0]['T9'])*0.08617333262]
    crossings = np.interp(np.log(knots),temp[::-1],logt[::-1])
    grid = np.unique(np.r_[logt,crossings,end])
    state = np.r_[y0,0.,0.,np.zeros(10)]
    # S = 1e9 * dy/dg. Imaginary perturbation follows the tangent without subtracting nearby RHS values.
    scale = 1e9
    eps = 1e-21
    def augmented(v, state):
        x, s = state[:10], state[10:]
        dy = f(v, x+1j*eps*s, coupling+1j*eps*scale)
        return np.r_[dy.real, dy.imag/eps]
    error = 0.
    for stop in grid[(grid>start)&(grid<=end)]:
        sol = solve_ivp(augmented,(start,stop),state,method=method,rtol=tolerance,
                        atol=np.r_[np.full(8,tolerance*1e-7),tolerance*1e-3,tolerance*1e-7,
                                   np.full(8,tolerance*1e-6),tolerance*1e-2,tolerance*1e-2])
        if not sol.success:
            raise RuntimeError(sol.message)
        error = max(error, np.max(np.abs(BASE['BARYONS'] @ sol.y[10:18])) / scale)
        start, state = stop, sol.y[:,-1]
    y,s = state[:8],state[10:18]/scale
    return dict(Yp=4*s[5],D_H=(s[2]*y[1]-y[2]*s[1])/y[1]**2,
                time_s=state[19]/scale,max_baryon_derivative=error)


def main(profile):
    data = BASE['read_inputs']()
    tol = 1e-7 if profile=='fast' else 2e-8
    methods = {tag:tangent(data,g,tol,'BDF') for tag,g in [('zero',0),('half',0.5),('one',1)]}
    fine = tangent(data,0.5,tol/5,'Radau')
    fields = ('Yp','D_H','time_s')
    # Fundamental theorem of calculus in g. Compare midpoint, Simpson and a second integrator.
    delta = {k:(methods['zero'][k]+4*methods['half'][k]+methods['one'][k])/6 for k in fields}
    secants = {}
    for h in (1000,10000):
        minus,plus = (BASE['integrate'](data,sgn*h,2e-9) for sgn in (-1,1))
        secants[str(h)]={k:(plus['delta_t_fixed_a_s' if k=='time_s' else k]-
                           minus['delta_t_fixed_a_s' if k=='time_s' else k])/(2*h) for k in fields}
    mid = methods['half']
    fractions = {str(f): tangent(data,0,tol,'BDF',photon_fraction=f) for f in (0.,0.5)}
    rad = fractions['0.0']
    half = fractions['0.5']
    photon = methods['zero']
    zero_fraction = -rad['D_H']/(photon['D_H']-rad['D_H'])
    bracket = {name:tangent(data,0,tol,'Radau',photon_fraction=zero_fraction+offset)
               for name,offset in [('below',-0.01),('at',0.),('above',0.01)]}
    secant_error = max(abs(s[k]/delta[k]-1) for k in fields for s in secants.values())
    tangent_error = {k:abs(photon[k]/delta[k]-1) for k in fields}
    baryon_error = max(x['max_baryon_derivative'] for x in
                       [fine,*methods.values(),*fractions.values(),*bracket.values()])
    checks = dict(zero_bracket=bracket['below']['D_H']<0<bracket['above']['D_H'] and
                  abs(bracket['at']['D_H']) < 1e-4*abs(photon['D_H']),
        reported_linear_range=max(tangent_error.values())<2e-5,partition_time=abs(rad['time_s']/photon['time_s']-1)<1e-5,
        partition_response=all(abs(half[k]-(rad[k]+photon[k])/2)<0.001*abs(photon[k]) for k in ('Yp','D_H'))
                           and abs(rad['D_H']/photon['D_H']-1)>0.1,
        sensitivity_conserves_baryons=baryon_error<1e-20,
        solver_refinement=max(abs(fine[k]/delta[k]-1) for k in fields)<2e-5,
        homotopy_quadrature=max(abs(mid[k]/delta[k]-1) for k in fields)<0.0001,
        amplified_secants=secant_error<2e-4,
        signs=delta['Yp']<0 and delta['D_H']>0 and delta['time_s']>0)
    print(json.dumps(dict(assertions={k:bool(v) for k,v in checks.items()},delta_g0_to_g1=delta,
        tangent=methods,refined_Radau=fine,zero_photon_fraction=zero_fraction,
        radau_root_and_flanks=bracket,maximum_baryon_residual=baryon_error,
        maximum_secant_relative_error=secant_error,tangent_vs_finite_relative=tangent_error,amplified_secants=secants,photon_fraction_tangent_at_zero=fractions,dependencies={'numpy':np.__version__,'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),required=True)
    raise SystemExit(0 if main(p.parse_args().profile) else 1)
