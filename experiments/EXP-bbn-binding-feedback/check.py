"""Paired nuclear-rate inputs with a compensated binding-energy perturbation to the background."""
import argparse
from hashlib import sha256
import io
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import scipy
from scipy.integrate import solve_ivp

HASHES = {
    'canonical.json': 'd66174d1ada7ee8f5d0e97f8dc00e58e26bc42f5a391362055a1dc567973d136',
    'linx.npz': '3435bbc970b50948029d2426d10d31dd05687f038eb71074b9c2cb854816f584',
    'primat.npz': '11cc5671b4019dcf71a5d41f3e23df1f41ae9f0df60eb89626a8a406d0d42a00',
    'plasma.npz': 'a0d61fe28a4c725c6d0f67a17c9e52c7c983d74e64e43edc62e34c67a3ddb15d',
    'rate_parameters.npz': '63688d5d86f7481d4b03cf21b2cddcd9bd09e0c5a495bd29772954e827f960a0',
}
SPECIES = ['n', 'p', 'd', 't', 'He3', 'a', 'Li7', 'Be7']
BARYONS = np.array([1, 1, 2, 3, 3, 4, 7, 7])
BINDING = np.array([0, 0, 2.22457, 8.48180, 7.71804, 28.29566, 39.2451, 37.6008])
MEV_G = 1.78266192e-27     # mass equivalent of one MeV, grams
HBARC = 1.973269804e-11    # MeV cm
G_CGS = 6.67430e-8
START, END = 245, 300


def read_inputs():
    records = {}
    with ZipFile(Path(__file__).with_name('baseline.zip')) as archive:
        for name, digest in HASHES.items():
            raw = archive.read(name)
            if sha256(raw).hexdigest() != digest:
                raise ValueError('Unexpected baseline member: '+name)
            if name.endswith('.json'):
                records['doc'] = json.loads(raw)
            else:
                with np.load(io.BytesIO(raw), allow_pickle=False) as npz:
                    records[name[:-4]] = dict(npz)
    return records


def rate_system(inputs, photon_fraction=1.):
    doc = inputs['doc']
    history = doc['history']
    plasma = inputs['plasma']
    baseline = inputs['primat']
    assert list(baseline['species']) == SPECIES == doc['rates']['species']
    times = baseline['time_s']
    initial = baseline['Y'][START]
    logt = np.log(history['time_s'])
    loga = np.log(history['scale_factor'])
    logtemp = np.log(history['T_gamma_MeV'])
    slopes = np.diff(loga)/np.diff(logt)
    reactions = doc['rates']['reactions']
    grids = [r['T9'] for r in reactions]
    assert all(g == grids[0] for g in grids)
    grid = np.array(grids[0])
    table = np.array([r['values'] for r in reactions])
    alpha, beta, gamma = inputs['rate_parameters']['reverse_alpha_beta_gamma']
    lhs, rhs = [np.array([[r[side].get(s, 0) for s in SPECIES] for r in reactions])
                for side in ('reactants', 'products')]
    change = (rhs-lhs).T
    assert np.all(BARYONS @ change == 0)
    # Each directed channel uses at most two nuclides. A repeated pair carries 1/2!.
    def indices(counts):
        lists = [[i for i, count in enumerate(row) for _ in range(count)] for row in counts]
        return ([v[0] for v in lists], [v[1] if len(v)==2 else 8 for v in lists],
                np.array([len(v)==2 for v in lists]), np.array([0.5 if len(v)==2 and v[0]==v[1] else 1 for v in lists]))
    li, lj, lpair, lsym = indices(lhs)
    ri, rj, rpair, rsym = indices(rhs)
    def evaluate(v, state, coupling, diagnostics=False):
        t = math.exp(v)
        j = min(max(logt.searchsorted(v)-1, 0), len(slopes)-1)
        h0 = slopes[j]/t
        mix = (v-logt[j])/(logt[j+1]-logt[j])
        temp0 = math.exp(logtemp[j]+mix*(logtemp[j+1]-logtemp[j]))
        xloga = loga[j]+mix*(loga[j+1]-loga[j])
        dilution = math.exp(3*(loga[0]-xloga))
        rho_b = plasma['rho_b_g_cm3'][0] * dilution
        nb = history['n_b_cm3'][0] * dilution
        w = state[8]
        b = BINDING @ (state[:8]-initial)
        z = -coupling * nb*w*MEV_G/(3*h0*h0/(8*math.pi*G_CGS))
        heat = photon_fraction*coupling*nb*(b-w)*HBARC**3/(math.pi**2*temp0**4/15)
        root = np.sqrt(1+z)
        temp = temp0 * (1+heat)**0.25
        if diagnostics:
            return (z/(root+1), heat, b, w, h0)
        t9 = temp/0.08617333262
        k = np.searchsorted(grid, np.real(t9))-1
        if not 0 <= k < len(grid)-1:
            raise ValueError('Temperature outside the common nuclear rate table')
        f = table[:,k]+(table[:,k+1]-table[:,k])*((t9-grid[k])/(grid[k+1]-grid[k]))
        rev = f*alpha*t9**beta*np.exp(gamma/t9)
        y = np.append(state[:8], 1.)
        flux = (f*lsym*np.where(lpair,rho_b,1.)*y[li]*y[lj]
               -rev*rsym*np.where(rpair,rho_b,1.)*y[ri]*y[rj])
        dy = change @ flux
        weak_grid = plasma['weak_T_MeV']
        def weak_rate(values):
            real_t = np.real(temp)
            value = np.interp(real_t, weak_grid, values)
            if not np.iscomplexobj(temp) or not weak_grid[0] < real_t < weak_grid[-1]:
                return value
            i = weak_grid.searchsorted(real_t)-1
            return value + (temp-real_t)*(values[i+1]-values[i])/(weak_grid[i+1]-weak_grid[i])
        weak = weak_rate(plasma['n_to_p_s_inv'])*y[0] - weak_rate(plasma['p_to_n_s_inv'])*y[1]
        dy[0] -= weak
        dy[1] += weak
        return np.r_[dy*t/root, slopes[j]*(b-w), -t*z/(root*(root+1))]
    v0, v1 = np.log(times[[START,END]])
    return evaluate, initial, logt, v0, v1


def integrate(inputs, coupling, tolerance):
    field, initial, logt, v0, v1 = rate_system(inputs)
    def evaluate(v, state, diagnostics=False):
        return field(v, state, coupling, diagnostics)

    state = np.r_[initial, 0., 0.]
    # Restart exactly at the knots of the archived piecewise power-law a(t).
    stops = [*logt[(logt>v0) & (logt<v1)], v1]
    initial_v = v0
    max_charge_error = 0.
    for stop in stops:
        sol = solve_ivp(evaluate, (initial_v,stop), state, method='BDF',
                        rtol=tolerance, atol=np.r_[np.full(8, tolerance*1e-7), tolerance*1e-3, tolerance*1e-7])
        if not sol.success:
            raise RuntimeError(sol.message)
        max_charge_error = max(max_charge_error, float(max(abs(BARYONS @ sol.y[:8]-1))))
        state = sol.y[:,-1]
        initial_v = stop
    h, heat, b, w, h0 = evaluate(v1, state, True)
    return dict(Yp=4*state[5], D_H=state[2]/state[1], delta_H_over_H=h,
                delta_t_fixed_a_s=state[9], delta_log_a_fixed_t_linear=-h0*state[9],
                photon_heat_fraction=heat, binding_gain_MeV_per_baryon=b, dilution_integral_MeV=w,
                max_baryon_error=max_charge_error)


def replay(inputs, key):
    """First variation from the independently archived abundance trajectory, without using the ODE."""
    h=inputs['doc']['history']
    data=inputs[key]
    indices=slice(START,END+1)
    tk=data['time_s'][indices]
    t=np.geomspace(tk[0],tk[-1],4097)
    logt=np.log(h['time_s'])
    loga=np.log(h['scale_factor'])
    a=np.exp(np.interp(np.log(t),logt,loga))
    x=a/a[0]
    binding=(data['Y'][indices]-data['Y'][START]) @ BINDING
    gain=np.interp(np.log(t),np.log(tk),binding)
    w=np.r_[0,np.cumsum(np.diff(x)*(gain[1:]+gain[:-1])/2)]/x
    nb=h['n_b_cm3'][0]*(h['scale_factor'][0]/a)**3
    slopes=np.diff(loga)/np.diff(logt)
    rate=slopes[np.clip(np.searchsorted(logt,np.log(t))-1,0,len(slopes)-1)]/t
    dh=-nb*w*MEV_G/(2*3*rate**2/(8*math.pi*G_CGS))
    return dict(delta_t_fixed_a_s=float(np.trapezoid(-dh,t)),delta_H_over_H=float(dh[-1]))


def main(profile):
    inputs = read_inputs()
    tol = 1e-8 if profile == 'fast' else 2e-9
    rows = {str(g):integrate(inputs, g, tol) for g in (0,1,1000)}
    ref, phys, large = (rows[str(g)] for g in (0,1,1000))
    fine = integrate(inputs, 1, tol/4)
    paired = {key:dict(Yp=4*inputs[key]['Y'][END,5],
                       D_H=inputs[key]['Y'][END,2]/inputs[key]['Y'][END,1]) for key in ('linx','primat')}
    independent={k:replay(inputs,k) for k in ('linx','primat')}
    checks = {
        'paired_first_variation': all(abs(row[k]/phys[k]-1)<0.004 for row in independent.values() for k in row),
        'archived_abundances_recovered_on_window': all(abs(ref[k]/p[k]-1)<5e-4 for k in ('Yp','D_H') for p in paired.values()),
        'baryon_number': max(r['max_baryon_error'] for r in rows.values())<2e-9,
        'zero_coupling': ref['delta_t_fixed_a_s']==ref['delta_H_over_H']==0,
        'rest_mass_and_heat': 0<phys['dilution_integral_MeV']<phys['binding_gain_MeV_per_baryon'] and phys['photon_heat_fraction']>0,
        'slower_expansion': phys['delta_t_fixed_a_s']>0 and phys['delta_H_over_H']<0,
        'step_control': all(abs(phys[k]/fine[k]-1)<2e-5 for k in ('delta_t_fixed_a_s','delta_H_over_H')),
        'coupling_control': abs(large['delta_t_fixed_a_s']/(1000*phys['delta_t_fixed_a_s'])-1)<2e-4,
    }
    print(json.dumps(dict(assertions={k:bool(v) for k,v in checks.items()}, start_end_s=inputs['primat']['time_s'][[START,END]].tolist(),
                          results=rows, refined=fine, archived_window_end=paired, first_variation=independent,
                          dependencies={'numpy':np.__version__, 'scipy':scipy.__version__}), indent=2))
    return all(checks.values())


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile', choices=('fast','deep'), required=True)
    raise SystemExit(0 if main(p.parse_args().profile) else 1)
