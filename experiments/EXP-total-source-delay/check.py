"""Held-out delay of a separate null pencil sourced by the two archived 55 snapshots."""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import runpy

import scipy

ROOT = Path(__file__).resolve().parents[2]
SHELL_RUN = ROOT/'results/RUN-20261130-ebfd50fe25a2/stdout.txt'
OPTICS_RUN = ROOT/'results/RUN-20261130-a6d5fb6499d8/stdout.txt'
CONTROL = runpy.run_path(str(ROOT/'experiments/EXP-port-null-projection/controls.py'))
DENSITY = Fraction(1, 16)
CHI = 1/8
RECOIL = math.sqrt(1+2*CHI)


def source(snapshot):
    word = snapshot['word']
    right = sum(bool(s & 4) for s in word)
    left = sum(bool(s & 8) for s in word)
    carriers = snapshot['carriers']
    if (snapshot['masks'], snapshot['initial_j'], snapshot['directions']) != ([5,5],[0,0],[right,left]):
        raise ValueError('Expected the archived at-rest 55 preparation')
    if sum(bool(s & 2) for s in word) != len(carriers):
        raise ValueError('Missing b1 carrier')
    if any(e<=abs(j) for e,j in carriers):
        raise ValueError('Expected massive carriers')
    energy = right+left+sum(e for e,j in carriers)
    momentum = right-left+sum(j for e,j in carriers)
    if [energy,momentum] != snapshot['totals']:
        raise ValueError('Port and carrier sum disagrees with the archived total')
    stress = right+left+sum(Fraction(j*j,e) for e,j in carriers)
    ports = DENSITY*4*left
    bodies = DENSITY*sum(Fraction((e-j)**2,e) for e,j in carriers)
    return dict(T00=DENSITY*energy,T0x=DENSITY*momentum,Txx=DENSITY*stress,
                ports_kk=ports,bodies_kk=bodies,Tkk=ports+bodies,
                source_proper_rates=[math.sqrt(e*e-j*j)/e for e,j in carriers])


def arrival(radius, ricci):
    # Outward branch for rho(0)=0, rho'(0)=1 and zero shear.
    if ricci==0:
        return radius
    frequency = math.sqrt(ricci/2)
    if frequency*radius >= 1:
        raise ValueError('Cut outside the strictly expanding branch')
    return math.asin(frequency*radius)/frequency


def read_detector(arrivals, radii, chi):
    times = [arrivals[r] for r in radii]
    delays, mass_ratio = CONTROL['receive'](times,mass=1.,rapidity=0.,energy_ratio=chi)
    du1,du2 = times[1]-times[0], times[2]-times[1]
    corrected = delays[1]/math.sqrt(1+2*chi)
    return dict(du1=du1,du2=du2,tau1=delays[0],tau2=delays[1],corrected_second=corrected,
                J=corrected/delays[0],affine_ratio=du2/du1,receiver_mass_ratio=mass_ratio)


def propagate(tensor, coupling, windows, all_radii):
    ricci = float(coupling*tensor['Tkk'])
    numeric = CONTROL['crossed_cuts']([(r,ricci) for r in all_radii],weyl=0.)
    times = {r:row['u'] for r,row in zip(all_radii,numeric,strict=True)}
    predicted = {r:arrival(r,ricci) for r in all_radii}
    discrepancy = max(abs(times[r]-predicted[r]) for r in all_radii)
    windows_out = {}
    for label,radii in windows.items():
        obs = read_detector(times,radii,CHI)
        free = read_detector(times,radii,0.)
        obs['free_second'] = free['tau2']
        obs['analytic_J'] = ((predicted[radii[2]]-predicted[radii[1]])/
                             (predicted[radii[1]]-predicted[radii[0]]))
        windows_out[label] = obs
    return dict(Rkk=ricci,cut_times=times,max_crossing_error=discrepancy,
                min_cut_slope=min(row['p'] for row in numeric),windows=windows_out)


def main():
    saved = json.loads(SHELL_RUN.read_text())['full_steps']
    archive = json.loads(OPTICS_RUN.read_text())
    tensors = {key:source(saved[key]['55']) for key in ('old','absorption')}
    port_grid = [row['rho'] for row in archive['cut_histories']['W0']]
    # The first three archived ADD cuts define the primary held-out interval.
    # The legacy receiver triplet reads the same solution, without changing the pencil.
    windows = {'ADD':port_grid[:3], 'receiver':[0.5,0.85,1.1]}
    radii = sorted(set(port_grid+windows['receiver']))
    gravity = {key:propagate(src,1,windows,radii) for key,src in tensors.items()}
    flat = {key:propagate(src,0,windows,radii) for key,src in tensors.items()}
    old, absorption = tensors.values()
    initial = gravity['old']['windows']['ADD']
    scale = initial['tau1']/initial['du1']  # Fitted once; no second-interval data in calibration.
    contrasts = {}
    for label in windows:
        a,b = (gravity[key]['windows'][label] for key in ('old','absorption'))
        contrasts[label] = dict(second_difference=a['corrected_second']-b['corrected_second'],
            second_relative=a['corrected_second']/b['corrected_second']-1,
            J_difference=a['J']-b['J'],J_relative=a['J']/b['J']-1,
            flat_J_difference=flat['old']['windows'][label]['J']-flat['absorption']['windows'][label]['J'],
            flat_second_difference=(flat['old']['windows'][label]['corrected_second']
                                    -flat['absorption']['windows'][label]['corrected_second']))
    primary = contrasts['ADD']
    all_paths = list(gravity.values())+list(flat.values())
    readings = [r for path in all_paths for r in path['windows'].values()]
    checks = dict(
        same_energy_and_momentum=old['T00']==absorption['T00']==Fraction(5,8)
                                 and old['T0x']==absorption['T0x']==Fraction(1,4),
        kinetic_stress=[old['Txx'],absorption['Txx']]==[Fraction(13,32),Fraction(5,32)],
        both_sectors=[old['ports_kk'],old['bodies_kk'],absorption['ports_kk'],absorption['bodies_kk']]
                     ==[Fraction(1,2),Fraction(1,32),0,Fraction(9,32)],
        independent_contraction=all(t['Tkk']==t['T00']-2*t['T0x']+t['Txx'] for t in tensors.values())
                                and old['Tkk']-absorption['Tkk']==Fraction(1,4),
        fixed_preparation=port_grid==[0.2,0.45,0.75,1.10]
                          and CHI in [r['E_over_M'] for r in archive['absorbing_receiver']['at_rest']],
        analytic_and_ODE=max(path['max_crossing_error'] for path in all_paths)<1e-10
                         and min(path['min_cut_slope'] for path in all_paths)>0
                         and max(abs(r['analytic_J']-r['J']) for r in readings)<1e-10,
        common_clock_scale=abs(scale-math.sqrt(2))<1e-12
                           and all(abs(r['tau2']-scale*r['du2']*RECOIL)<1e-12 for r in readings),
        recoil_removed=all(abs(r['receiver_mass_ratio']-RECOIL)<1e-12
                           and abs(r['corrected_second']-r['free_second'])<1e-12
                           and abs(r['J']-r['affine_ratio'])<1e-12 for r in readings),
        gravity_off=all(c['flat_J_difference']==c['flat_second_difference']==0 for c in contrasts.values())
                    and all(abs(flat['old']['windows'][k]['J']-(r[2]-r[1])/(r[1]-r[0]))<1e-12
                            for k,r in windows.items()),
        heldout_delay=primary['second_difference']>0 and primary['J_difference']>0
                      and all(c['J_relative']>0 for c in contrasts.values()))
    print(json.dumps(dict(assertions={k:bool(v) for k,v in checks.items()},h_over_V=str(DENSITY),
                          k=[1,1,0,0],W=0,J_radii=windows,chi=CHI,recoil_factor=RECOIL,common_scale=scale,
                          sources=tensors,coupled=gravity,gravity_off=flat,old_minus_absorption=contrasts,
                          dependencies={'scipy':scipy.__version__}),default=str,indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    parser.parse_args()
    raise SystemExit(0 if main() else 1)
