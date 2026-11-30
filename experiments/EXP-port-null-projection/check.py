"""Conditional two-stream projection, screen ambiguity and calibration controls."""
import argparse
import json
import math
from pathlib import Path
import runpy

EXP = Path(__file__).resolve().parents[1]
add = runpy.run_path(str(EXP/'EXP-add-contact-law'/'check.py'))
optics = runpy.run_path(str(EXP/'EXP-optical-readouts'/'check.py'))
R = add['R']
INPUT = (1,1,13,2,13,2)  # radiation masks (3,3) on the two contacts of 111212
PER_QUANTUM = 1/16        # externally chosen h/V, in units with c=8*pi*G=1


def source(x, per_quantum=PER_QUANTUM):
    word = R['word'](x)
    a = sum(bool(s&4) for s in word)
    b = sum(bool(s&8) for s in word)
    right, left = a*per_quantum, b*per_quantum
    return dict(word=word, counts=(a,b), HX_over_h=add['energy'](word),
                T00=right+left,T0x=right-left,Txx=right+left,
                Tkk_plus=4*left,Tkk_minus=4*right,
                rest_density=2*math.sqrt(right*left) if a*b else None,
                rest_frame="timelike" if a*b else ("pure_null" if a+b else "vacuum"),
                rapidity=0.25*math.log(right/left) if a*b else None)


def forward(x, policy):
    return R['transport'](add['contact'](x,policy),2)


def advance(position,velocity,k,t):
    s,c = optics['jacobi'](k,t)
    return c*position+s*velocity, -k*s*position+c*velocity


def history(x, policy, weyl, per_quantum=PER_QUANTUM):
    # Cut areas and matching of the central pencil are supplied externally before the evolution.
    state=(0.,1.,0.,1.)
    u=0.
    records=[]
    for radius in (0.20,0.45,0.75,1.10):
        x=forward(x,policy)
        ricci=source(x,per_quantum)['Tkk_minus']
        def propagate(t):
            return (*advance(*state[:2],ricci/2+weyl,t),*advance(*state[2:],ricci/2-weyl,t))
        def radius_at(t):
            a,da,b,db=propagate(t)
            return math.sqrt(a*b)
        lo,hi=0.,0.6
        assert radius_at(hi)>radius
        for _ in range(56):
            mid=(lo+hi)/2
            if radius_at(mid)<radius:
                lo=mid
            else:
                hi=mid
        du=(lo+hi)/2
        state=propagate(du)
        a,da,b,db=state
        p=(da*b+a*db)/(2*radius)
        assert min(a,b,p)>0
        u+=du
        records.append(dict(rho=radius,delta_u=du,u=u,Rkk=ricci,p=p,
                            qbar_xx=a/b,qbar_yy=b/a))
    return records


def receiver(n):
    beams={name:optics['bundle'](*k,n) for name,k in
           [('material',(0.8,-0.3)),('round',(0.25,0.25)),('vacuum',(0.55,-0.55))]}
    m,r=beams['material'],beams['round']
    u0,u1,u2=m['cuts_u']
    def moving_rate(u):
        return math.sqrt(2)*(1+0.3*(max(0,u-u1)/(u2-u1))**2)
    initial=optics['simpson'](moving_rate,u0,u1,32)
    second=optics['simpson'](moving_rate,u1,u2,32)
    return dict(scale_error=max(abs(b['fitted_scale']-math.sqrt(2)) for b in beams.values()),
                first_static=m['first_observed'],first_moving=initial,second_static=m['second_observed'],
                second_moving=second,wrong_vacuum_relative=m['second_vacuum_formula']/m['second_observed']-1,
                round_second=r['second_observed'], round_after_matching_first=
                m['first_observed']*r['second_observed']/r['first_observed'],
                maximum_log_slope_error=max(abs(z['shear']+z['Ricci']-z['log_slope'])
                                           for b in beams.values() for z in b['Xi']))


def main(profile):
    x=R['named'](INPUT)
    before=source(x)
    policies={p:source(forward(x,p)) for p in ('first','middle','last')}
    isotropic=history(x,'middle',0.)
    tidal=history(x,'middle',0.55)
    renamed=tuple((('atom',177-3*name[1]),s) for name,s in x)
    rotated=renamed[2:]+renamed[:2]
    different_scale=history(x,'middle',0.,2*PER_QUANTUM)
    heldout_ratio=tidal[2]['delta_u']/tidal[1]['delta_u']
    other_ratio=isotropic[2]['delta_u']/isotropic[1]['delta_u']
    controls_lib = runpy.run_path(str(EXP/'EXP-port-null-projection'/'controls.py'))
    screen, screen_checks = controls_lib['screen_test'](history, x)
    arrivals = [optics['crossing'](0.8,-0.3,r) for r in (0.5,0.85,1.10)]
    recoil, recoil_checks = controls_lib['recoil_test'](arrivals)
    det=receiver(512 if profile=='deep' else 128)
    # Equal energy changes (including emitted/absorbed graph energy) do not fix radiation momentum.
    controls = ((a,b,c,d) for a in range(5) for b in range(5)
                for c in range(5) for d in range(5))
    odd = [(a,b,c,d) for a,b,c,d in controls if (c+d-a-b)%2]
    checks=dict(odd_exchange_requires_recoil=all((c-d)!=(a-b) for a,b,c,d in odd),
        same_energy=all(s['HX_over_h']==before['HX_over_h'] for s in policies.values()),
        radiation_momentum=[s['T0x'] for s in policies.values()]==[0,0.125,0] and before['T0x']==0,
        forward_null_projection=[s['Tkk_plus'] for s in policies.values()]==[0.25,0,0.25],
        landau_frame=policies['middle']['rapidity'] is None and policies['first']['rapidity']==0,
        relabel_and_cut=tidal==history(rotated,'middle',0.55) and
            all(abs(c['qbar_xx']*c['qbar_yy']-1)<1e-12 for c in tidal),
        same_trace_screen_response=all(a['Rkk']==b['Rkk'] and a['rho']==b['rho'] for a,b in zip(tidal,isotropic))
            and abs(heldout_ratio/other_ratio-1)>0.001 and tidal[-1]['qbar_xx']!=1,
        scale_ambiguity=different_scale[0]['Rkk']==2*isotropic[0]['Rkk'] and
            abs(different_scale[-1]['u']-isotropic[-1]['u'])>0.01,
        calibration_control=det['scale_error']<3e-6 and abs(det['first_static']-det['first_moving'])<1e-12 and
            abs(det['second_moving']/det['second_static']-1.1)<1e-12 and -0.009<det['wrong_vacuum_relative']<-0.008)
    checks.update(screen_checks, **recoil_checks)
    checks['local_port_difference'] = R['cyclic'](policies['first']['word']) != R['cyclic'](policies['last']['word'])
    print(json.dumps(dict(assertions={k:bool(v) for k,v in checks.items()},screen_scan=screen,absorbing_receiver=recoil,before=before,after=policies,cut_histories={'W0':isotropic,'W055':tidal},
                          heldout_ratio={'W0':other_ratio,'W055':heldout_ratio},
                          changed_density_last_cut=different_scale[-1],receiver=det,
                          dependencies={'numpy':add['np'].__version__, 'scipy':add['scipy'].__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile',choices=('fast','deep'),required=True)
    raise SystemExit(0 if main(p.parse_args().profile) else 1)
