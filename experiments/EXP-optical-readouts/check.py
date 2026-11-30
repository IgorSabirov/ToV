"""Null-dust plane wave, screen deformation, a two-interval clock and the CCC kinetic clock."""
import argparse
import json
import math


def simpson(fn, lo, hi, n):
    step = (hi-lo)/n
    return step/3*(fn(lo)+fn(hi)+sum((4 if i%2 else 2)*fn(lo+i*step) for i in range(1,n)))


def jacobi(k, u):
    if k == 0:
        return u, 1
    a = math.sqrt(abs(k))
    if k > 0:
        return math.sin(a*u)/a, math.cos(a*u)
    return math.sinh(a*u)/a, math.cosh(a*u)


def radius(kx, ky, u):
    x, vx = jacobi(kx, u)
    y, vy = jacobi(ky, u)
    rho = math.sqrt(x*y)
    return rho, rho*(vx/x+vy/y)/2, vx/x-vy/y


def crossing(kx, ky, target):
    lo, hi = 0., 1.5
    assert radius(kx,ky,hi)[0] > target and radius(kx,ky,hi)[1] > 0
    for _ in range(58):
        mid = (lo+hi)/2
        if radius(kx,ky,mid)[0] < target:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def bundle(kx, ky, steps):
    radii = (0.5, 0.85, 1.1)
    arrivals = [crossing(kx, ky, r) for r in radii]
    # Detector at u=v, normalized metric proper time. All returning rays have constant u.
    observed = [math.sqrt(2)*(b-a) for a,b in zip(arrivals,arrivals[1:])]
    predictions = []
    contrasts = []
    drops = []
    for i, (r0,r1) in enumerate(zip(radii,radii[1:])):
        start = arrivals[i]
        p0 = radius(kx,ky,start)[1]
        def inverse_data(r):
            u = crossing(kx,ky,r)
            _, p, zp = radius(kx,ky,u)
            return p, zp
        def integrands(r):
            p, zp = inverse_data(r)
            return r*(zp/p)**2/4, r*(kx+ky)/(2*p*p)
        # Accumulate Xi on the radius grid and integrate exp(Xi)/p0 by trapezoids.
        dr=(r1-r0)/steps
        shear, ricci, elapsed, vacuum_only = 0., 0., 0., 0.
        prev_sh, prev_ri=integrands(r0)
        for j in range(1, steps+1):
            sh, ri=integrands(r0+j*dr)
            ds=(prev_sh+sh)*dr/2
            dc=(prev_ri+ri)*dr/2
            elapsed+=dr*(math.exp(shear+ricci)+math.exp(shear+ricci+ds+dc))/(2*p0)
            vacuum_only+=dr*(math.exp(shear)+math.exp(shear+ds))/(2*p0)
            shear+=ds
            ricci+=dc
            prev_sh,prev_ri=sh,ri
        predictions.append(elapsed)
        contrasts.append(vacuum_only)
        drops.append(dict(shear=shear, Ricci=ricci, log_slope=math.log(p0/radius(kx,ky,arrivals[i+1])[1])))
    scale=observed[0]/predictions[0]
    return dict(Rkk=kx+ky, cuts_u=arrivals, Xi=drops, first_observed=observed[0], fitted_scale=scale,
                second_predicted=scale*predictions[1], second_observed=observed[1],
                second_error=abs(scale*predictions[1]-observed[1]),
                second_vacuum_formula=observed[0]/contrasts[0]*contrasts[1])


def kinetic(beta, n):
    out=[]
    for ae, ao in [(0.5,0.75),(0.75,1.)]:
        x0,x1=[(a*a-1)/2 for a in (ae,ao)]  # Hc*tau
        f0,f1=1+beta*x0,1+beta*x1
        t0,t1=[math.log1p(beta*x)/beta if beta else x for x in (x0,x1)]
        dtau=simpson(lambda t: math.exp(beta*t),t0,t1,n)
        du=simpson(lambda t: math.exp(-beta*t),t0,t1,n)
        out.append(dict(delta_t=t1-t0, metric=dtau, kinetic=du, metric_exact=x1-x0,
                        kinetic_exact=(x1-x0)/(f0*f1)))
    return out


def main(profile):
    n=512 if profile=='deep' else 128
    cases={name:bundle(kx,ky,n) for name,kx,ky in [('material',0.8,-0.3),
           ('isotropic',0.25,0.25),('vacuum',0.55,-0.55)]}
    drift=kinetic(-0.8,n)
    control=kinetic(0,n)
    m=cases['material']
    checks=dict(
        common_Ricci_distinct_shear=abs(m['Rkk']-cases['isotropic']['Rkk'])<1e-15 and
            all(x['shear']>0 for x in m['Xi']) and all(x['shear']==0 for x in cases['isotropic']['Xi']),
        vacuum_Weyl=all(x['Ricci']==0 and x['shear']>0 for x in cases['vacuum']['Xi']),
        optical_slope=max(abs(x['shear']+x['Ricci']-x['log_slope']) for c in cases.values() for x in c['Xi'])<2e-6,
        heldout_receiver=max(c['second_error'] for c in cases.values())<3e-6 and
                         abs(m['second_vacuum_formula']-m['second_observed'])>1e-3,
        kinetic_and_metric=all(abs(row[k]-row[k+'_exact'])<1e-10 for row in drift+control for k in ('kinetic','metric')),
        drift_switch=all(row['metric']>row['kinetic'] for row in drift) and
                     all(abs(row['kinetic']-row['metric'])<1e-14 for row in control))
    print(json.dumps(dict(assertions=checks, beams=cases, CCC_beta_minus_0p8=drift, CCC_zero=control),indent=2))
    return all(checks.values())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--profile', choices=('fast','deep'), required=True)
    raise SystemExit(0 if main(p.parse_args().profile) else 1)
