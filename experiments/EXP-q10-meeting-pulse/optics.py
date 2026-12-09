"""A proposed local kinetic coupling, plus an independent optical solver."""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from native import body
from axis import K, RETURN, W, boost, dot

R_BG = 3/8
Q_UNIT = math.asin(math.sqrt(R_BG/2)*0.5)/math.sqrt(R_BG/2)
RADII = (0.20,0.45,0.75,1.10,1.60)
CHI = 1/8


def segments(rows, iq, coupling):
    start = 0.
    for row in rows:
        # State on I lasts until the next Q, and vice versa.
        dt = Q_UNIT*(1 if row['phase']=='I' else iq)
        r = R_BG + (coupling*float(body(*row['source']['carrier'])) if row['common'] else 0.)
        yield row['h'], start, start+dt, r
        start += dt


def analytic(r, pos, slope, dt):
    f = math.sqrt(r/2)
    co, si = math.cos(f*dt), math.sin(f*dt)
    return (pos*co+slope*si/f, slope*co-f*pos*si)


def crossings(rows, event, iq, coupling, numeric):
    state = (0.,1.)
    cuts, sample = {}, {}
    for h, start, finish, r in segments(rows,iq,coupling):
        rho,p = state
        if h in (event['hit'],event['end']):
            sample['on' if h==event['hit'] else 'off'] = dict(u=start,area=rho**2,slope=p)
        if numeric:
            sol = solve_ivp(lambda t,z:(z[1],-0.5*r*z[0]),(0,finish-start),state,
                            method='DOP853',dense_output=True,atol=1e-14,rtol=2e-13)
            if not sol.success:
                raise RuntimeError(sol.message)
            evaluate = sol.sol
        else:
            evaluate = lambda t: analytic(r,rho,p,t)
        interval = finish-start
        state = evaluate(interval)
        turning = state[1]<=0
        if turning:
            interval = brentq(lambda t:evaluate(t)[1],0,interval)
        end_rho = evaluate(interval)[0]
        for radius in RADII:
            if radius not in cuts and rho <= radius <= end_rho:
                root = brentq(lambda t:evaluate(t)[0]-radius,0,interval,xtol=1e-15)
                cuts[radius] = float(start+root)
        if (len(cuts)==len(RADII) and len(sample)==2) or turning:
            break
    return cuts,sample


def reception(times,b):
    # All four receptions relative to the same prepared clock origin.
    B = boost(b)
    k,back,w = (B@v for v in (K,RETURN,W))
    p = w.copy()
    photon = back*(CHI/-dot(w,back))
    x = np.zeros(2)
    tau = 0.
    receipts = []
    for i,u in enumerate(times):
        v = p/math.sqrt(-dot(p,p))
        light_step,proper_step = np.linalg.solve(np.column_stack((back,-v)),x-u*k)
        assert light_step>0 and proper_step>0
        x += proper_step*v
        tau += proper_step
        receipts.append(float(tau))
        if i==1:
            p += photon
    return receipts


def run(rows, event, iq, coupling):
    cuts,sample = crossings(rows,event,iq,coupling,False)
    ode,measure = crossings(rows,event,iq,coupling,True)
    assert set(cuts)==set(ode) and set(sample)==set(measure)=={'on','off'}
    residual = max([abs(cuts[k]-ode[k]) for k in cuts] +
                   [abs(sample[k][sub]-measure[k][sub]) for k in sample for sub in sample[k]])
    receptions = {}
    for last in (1.10,1.60):
        chosen = (*RADII[:3],last)
        if any(k not in cuts for k in chosen):
            receptions[str(last)] = None
            continue
        times = [cuts[k] for k in chosen]
        numerical = [ode[k] for k in chosen]
        stamps = reception(times,0)
        C,M,D = np.diff(stamps)
        analytic_gaps = np.diff(times)*math.sqrt(2)*np.array([1,math.sqrt(1+2*CHI),math.sqrt(1+2*CHI)])
        for b in (-0.5,0.,0.5):
            obs = reception(numerical,b)
            residual=max(residual,max(abs(x-y) for x,y in zip(stamps,obs,strict=True)),
                         float(max(abs(np.diff(obs)-analytic_gaps))))
        receptions[str(last)] = dict(radii=chosen,cut_u=times,proper_stamps=stamps,
                                      D_over_C=float(D/C),D_over_M=float(D/M))
    assert residual<1e-9
    return dict(i_over_q=iq,coupling=coupling,readout_origin='conditional_model',
                first_pulse=sample,receiver=receptions,max_two_solver_difference=float(residual))
