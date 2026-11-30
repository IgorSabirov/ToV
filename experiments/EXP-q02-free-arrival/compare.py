"""One-way free arrival schedules vs a fully coherent massive seam."""
import argparse
import json
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import scipy
from scipy.fft import fft, ifft, fftfreq
from scipy.linalg import expm
from scipy.optimize import brentq
from schedule import gates, Hamiltonians, Schedule, direct_replay

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(HERE.parent/"EXP-q02-bounded-seam"))
from check import preparation, previous, P0, W, MASS, LENGTH

GRIDS = {"fast":((12,96,512,48),(16,128,1024,80)),
         "deep":((16,128,1024,80),(24,192,2048,144))}
PACKET = (W,P0,MASS,LENGTH,previous["wave_envelope"])


def load(path):
    return json.loads((ROOT/path).read_text())


def reading(total,passed):
    return dict(A=total[:,0].tolist(),B=total[:,1].tolist(),
                contrast=(total[:,1]-total[:,0]).tolist(),passed_contrast=(passed[:,1]-passed[:,0]).tolist())


def refine_bracket(a,b,va,vb,evaluate):
    # Record actual opposite-sign readings at both ends, in addition to a root estimate.
    while b-a>1e-6:
        mid = (a+b)/2
        v = evaluate(mid)
        if (v>0)==(va>0):
            a,va = mid,v
        else:
            b,vb = mid,v
    return dict(bracket=[a,b],values=[va,vb])


def crossings(times,values,evaluate=None):
    hits=[]
    for a,b,v,w in zip(times,times[1:],values,values[1:]):
        if (v>0 and w<=0) or (v<0 and w>=0):
            t = brentq(evaluate,a,b,xtol=1e-10) if evaluate else a-v*(b-a)/(w-v)
            hit=dict(time=t,bracket=[a,b],values=[v,w],direction="down" if v>0 else "up")
            if evaluate:
                hit["refined"]=refine_bracket(a,b,v,w,evaluate)
            hits.append(hit)
    return hits


def schedule_run(grid,system,rigid_ref):
    times,tails,rigid,norm_error = gates(grid,PACKET)
    control = Schedule(times,tails,system,grid[-1])
    calibration = Schedule(times,rigid,system,grid[-1])
    fixed = np.array([.0012345,.03127,.15037,.38187,.69087,.77567,.91567])
    exact = control.states(fixed,2.)
    marched = direct_replay(control,fixed,2.)
    rigid_result = reading(*calibration.read(2.))
    checks = dict(norm=norm_error,
                  endpoint_regions=max(abs(control.at(2.)-[1-.2046314744253,.7314982448512])),
                  rigid_ports=max(abs(np.array(rigid_result["contrast"])-rigid_ref)),
                  fixed_rank_states=float(np.max(abs(exact-marched))),
                  occupancies=max(0.,float(tails.max()-1),float(-tails.min()),float((tails[:,1]-tails[:,0]).max())))
    def contrast(t):
        total,_ = control.read(t)
        return total[1,1]-total[1,0]
    scan = np.linspace(1,2,97)
    values = [contrast(t) for t in scan]
    hits = crossings(scan,values,contrast)
    result = dict(grid=grid,snapshots=[reading(*control.read(t)) for t in (1.,2.)],crossings=hits,
                  occupied_tails=[control.at(t).tolist() for t in (1.,2.)],
                  reverse_rank_weight=sum(b-a for a,b in control.reversed_intervals),
                  rigid_reference_reading=rigid_result, right_trace=values)
    return result,checks


def coupled_run(fine,setup):
    # Reuse the split-step convention of #88. At each measurement the final
    # half-step is applied to the requested sector before the propagation resumes.
    radius,cells,steps = (16,128,1024) if fine else (12,96,512)
    h0,h1,contact,states = setup
    n = 2*radius*cells
    q = (np.arange(n)+.5)/cells-radius
    k = 2*np.pi*fftfreq(n,1/cells)
    phase = np.exp(-.5j*k**2/(MASS*steps))
    phi = np.zeros(n,complex)
    inside = abs(q+1)<W
    phi[inside] = previous["wave_envelope"](q[inside]+1)*np.exp(1j*P0*q[inside])/np.sqrt(cells)
    psi = states[:,:2,None]*phi
    edges = [0,np.searchsorted(q,0),np.searchsorted(q,LENGTH),n]
    matrices = [h0,h1+contact,h1]
    full = [expm(-1j*h/steps) for h in matrices]
    half = [expm(-.5j*h/steps) for h in matrices]

    def apply(ops):
        for op,i,j in zip(ops,edges,edges[1:]):
            slab = psi[:,:,i:j]
            psi[:,:,i:j] = (op @ slab.reshape(16,-1)).reshape(slab.shape)

    def port_slice(region,rows):
        i,j = edges[region:region+2]
        amps = (half[region][rows] @ psi[:,:,i:j].reshape(16,-1)).reshape(-1,2,j-i)
        return .5*np.sum(abs(amps.reshape(-1,2,2,j-i))**2,axis=(1,3))

    def fractional_reading(previous_time,prior,target):
        dt = target-previous_time
        half_step = [expm(-.5j*dt*h) for h in matrices]
        phi = np.empty_like(prior)
        for op,i,j in zip(half_step,edges,edges[1:]):
            phi[:,:,i:j] = (op @ prior[:,:,i:j].reshape(16,-1)).reshape(16,2,j-i)
        phi = ifft(np.exp(-.5j*dt*k**2/MASS)*fft(phi,axis=-1),axis=-1)
        energies = np.zeros(2)
        for op,i,j in zip(half_step[1:],edges[1:3],edges[2:4]):
            part = (op[10:12] @ phi[:,:,i:j].reshape(16,-1)).reshape(2,2,j-i)
            energies += .5*(abs(part)**2).sum(axis=(0,2))
        return energies[1]-energies[0]

    times=[]
    refined_hits=[]
    values=[]
    snapshots=[]
    apply(half)
    for s in range(1,2*steps+1):
        psi = ifft(phase*fft(psi,axis=-1),axis=-1)
        if s>=steps:
            total = port_slice(1,slice(10,12))+port_slice(2,slice(10,12))
            values.append(total[0,1]-total[0,0])
            times.append(s/steps)
            if len(values)>1 and values[-2]*values[-1]<0:
                # Reverse just this kinetic and initial half step to the preceding
                # Schrödinger state, then solve fractional steps from that state.
                prior = ifft(phase.conj()*fft(psi,axis=-1),axis=-1)
                for op,i,j in zip(half,edges,edges[1:]):
                    prior[:,:,i:j] = (op.conj().T @ prior[:,:,i:j].reshape(16,-1)).reshape(16,2,j-i)
                previous_time = times[-2]
                def local(target):
                    return fractional_reading(previous_time,prior,target)
                ref=refine_bracket(previous_time,times[-1],values[-2],values[-1],local)
                ref["endpoint_check"]=max(abs(local(times[-2])-values[-2]),abs(local(times[-1])-values[-1]))
                refined_hits.append(ref)
        if s in (steps,2*steps):
            tail = port_slice(2,slice(8,None))
            snapshots.append(reading(tail+port_slice(1,slice(8,None)),tail))
        if s<2*steps:
            apply(full)
    hits=crossings(times,values)
    for hit,ref in zip(hits,refined_hits,strict=True):
        hit["linear_time"]=hit["time"]
        hit["refined"]=ref
        a,b=ref["bracket"]
        u,v=ref["values"]
        hit["time"]=a-u*(b-a)/(v-u)
    return dict(grid=[radius,cells,steps],snapshots=snapshots,crossings=hits,
                right_trace=values[::steps//32])


def run(profile):
    setup = preparation()
    h0,h1,contact,states = setup
    system = Hamiltonians([h0,h1+contact,h1],states[:,:2])
    synthetic = Schedule(np.linspace(0,1,5),np.array([[0,0],[.8,.5],[.2,.1],[.85,.6],[.9,.7]]),system,48)
    ranks = np.array([.317,.413,.607,.891])
    reverse_err=float(np.max(abs(synthetic.states(ranks,1.)-direct_replay(synthetic,ranks,1.))))
    archived = load("closure/inputs/q02_seam_work.json")["outcomes"]["coupled"]["contrasts_B_minus_A"][-1]
    old_fourier = load("experiments/EXP-q02-bounded-seam/fourier_result.json")["runs"]
    controls=[]
    errors=[]
    for grid in GRIDS[profile]:
        result,err = schedule_run(grid,system,archived)
        controls.append(result)
        errors.append(err)
    full = coupled_run(profile=="deep",setup)
    old_error = float(np.max(abs(np.array(full["snapshots"][-1]["contrast"])-old_fourier[1 if profile=="deep" else 0]["contrasts"])))
    low,high = controls
    def late(control):
        return control["snapshots"][-1]["contrast"][1]
    x,y = late(low),late(high)
    margin=2*abs(y-x)+1e-6
    sign="negative" if x<0 and y< -margin else "positive" if x>0 and y>margin else "unresolved"
    passed = (high["snapshots"][0]["contrast"][1]>margin and sign=="negative" and
              any(z["direction"]=="down" for z in high["crossings"]))
    def first_down(res):
        return next((z["time"] for z in res["crossings"] if z["direction"]=="down"),None)
    t_ctrl,t_full=first_down(high),first_down(full)
    checks=dict(free=all(e["norm"]<1e-9 and e["occupancies"]<1e-9 and e["endpoint_regions"]<2e-6 for e in errors),
                rigid=all(e["rigid_ports"]<1e-5 for e in errors),replay=all(e["fixed_rank_states"]<1e-9 for e in errors),
                recrossing=reverse_err<1e-10,full_reference=old_error<1e-10,
                root_endpoints=all(hit["refined"]["endpoint_check"]<1e-10 for hit in full["crossings"]))
    record=dict(producer="Q-02",recipient="Q10",interface="IF-Q02-Q10-TRANSPORT",times=[1,2],
                port_order=["left","right","merged:old1","merged:old2"],readings_control=high["snapshots"],
                readings_full=full["snapshots"],control_crossings=high["crossings"],full_crossings=full["crossings"],
                control_minus_full_right=y-full["snapshots"][-1]["contrast"][1],
                control_minus_full_crossing=(t_ctrl-t_full if t_ctrl is not None and t_full is not None else None),
                control_sign_at_two=sign,reproduces_sign_change=passed,free_reverse_rank_weight=high["reverse_rank_weight"],
                scope="Free massive packet; common conserved rank for A/B, one-way drive, unconditional port readings.")
    return dict(assertions=checks,dependencies=dict(numpy=np.__version__,scipy=scipy.__version__),
                errors=errors,reverse_test_error=reverse_err,archived_full_endpoint_error=old_error,
                rank_controls=controls,full_reference=full,outputs={"q02_free_arrival":record} if all(checks.values()) else {})


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=tuple(GRIDS),required=True)
    r=run(p.parse_args().profile)
    print(json.dumps(r,ensure_ascii=False,allow_nan=False))
    raise SystemExit(0 if all(r["assertions"].values()) else 1)
