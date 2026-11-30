"""Four preparations, registered mass, detector flux and unconditional named outputs."""
import argparse
import json
import os
from pathlib import Path
import runpy

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.integrate import quad
from propagate import CHANNELS, LENGTH, MASS, Evolution, Line

previous = runpy.run_path(str(Path(__file__).resolve().parents[1]/"EXP-q02-seam-work/check.py"))
ring = previous["ring"]
LABELS = previous["LABELS"]
W = previous["W"]
P0 = previous["P0"]
MODES = ("held","coupled","no_local_contact")
GRIDS = {"fast":((12,64,96),(14,96,160)), "deep":((14,96,160),(16,160,320))}
FREE_REGIONS = np.array([.20463147,.06387028,.73149824])
FREE_ENERGY = (P0**2+4*np.pi**2/(7*W**2))/(2*MASS)


def preparation():
    records = ring.previous["load"]("closure/inputs/q02_paired_orientation.json")["realizations"]
    events = {e["case"]:e for e in records if e["frame"]=="original" and e["order"]=="MS"}
    rows,_,a = ring.initial(events["A"])
    _,end = ring.rewrite_rows(rows,a,"MS")
    _,swapped = ring.rewrite_rows(rows,a,"SM")
    assert all(r[:2]==s[:2] and np.allclose(r[2],s[2]) for r,s in zip(end,swapped))
    v = ring.embed(a,rows[2][2])
    old = ring.parts(rows)
    new = ring.parts(end,merged=True)
    h = sum(old.values())
    h1 = sum(new.values())
    h0 = h1-new["hopping"]+v @ old["hopping"] @ v.conj().T
    initial = [ring.initial(events[k])[1] for k in ("A","B")]
    for sign in (1,-1):
        pair = np.zeros(12,complex)
        pair[0] = 1/np.sqrt(2)
        pair[4:6] = sign*rows[2][2] @ pair[:2]
        initial.append(expm(1j*h) @ pair)
    states = v @ np.column_stack(initial)
    local = np.diag([0.]*4+[ring.G]*2+[-ring.G]*2+[0.]*8)
    return h0,h1,local,states


def negative_momentum():
    # Fourier transform of the three cosine harmonics of the compact envelope.
    def sinc(k):
        return 2*W*np.sinc(k*W/np.pi)
    def probability(k):
        a = np.pi/(2*W)
        f = (3*sinc(k)/8+(sinc(k-2*a)+sinc(k+2*a))/4+(sinc(k-4*a)+sinc(k+4*a))/16)
        return 64/(35*W*2*np.pi)*f*f
    val,_ = quad(probability,-1600,-P0,limit=300,epsabs=1e-12,epsrel=1e-10)
    return val


def grid_run(grid, setup):
    radius,cells,steps = grid
    line = Line(radius,cells,steps)
    h0,h1,local,states = setup
    zero = np.zeros_like(local)
    support = abs(line.q+1)<W
    packet = np.zeros(len(line.q),complex)
    packet[support] = (np.sqrt(line.dx)*previous["wave_envelope"](line.q[support]+1)
                       * np.exp(1j*P0*line.q[support]))
    ref_midpoints = []
    ref_left = {}
    output = {}
    errors = dict(norm=0.,balance=0.,continuity=0.,continuum_balance=0.,wall=0.)
    cut = line.detector
    near = slice(cut-2,cut+2)
    for mode in MODES:
        right = h0 if mode=="held" else h1
        contact = local if mode=="coupled" else zero
        solver = Evolution(line,[h0,right,right],[zero,contact,zero])
        z = solver.start(packet,states)
        initial = solver.measure(solver.physical(z))
        initial_left = np.sum(abs(z.reshape(-1,CHANNELS,4)[:cut])**2,axis=(0,1))
        net = np.zeros(4)
        scattered = np.zeros(4)
        trials = {label:[] for label in LABELS}
        def observe(t):
            psi = solver.physical(z)
            meas = solver.measure(psi)
            left_wave = psi[:cut]
            if mode=="held":
                ref_left[t] = left_wave.copy()
            scattered_wave = left_wave-ref_left[t]
            left = np.sum(abs(left_wave)**2,axis=(0,1))
            left_ref = np.sum(abs(ref_left[t])**2,axis=(0,1))
            left_scat = np.sum(abs(scattered_wave)**2,axis=(0,1))
            cross = 2*np.sum((ref_left[t].conj()*scattered_wave).real,axis=(0,1))
            continuity = max(np.max(abs(initial_left-left-net)), np.max(abs(scattered+left_scat)),
                             np.max(abs(left-left_ref-left_scat-cross)))
            for key,value in (("continuity",continuity),("norm",abs(meas["regions"].sum(axis=1)-1)),
                              ("balance",abs(meas["total"]-initial["total"])),("wall",meas["outer_unit"]),
                              ("continuum_balance",abs(meas["continuum_kinetic"]-initial["continuum_kinetic"]
                                  +meas["ring"]-initial["ring"]+meas["contact"]-initial["contact"]))):
                errors[key] = max(errors[key],float(np.max(value)))
            meas.update(net_right_flux=net,scattered_out_flux=-scattered,left_probability=left,
                        interference_left=cross,kinetic_gain=meas["kinetic"]-initial["kinetic"])
            for i,label in enumerate(LABELS):
                trials[label].append({key:np.asarray(val[i]).tolist() for key,val in meas.items()})
        observe(0)
        for step in range(1,4*steps+1):
            new_z = solver.advance(z)
            mid = .5*(z.reshape(-1,CHANNELS,4)[near]+new_z.reshape(-1,CHANNELS,4)[near])
            # All detector nodes use the same old-region eigenbasis, also in held.
            if mode=="held":
                ref_midpoints.append(mid.copy())
            net += line.dt*line.flux(mid)
            scattered += line.dt*line.flux(mid-ref_midpoints[step-1])
            z = new_z
            if step in (steps,2*steps,4*steps):
                observe(step//steps)
        output[mode] = trials
    return output,errors


def result_at_two(log):
    return dict(work={key:rows[2]["kinetic_gain"] for key,rows in log.items()},
                contrast=(np.array(log["B"][2]["ports"])-log["A"][2]["ports"]).tolist(),
                passed_contrast=(np.array(log["B"][2]["passed_ports"])-log["A"][2]["passed_ports"]).tolist(),
                regions={key:rows[2]["regions"] for key,rows in log.items()},
                return_at_2={key:rows[2]["scattered_out_flux"] for key,rows in log.items()},
                return_at_4={key:rows[3]["scattered_out_flux"] for key,rows in log.items()})


def resolved(x,y,sign):
    return x*sign>0 and y*sign>2*abs(y-x)


def run(profile):
    setup = preparation()
    grids = GRIDS[profile]
    coarse,err0 = grid_run(grids[0],setup)
    fine,err1 = grid_run(grids[1],setup)
    lo,hi = [{k:result_at_two(x[k]) for k in MODES} for x in (coarse,fine)]
    a,b = lo["coupled"],hi["coupled"]
    free_error = float(np.max(abs(np.array(hi["held"]["regions"]["A"])-FREE_REGIONS)))
    initial_error = abs(fine["held"]["A"][0]["continuum_kinetic"]-FREE_ENERGY)
    neg = negative_momentum()
    checks = dict(conservation=max(err0["balance"],err1["balance"])<1e-8,
                  continuity=max(err0["continuity"],err1["continuity"])<1e-8,
                  normalized=max(err0["norm"],err1["norm"])<1e-8,
                  free_packet=(free_error<.015 and initial_error<.001 and abs(neg-.04633597)<1e-6))
    tests = dict(balance=checks["conservation"],
                 phase_exchange=all(resolved(a["work"][k],b["work"][k],s) for k,s in (("plus",-1),("minus",1))),
                 named_signs=all(resolved(p,q,s) for p,q,s in zip(a["contrast"],b["contrast"],(1,1,-1))))
    data = dict(producer="Q-02",recipient="Q10",interface="IF-Q02-Q10-TRANSPORT",mass=MASS,lower_bounded_register=True,
                coordinates="q<0, 0<q<1/4, q>1/4",port_order=["left","right","merged:old1","merged:old2"],
                port_rule="Expectation of ep * 1(q>0) * P_i on whole initial norm",time=2,detector=-.5,
                results=hi,coarser_coupled=a,criteria=tests,joint_pass=all(tests.values()),
                physical_clock=None,scope="One prescribed named F with a dispersive massive register; finite-time left scattered-wave current.")
    return dict(assertions=checks,dependencies=dict(numpy=np.__version__,scipy=scipy.__version__),grids=grids,
                errors=[err0,err1],free_region_error=free_error,initial_negative_momentum=neg,
                analytic_initial_energy=FREE_ENERGY,times=[0,1,2,4],raw=fine,
                outputs={"q02_bounded_seam":data} if all(checks.values()) else {})


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile",choices=tuple(GRIDS),required=True)
    report = run(parser.parse_args().profile)
    print(json.dumps(report,ensure_ascii=False,allow_nan=False))
    raise SystemExit(0 if all(report["assertions"].values()) else 1)
