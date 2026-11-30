"""Closed R133 contact: independent port-block calibration, energy accounting and currents."""
import argparse
from fractions import Fraction
import json
from math import pi, sqrt
from pathlib import Path
import runpy
import numpy as np
import scipy
from scipy.linalg import block_diag
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
UP, DOWN = I
EP, EC, GAP, HOP = .5, 2., 1.5, .7
TOL = 1e-10


def load(path):
    return json.loads((ROOT / path).read_text())


def matrix(raw):
    return np.array([[complex(float(Fraction(a)), float(Fraction(b))) for a, b in row] for row in raw])


def expectation(v, op):
    return float(np.vdot(v, op @ v).real)


def port_calibration(full):
    block = full[2:, 2:]
    probes = [UP, DOWN, (UP+DOWN)/sqrt(2), (UP+1j*DOWN)/sqrt(2)]
    a,b,c,d = [expectation(v, block) for v in probes]
    center = (a+b)/2
    off = complex(c-center, center-d)
    rebuilt = np.array([[a, off], [off.conjugate(), b]])
    eigenvalues = np.linalg.eigvalsh(rebuilt)
    return dict(probe_readings=[a,b,c,d], gap=float(np.ptp(eigenvalues)),
                eigenvalues=eigenvalues.tolist(), eta_eigen_residual=float(abs(rebuilt[1,0])),
                reconstruction_error=float(np.max(abs(rebuilt-block))))


def exact_port_readings(packet, contact_block):
    ring = runpy.run_path(str(ROOT / "experiments/EXP-r133-marked-spinor/check.py"))
    def exact(raw):
        return tuple(tuple(ring["Gaussian"](Fraction(a), Fraction(b)) for a,b in row) for row in raw)
    multiply = ring["mul"]
    dual = ring["adj"](exact(contact_block))
    readings = {}
    for event in packet["realizations"]:
        if (event["order"],event["frame"]) != ("MS","original"):
            continue
        spinor = exact(event["spinor"])
        traveler = spinor
        for row in reversed(event["rows"]):
            traveler = multiply(exact(row["link"]),traveler)
        readings[event["case"]] = {key:multiply(dual,state)[0][0].norm2()
                                   for key,state in (("bypass",spinor),("loop",traveler))}
    return readings


def returned_states(event):
    rows = event["rows"]
    key = lambda name: json.dumps(name, separators=(",", ":"))
    route = {key(rows[(j+1) % len(rows)]["name"]): (key(row["name"]), matrix(row["link"]))
             for j, row in enumerate(rows)}
    start = key(event["mark"])
    v = matrix(event["spinor"]).ravel()
    traveler, address = v.copy(), start
    walked = []
    for _ in rows:
        walked.append(address)
        address, link = route[address]
        traveler = link @ traveler
    if len(set(walked)) != 3 or address != start:
        raise ValueError("Incomplete named return")
    return dict(bypass=v, loop=traveler)


def contact(w, eta, rotor=False, coupling=HOP):
    frames = [I] if not rotor else [s*x for x in (I, 1j*X, 1j*Y, 1j*Z) for s in (1,-1)]
    n = 2*len(frames)
    eye = np.eye(n)
    zero = np.zeros_like(eye)
    odd = np.zeros((1,1)) if not rotor else (np.eye(8)-np.eye(8)[np.arange(8)^1])/2
    frame_energy = np.kron(odd, GAP*I)
    transfer = block_diag(*(f @ w.conj().T for f in frames))
    interaction = coupling*np.block([[zero, transfer.conj().T], [transfer, zero]])
    node = block_diag(EC*eye, zero)
    port = block_diag(zero, EP*eye)
    frame = block_diag(frame_energy, frame_energy)
    carried_eta = block_diag(*(np.outer(f@eta, (f@eta).conj()) for f in frames))
    fixed_eta = np.kron(np.eye(len(frames)), np.outer(eta, eta.conj()))
    return dict(ham=node+port+frame+interaction, terms=[node,port,frame,interaction],
                population=block_diag(zero,eye), fixed=block_diag(zero,fixed_eta),
                carried=block_diag(zero,carried_eta), copies=len(frames))


def simulate(model, v, expected_mode, rotor, times):
    ham = model["ham"]
    copies = model["copies"]
    node = np.tile(v, copies)/sqrt(copies)
    initial = np.r_[node, np.zeros_like(node)]
    levels, basis = np.linalg.eigh(ham)
    coeff = basis.conj().T @ initial
    bare_port = model["terms"][1]
    current = 1j*(ham @ bare_port - bare_port @ ham)

    def state(t):
        return basis @ (np.exp(-1j*t*levels)*coeff)

    def flux(t):
        return expectation(state(t), current)

    delta = GAP if rotor else 0.
    omega = np.hypot(HOP, (EC-EP-delta)/2)
    vals = (HOP/omega*np.sin(omega*times))**2
    theory = np.stack([EC*(1-vals), EP*vals, delta*vals, (EC-EP-delta)*vals], axis=1)
    measured = []
    max_mode_error = max_current_error = max_norm_error = 0.
    for t, n in zip(times, vals):
        u = state(t)
        measured.append([expectation(u, term) for term in model["terms"]])
        max_mode_error=max(max_mode_error, abs(expectation(u, model["population"])-n),
            abs(expectation(u, model["carried"])-n*expected_mode),
            abs(expectation(u, model["fixed"])-n*(.5 if rotor else expected_mode)))
        max_norm_error=max(max_norm_error, abs(np.vdot(u,u).real-1))
        max_current_error=max(max_current_error, abs(flux(t)-EP*HOP**2/omega*np.sin(2*omega*t)))
    samples=np.asarray(measured)
    # Search for sign changes on an absolute time grid; no predicted root is used to bracket one.
    grid=np.linspace(1e-6,8.,101)
    currents=[flux(t) for t in grid]
    roots=[brentq(flux,a,b,xtol=1e-14) for a,b,fa,fb in zip(grid,grid[1:],currents,currents[1:]) if fa*fb<0]
    root_error=max(abs(roots[i]-(i+1)*pi/(2*omega)) for i in range(2))
    peak=state(roots[0])
    signs=[int(np.sign(flux(t))) for t in (roots[0]/2, (roots[0]+roots[1])/2, roots[1]+roots[0]/2)]
    record=dict(first_reversal=roots[0], second_reversal=roots[1], current_signs=signs,
        peak_population=expectation(peak, model["population"]),
        peak_energies=[expectation(peak,k) for k in model["terms"]],
        samples=[dict(t=float(times[j]), energies=measured[j], current=flux(times[j]))
                 for j in np.linspace(0,len(times)-1,9,dtype=int)],
        first_peak_fixed_eta_conditional=expectation(peak,model["fixed"])/expectation(peak,model["population"]))
    errors=dict(energy_terms=float(np.max(abs(samples-theory))), conservation=float(np.max(abs(samples.sum(axis=1)-EC))),
        mode=max_mode_error, norm=max_norm_error, current=max_current_error, roots=root_error)
    return samples, record, errors


def run(profile):
    packet=load("closure/inputs/q02_paired_orientation.json")
    history=load("results/RUN-20261130-85616a0aa48b/stdout.txt")["histories"]["MS"]
    w0=matrix(history["contact_block"])
    # The two port and reader frames are exactly those recorded in the Q02 preparation.
    reader_frame=(3*I+4j*Z)/5
    port_frame=(4*I+3j*Y)/5
    energy_model=contact(w0,UP)
    calibrations={name:port_calibration(energy_model["ham"]+block_diag(0*I, offset))
                  for name,offset in (("archive",0*I),("test_z",Z/4),("test_y",Y/4))}
    checks=dict(archive_calibration=calibrations["archive"]["gap"]<TOL,
        positive_and_rotated_controls=(abs(calibrations["test_z"]["gap"]-.5)<TOL
        and calibrations["test_z"]["eta_eigen_residual"]<TOL
        and abs(calibrations["test_y"]["gap"]-.5)<TOL and abs(calibrations["test_y"]["eta_eigen_residual"]-.25)<TOL),
        four_probes_reconstruct_all=max(c["reconstruction_error"] for c in calibrations.values())<TOL)
    times=np.linspace(0,8,65 if profile=="fast" else 257)
    targets={"A":{"loop":40912/390625,"bypass":16/25}, "B":{"loop":386512/390625,"bypass":5968/15625}}
    exact = exact_port_readings(packet,history["contact_block"])
    checks["rational_mode_readings"] = all(float(x)==targets[k][j] for k,z in exact.items() for j,x in z.items())
    records={}
    port_traces={}
    errors={}
    conditional_residual=0.
    count=0
    for e in packet["realizations"]:
        label,order,frame=e["case"],e["order"],e["frame"]
        ka,kp=(I,I) if frame=="original" else (reader_frame,port_frame)
        w=ka@w0@kp.conj().T
        eta=kp@UP
        for route,v in returned_states(e).items():
            expected=targets[label][route]
            conditional_residual=max(conditional_residual,abs(abs(np.vdot(eta,w.conj().T@v))**2-expected))
            for rotor in (False,True):
                model=contact(w,eta,rotor)
                samples,rec,err=simulate(model,v,expected,rotor,times)
                mode="dynamic" if rotor else "fixed"
                port_traces[(label,order,frame,route,mode)]=samples[:,1]
                for key,value in err.items():
                    errors[key]=max(errors.get(key,0.),value)
                checks["inflow_backflow_inflow"]=checks.get("inflow_backflow_inflow",True) and rec["current_signs"]==[1,-1,1]
                if order=="MS" and frame=="original":
                    records["/".join((label,route,mode))]=rec
                count+=1
    contrasts=[]
    for (label,order,frame,route,mode),trace in port_traces.items():
        if label=="B":
            contrasts.append(float(np.max(abs(trace-port_traces[("A",order,frame,route,mode)]))))
    coupling_off=contact(w0,UP,coupling=0.)
    dark=coupling_off["ham"]
    checks["disconnected_zero_current"]=np.max(abs(dark@coupling_off["terms"][1]-coupling_off["terms"][1]@dark))<TOL
    a = next(e for e in packet["realizations"] if (e["case"],e["order"],e["frame"])==("A","MS","original"))
    substituted = dict(a, case="B")
    duplicate_state = returned_states(substituted)["loop"]
    duplicate_eta = abs(np.vdot(UP, w0.conj().T@duplicate_state))**2
    checks["duplicate_A_fails_B_polarization"]=(abs(duplicate_eta-targets["A"]["loop"])<TOL
        and abs(duplicate_eta-targets["B"]["loop"])>.8)
    checks["all_32_histories"]=count==32 and len(contrasts)==16
    checks["full_trajectories"]=max(errors.values())<TOL
    checks["conditional_mode_probabilities"]=conditional_residual<TOL
    checks["zero_A_B_bare_energy_contrast"]=max(contrasts)<TOL
    out=dict(producer="Q-02", recipient="Q10", interface="IF-Q02-Q10-TRANSPORT",
        base=packet["base"], bare_port_block="e_p I_2", intrinsic_mode_gap="0",
        conditional_eta_probabilities={k:{j:str(v) for j,v in z.items()} for k,z in exact.items()},
        loop_B_minus_A_conditional_eta=str(exact["B"]["loop"]-exact["A"]["loop"]),
        parameters=dict(node=EC,port=EP,odd_frame_increment=GAP,exchange=HOP,hbar=1),
        model_current={mode:{key:records["A/loop/"+mode][key] for key in
            ("first_reversal","second_reversal","current_signs","peak_population","peak_energies")}
            for mode in ("fixed","dynamic")},
        peak_energy_order=["node_bare","port_bare","frame","interaction"], B_minus_A_total_port_energy="0",
        domain="Closed scalar-spin Hamiltonian, empty port, same frame state and same contact for A and B.",
        photons_or_outgoing_energy_measured=None, physical_emission_fronts=None)
    checks = {key:bool(value) for key,value in checks.items()}
    return dict(assertions=checks, dependencies={"numpy":np.__version__,"scipy":scipy.__version__},
        calibration=calibrations, energy_order=["node_bare","port_bare","frame","interaction"],
        samples_per_trajectory=len(times), span=[0,8], histories=count, representative_records=records,
        max_errors=errors, max_conditional_mode_error=conditional_residual, max_energy_contrast=max(contrasts),
        outputs={"q02_port_energy":out} if all(checks.values()) else {})


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),required=True)
    args=parser.parse_args()
    result=run(args.profile)
    print(json.dumps(result,ensure_ascii=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
