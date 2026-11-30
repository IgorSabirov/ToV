"""A translating seam degree of freedom drives one named rewrite and measures work."""
import argparse
import json
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import scipy
from scipy.linalg import expm

parent = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(parent / "EXP-q02-receiver-rewrite"))
import model as ring

W, LENGTH, P0 = 1/8, 1/4, 32.
TIMES = (0., 1+W, 1+W+LENGTH, 2.)
LABELS = ("A", "B", "plus", "minus")
MODES = ("coupled", "no_local_contact", "held")
TOL = 1e-9


def wave_envelope(delta):
    return np.sqrt(64/(35*W))*np.cos(np.pi*delta/(2*W))**4


class Propagator:
    def __init__(self, matrix):
        self.energies, self.basis = np.linalg.eigh(matrix)

    def evolve(self, states, durations):
        # One row per packet characteristic, expressed in the site basis.
        phases = np.exp(-1j*durations[:, None]*self.energies)
        return ((states @ self.basis.conj())*phases) @ self.basis.T


class Passage:
    def __init__(self, h0, h1, local, mode):
        self.old = h0
        self.new = h0 if mode == "held" else h1
        self.contact = local if mode == "coupled" else np.zeros_like(local)
        self.steps = [Propagator(h) for h in (h0, self.new+self.contact, self.new)]

    def fibers(self, delta, time, start):
        crossing = 1-delta
        elapsed = time-crossing
        durations = (np.minimum(time, crossing), np.clip(elapsed, 0., LENGTH),
                     np.maximum(0., elapsed-LENGTH))
        states = np.broadcast_to(start, (len(delta), len(start)))
        for step, duration in zip(self.steps, durations):
            if np.any(duration):
                states = step.evolve(states, duration)
        return states


def densities(states, weights):
    return states.T @ (weights[:, None]*states.conj())


def measure(model, start, target, time, n):
    dx = 4/n
    grid = np.arange(n)*dx-2
    support = abs(grid) < W
    delta = grid[support]
    states = model.fibers(delta, time, start)
    amplitude = wave_envelope(delta)*np.exp(1j*P0*(delta-1))
    packet = np.zeros((n, len(start)), complex)
    packet[support] = amplitude[:, None]*states
    # Translation and a global carrier phase leave the momentum distribution invariant.
    psi_k = np.fft.fft(packet, axis=0, norm="ortho")
    k = 2*np.pi*np.fft.fftfreq(n, dx)
    register = float(dx*(k @ np.sum(abs(psi_k)**2, axis=1)))
    rho = densities(states, dx*abs(amplitude)**2)
    bare = model.old if time == 0 else model.new
    ring_energy = float(np.trace(rho @ bare).real)
    contact_energy = float(np.trace(rho @ model.contact).real) if time == 1+W else 0.
    ports = ring.EP*rho.diagonal().real[8:].reshape(4, 2).sum(axis=1)
    return rho, dict(ring=ring_energy, register=register, contact=contact_energy,
                     total=ring_energy+register+contact_energy, ports=ports.tolist(),
                     purity=float(np.trace(rho @ rho).real),
                     fidelity_to_ideal=float(np.vdot(target, rho @ target).real))


def flat(values):
    return np.array([values[k] for k in ("ring","register","contact","total","purity","fidelity_to_ideal")]
                    + values["ports"])


def record_max(errors, key, difference):
    errors[key] = max(errors.get(key, 0.), float(np.max(np.abs(difference))))


def scenario(events, order, n, canonical, errors):
    ev = events["A"]
    rows, _, a = ring.initial(ev)
    _, after = ring.rewrite_rows(rows, a, order)
    v = ring.embed(a, rows[2][2])
    old = ring.parts(rows)
    new = ring.parts(after, merged=True)
    h = sum(old.values())
    h1 = sum(new.values())
    h0 = h1-new["hopping"]+v @ old["hopping"] @ v.conj().T
    local = np.diag([0.]*4+[ring.G]*2+[-ring.G]*2+[0.]*8)
    record_max(errors, "old_generator_on_image", h0 @ v-v @ h)
    starts = {k:ring.initial(event)[1] for k,event in events.items()}
    frame_e = np.array([1., 0.], complex)
    if ev["frame"] == "rotated":
        frame_e *= (3+4j)/5  # X inherits the old A frame, rotated by (3I+4iZ)/5.
    for label, sign in (("plus",1), ("minus",-1)):
        phase = np.zeros(12, complex)
        phase[:2] = frame_e/np.sqrt(2)
        phase[4:6] = sign*rows[2][2] @ phase[:2]
        starts[label] = expm(1j*h) @ phase
        outgoing = v @ phase
        ideal_jump = np.vdot(outgoing,h1 @ outgoing)-np.vdot(phase,h @ phase)
        record_max(errors, "phase_controls", ideal_jump-(1 if sign==1 else -3))
    record_max(errors, "overlap", np.vdot(starts["A"],starts["B"])+7/25)
    # Independent spatial quadrature for the reduced density matrix.
    x, weights = np.polynomial.legendre.leggauss(40)
    x *= W
    weights *= W*wave_envelope(x)**2
    logs = {}
    for mode in MODES:
        model = Passage(h0, h1, local, mode)
        logs[mode] = {}
        for label in LABELS:
            start = v @ starts[label]
            ideal_at_f = v @ (expm(-1j*h) @ starts[label])
            snapshots = []
            for time in TIMES:
                target = start if time == 0 else expm(-1j*(time-1)*h1) @ ideal_at_f
                rho, sample = measure(model, start, target, time, n)
                if canonical:
                    _, refined = measure(model, start, target, time, 2*n)
                    record_max(errors, "grid_doubling", flat(refined)-flat(sample))
                    quad = densities(model.fibers(x,time,start), weights)
                    record_max(errors, "gauss_density", quad-rho)
                    # Direct exponential product on a noncentral characteristic.
                    d = W/3
                    pre = min(time,1-d)
                    inside = np.clip(time-1+d,0,LENGTH)
                    post = max(0,time-1+d-LENGTH)
                    direct = expm(-1j*post*model.new) @ expm(-1j*inside*(model.new+model.contact)) @ expm(-1j*pre*h0) @ start
                    record_max(errors,"independent_propagator",model.fibers(np.array([d]),time,start)[0]-direct)
                record_max(errors, "unit_norm", np.trace(rho)-1)
                record_max(errors, "energy_balance", sample["total"]-(P0+np.vdot(start,h0 @ start).real))
                if mode=="held" or time==0:
                    record_max(errors, "free_register", sample["register"]-P0)
                snapshots.append(sample)
            logs[mode][label] = snapshots
    return logs


def run(n):
    input_file = ring.previous["load"]("closure/inputs/q02_paired_orientation.json")
    by_history = {}
    for event in input_file["realizations"]:
        by_history.setdefault((event["order"], event["frame"]), {})[event["case"]] = event
    errors = {}
    reference = None
    for events in by_history.values():
        for order in ("SM","MS"):
            logs = scenario(events, order, n, reference is None, errors)
            if reference is None:
                reference = logs
            for mode in MODES:
                for label in LABELS:
                    for s,t in zip(logs[mode][label], reference[mode][label]):
                        record_max(errors, "gauge_and_order", flat(s)-flat(t))
    mode_results = {}
    for mode, trials in reference.items():
        gains = {k:trial[-1]["register"]-trial[0]["register"] for k,trial in trials.items()}
        contrasts = [np.subtract(b["ports"],a["ports"]).tolist() for a,b in zip(trials["A"],trials["B"])]
        mode_results[mode] = dict(register_gains=gains, contrasts_B_minus_A=contrasts,
                                  late_ring_fidelity={k:trial[-1]["fidelity_to_ideal"] for k,trial in trials.items()},
                                  late_ring_purity={k:trial[-1]["purity"] for k,trial in trials.items()})
    primary = mode_results["coupled"]
    left,right,z,_ = primary["contrasts_B_minus_A"][-1]
    gains = primary["register_gains"]
    tests = dict(balanced=errors["energy_balance"]<TOL,opposite_phase_work=gains["plus"] < -TOL and gains["minus"] > TOL,
                 named_signs=left>TOL and right>TOL and z< -TOL)
    checks = dict(full_history=len(by_history)==4, numerical=max(errors.values())<TOL)
    packet = dict(producer="Q-02",recipient="Q10",interface="IF-Q02-Q10-TRANSPORT",
                  times_from_nominal_F=[t-1 for t in TIMES],port_order=["left","right","merged:old1","merged:old2"],
                  outcomes=mode_results, criteria=tests, joint_pass=all(tests.values()),
                  physical_clock=None,lower_bounded_register=False,
                  scope="One named F; prescribed translating coordinate, graph switching and one finite local merger contact.")
    return dict(assertions=checks, dependencies=dict(numpy=np.__version__,scipy=scipy.__version__),
                grid=n, error_maxima=errors, raw=reference, outputs={"q02_seam_work":packet} if all(checks.values()) else {})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast","deep"), required=True)
    result = run(2048 if parser.parse_args().profile=="fast" else 4096)
    print(json.dumps(result,ensure_ascii=False,allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
