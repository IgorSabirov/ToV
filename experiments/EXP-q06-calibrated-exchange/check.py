"""Compare frozen predictions with quadratures from the four-qubit apparatus."""
import argparse
import cmath
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import calibrate
import device

HERE = Path(__file__).resolve().parent
FROZEN = HERE / "forecasts.jsonl"
TOL = 1e-11


def named_boundary(mask, start, couplings):
    ring = calibrate.add.named([(mask >> i)&1 for i in range(4)])
    for _ in range(2):
        ring = calibrate.add.forward(ring, (1, -1))
    dest = sum(label << name[1] for name, label in ring)
    wave = device.prepare({mask: 1})
    device.sweep(wave, [device.gate(k) for k in couplings], start)
    return max(abs(abs(z)-int(i == dest)) for i, z in enumerate(wave))


def collisions(start):
    occupied = {0, 2}
    counts = [0]*4
    for _ in range(2):
        for raw in range(start, start+3):
            j, k = raw%4, (raw+1)%4
            if {j,k} <= occupied:
                counts[j] += 1
            occupied = {k if p == j else j if p == k else p for p in occupied}
    assert occupied == {0, 2}
    return counts


def expected_ratio(couplings, counts):
    # Independent spectral check of the doubly occupied local eigenstate.
    return cmath.exp(-0.5j*math.pi*sum((k-2)*count for k, count in zip(couplings, counts)))


def experiment():
    frozen = [json.loads(line) for line in FROZEN.read_text().splitlines()]
    assert frozen == calibrate.freeze()
    expected = {r["id"]: r for r in frozen}
    raw = io.StringIO(newline="")
    csvout = csv.writer(raw, lineterminator="\n")
    csvout.writerow(["case", "start_bond", "law", "P0_F4", "Ppi2_F4", "P0_F8", "Ppi2_F8"])
    error = dict(control=0.0, analytic=0.0, named=0.0)
    summaries, samples = [], []
    rows = 0
    for start in (0, 1):
        counts = collisions(start)
        for law, couplings in device.LAWS.items():
            for mask in range(16):
                error["named"] = max(error["named"], named_boundary(mask, start, couplings))
            target = expected_ratio(couplings, counts)
            matched = {"positive4": 0, "negative4": 0, "positive8": 0}
            inferred = []
            for case, phases in calibrate.cases():
                pre = expected[case]
                for key, n, preparations in (
                    ("controls4", 1, (("vac",device.VAC), ("X",device.X), ("Y",device.Y))),
                    ("controls8", 2, (("vac",device.VAC), ("site0",device.SITE0), ("site2",device.SITE2)))):
                    for label, ket in preparations:
                        measured = device.read(ket, n, phases, couplings, start)
                        error["control"] = max(error["control"],
                                               *(abs(x-y) for x,y in zip(measured, pre[key][label])))
                r4 = device.read(device.PAIR, 1, phases, couplings, start)
                r8 = device.read(device.PAIR, 2, phases, couplings, start)
                csvout.writerow([case, start, law, *(f"{p:.13f}" for p in [*r4,*r8])])
                a4, a8 = map(calibrate.amplitude, (r4, r8))
                baseline = complex(*pre["forecast"]["unsigned4"])
                baseline8 = complex(*pre["forecast"]["both8"])
                eta4, eta8 = a4/baseline, a8/baseline8
                matched["positive4"] += abs(a4-baseline) < TOL
                matched["negative4"] += abs(a4-complex(*pre["forecast"]["fock4"])) < TOL
                matched["positive8"] += abs(a8-baseline8) < TOL
                error["analytic"] = max(error["analytic"], abs(eta4-target), abs(eta8-target**2))
                inferred.append((eta4, eta8))
                if case == "off_grid":
                    samples.append(dict(start=start, law=law, probabilities4=[round(p,14) for p in r4],
                                        A4=calibrate.encode(a4), A8=calibrate.encode(a8)))
                rows += 1
            av4, av8 = [sum(column)/len(column) for column in zip(*inferred)]
            summaries.append(dict(start=start, law=law, occupied_bond_hits=counts,
                                  eta4=calibrate.encode(av4), eta8=calibrate.encode(av8),
                                  matched=matched))
    required = {"uniform_0": (-1,1), "uniform_2": (1,1), "uniform_1": (1j,-1)}
    tests = []
    for entry in summaries:
        law = entry["law"]
        pair = required[law] if law in required else ((-1 if entry["start"]==0 else 1), 1)
        m = entry["matched"]
        tests.append(max(abs(complex(*entry["eta"+steps])-z) for steps,z in zip(("4","8"),pair)) < TOL
                     and [m["positive4"],m["negative4"],m["positive8"]] ==
                     [65*int(pair[0]==1),65*int(pair[0]==-1),65*int(pair[1]==1)])
    csvdata = raw.getvalue()
    packet = dict(producer="Q-06", recipient="Q10", interface="IF-Q06-Q10-FOCK",
                  phase_cases=len(frozen), law_schedule_phase_settings=rows, complex_pair_readouts=2*rows,
                  forecasts_sha256=hashlib.sha256(FROZEN.read_bytes()).hexdigest(),
                  readings_sha256=hashlib.sha256(csvdata.encode()).hexdigest(),
                  conditions="Quiet C4; ports a1(0),a1(2); shared arm phase; two calibrated quadratures; explicit gate schedules.",
                  schedule_start_meaning="First bond starts at this named site; the marked bond stays (1,2).",
                  lambda_on_bonds_01_12_23_30=device.LAWS, observations=summaries,
                  off_grid=dict(forecasts=expected["off_grid"], pair=samples),
                  max_errors=error, physical_pair_readout=None, native_R130_phase_law=None)
    assertions = dict(named_sweep=error["named"]<TOL, calibration_independent=error["control"]<TOL,
                      pair_eigenphase_crosscheck=error["analytic"]<TOL,
                      signed_unsigned_and_interacting_controls=all(tests),
                      complete_grid=len(expected)==65 and rows==520)
    return dict(outputs={"q06_calibrated_exchange": packet}, assertions=assertions), csvdata


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast","deep"), default="deep")
    parser.add_argument("--raw", action="store_true", help="Print all ideal pair probabilities as CSV")
    args = parser.parse_args()
    results, raw = experiment()
    if args.raw:
        print(raw, end="")
    else:
        print(json.dumps(results, indent=2))
    raise SystemExit(0 if all(results["assertions"].values()) else 1)
