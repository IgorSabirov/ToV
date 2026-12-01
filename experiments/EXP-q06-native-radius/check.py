"""Load the committed forecasts; compare them with the native models and two carriers."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import freeze
import native
import carrier

HERE = Path(__file__).resolve().parent
MODELS = ("neighbour", "fock", "uniform_0", "bond_12")
TOL = 1e-11


def sweep_error(length, law):
    residual = 0.0
    for mask in range(1<<length):
        ring = freeze.add.named(tuple((mask>>i)&1 for i in range(length)))
        for _ in range(2):
            ring = freeze.add.forward(ring, (1,-1))
        target = sum(word<<freeze.atom(node) for node,word in ring)
        state = carrier.evolve(length,{mask:1},1,(1,1,1),law)
        residual = max(residual, *(abs(abs(a)-int(k==target)) for k,a in state.items()))
    return residual


def run():
    frozen_file = HERE/"forecasts.jsonl"
    frozen = [json.loads(line) for line in frozen_file.read_text().splitlines()]
    assert frozen == list(freeze.freeze())
    forecast = {(r["prep"],r["case"]):r for r in frozen}
    raw = io.StringIO(newline="")
    writer = csv.writer(raw,lineterminator="\n")
    writer.writerow(["prep","case",*(model+suffix for model in MODELS for suffix in ("_P0","_Ppi2"))])
    boundary = max(sweep_error(n,law) for n in (4,6) for law in ("uniform_0","bond_12"))
    maximum = dict(native_prediction=0., control_probability=0., carrier_class=0., named_sweep=boundary)
    summaries = {}
    samples = {}
    for label, length, offset, steps, exchange in freeze.PREPS:
        stats = native.history(length,offset,steps)[1]
        ratios = {name:[] for name in MODELS}
        matches = {name:{"fock":0,"neighbour":0} for name in MODELS}
        for case, phases in freeze.meter.cases():
            pre = forecast[label,case]
            readings = native.native_read(length,offset,steps,phases,freeze.KAPPA)
            for law in ("uniform_0","bond_12"):
                observed = carrier.controls_and_pair(length,offset,steps,exchange,phases,law)
                readings[law] = observed.pop("pair")
                assert observed.keys() == pre["controls"].keys()
                for key, r in observed.items():
                    maximum["control_probability"] = max(maximum["control_probability"],
                        *(abs(a-b) for a,b in zip(r,pre["controls"][key])))
            writer.writerow([label,case,*(f"{p:.13f}" for k in MODELS for p in readings[k])])
            for name in MODELS:
                amplitude = freeze.meter.amplitude(readings[name])
                ratios[name].append(amplitude/complex(*pre["baseline"]))
                for hypothesis in ("fock","neighbour"):
                    delta = abs(amplitude-complex(*pre[hypothesis]))
                    matches[name][hypothesis] += delta<TOL
                    if name == hypothesis:
                        maximum["native_prediction"] = max(maximum["native_prediction"],delta)
            if case=="off_grid":
                samples[label] = dict(calibration=pre, pair_probabilities=readings)
        # Independent count: each occupied qubit that crosses the end of the
        # open sweep passes the other particle. Count the bonds in the occupation basis.
        pair = {0,offset}
        bond_hits = [0]*(length-1)
        for _ in range(steps//2):
            for j in range(length-1):
                if {j,j+1} <= pair:
                    bond_hits[j] += 1
                pair = {j+1 if site==j else j if site==j+1 else site for site in pair}
        assert pair=={0,offset}
        for name, sign in (("uniform_0",(-1)**sum(bond_hits)),("bond_12",(-1)**bond_hits[1])):
            maximum["carrier_class"] = max(maximum["carrier_class"],*(abs(z-sign) for z in ratios[name]))
        summaries[label] = dict(native=stats, carrier_hits_by_bond=bond_hits,
                                 mean_eta={k:freeze.meter.encode(sum(rs)/len(rs)) for k,rs in ratios.items()},
                                 matching_forecasts=matches)
    radius=[(s["native"]["center_hits"],s["native"]["nonfactorizing_site_times"]) for s in summaries.values()]
    text = raw.getvalue()
    packet = dict(producer="Q-06",recipient="Q10",interface="IF-Q06-Q10-FOCK",
                  models=list(MODELS), phase_settings=65, preparations=4, pair_readouts=len(forecast)*len(MODELS),
                  forecast_sha256=hashlib.sha256(frozen_file.read_bytes()).hexdigest(),
                  readings_sha256=hashlib.sha256(text.encode()).hexdigest(), max_errors=maximum,
                  summaries=summaries, off_grid=samples, kappa=freeze.KAPPA,
                  scope="Native product of instantaneous scalar radius-one phases relative to unsigned occupancy routing; same named geometry, phases and reference across sectors; no memory.",
                  physical_pair_quadratures=None, native_phase_law_selected=None)
    checks = dict(all_forecasts=len(forecast)==260, complex_amplitudes=max(maximum.values())<TOL,
                  local_factorization=radius==[(8,8),(0,0),(0,0),(12,12)],
                  native_exchange=[s["native"]["pair_endpoints"] for s in summaries.values()]==[[2,0],[3,0],[0,3],[0,2]])
    return dict(outputs={"q06_native_radius_exchange":packet},assertions=checks),text


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),default="deep")
    parser.add_argument("--raw",action="store_true")
    args = parser.parse_args()
    report,raw = run()
    print(raw if args.raw else json.dumps(report,indent=2),end="" if args.raw else "\n")
    raise SystemExit(0 if all(report["assertions"].values()) else 1)
