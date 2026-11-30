"""Compare a position-only balance with forecasts registered from Q08 bond energies."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import numpy as np
import scipy
from meter import balance, measure

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1] / "closure/inputs/ssh_wall_number_and_bond_energy.json"


def run():
    plan = json.loads((HERE/"forecast.json").read_text())
    source = json.loads(PARENT.read_text())["measured"]["profiles_by_state"]
    states = {"A":"empty", "B":"filled", "C":"promoted"}
    prepared = {
        name: {s: measure(s, case["bond"], case["slope"], plan["stiffnesses"]) for s in states}
        for name, case in plan["cases"].items()
    }
    calibration = [dict(load=load, **balance(lambda x: -load*x, k))
                   for k in plan["stiffnesses"] for load in (-0.5, 0.5)]
    errors = []
    refinements = []
    registered = []
    for name, case in plan["cases"].items():
        for s, key in states.items():
            row = prepared[name][s]
            target = case["forecast"][s]
            registered.append(abs(target-case["slope"]*source[key]["energy_per_bond"][case["bond"]]))
            errors.append(abs(row["force_at_reference"]-target))
            refinements.append(abs(row["force_at_reference"]-row["previous_extrapolation"]))
    main = prepared["marked"]
    mirror = prepared["reversed_slope"]
    zero = prepared["uncoupled"]
    center = prepared["weak_center"]
    def delta(rows, s, t):
        return rows[s]["force_at_reference"] - rows[t]["force_at_reference"]
    checks = {
        "parent_input_hash": sha256(PARENT.read_bytes()).hexdigest() == plan["parent_input_sha256"],
        "forecast_agrees_with_parent_Q08": max(registered) < 1e-12,
        "two_signed_calibration_loads": max(abs(r["spring_readout"]-r["load"]) for r in calibration) < 1e-8,
        "all_stable_interior_positions": all(r["total_curvature"] > 0 and abs(r["displacement"]) < 0.125
                                             for trial in prepared.values() for state in trial.values()
                                             for r in state["readings"]),
        "forces_within_registered_tolerance": max(errors) < plan["tolerance"],
        "halving_compliance_converges": max(refinements) < plan["refinement_tolerance"],
        "marked_A_equals_B": abs(delta(main,"B","A")) < plan["tolerance"],
        "marked_C_less_compressive": delta(main,"C","A") > plan["min_contrast"],
        "contrast_vanishes_on_weak_center": abs(delta(center,"C","A")) < plan["tolerance"],
        "zero_length_coupling_zero_signal": max(abs(v["force_at_reference"]) for v in zero.values()) < 1e-8,
        "reversing_slope_reverses_force": max(abs(main[s]["force_at_reference"]+mirror[s]["force_at_reference"])
                                              for s in states) < plan["tolerance"],
    }
    return dict(assertions=checks, cases=prepared, calibration=calibration,
                max_force_error=max(errors), max_refinement_difference=max(refinements),
                marked_C_minus_A=delta(main,"C","A"), dependencies=dict(numpy=np.__version__,scipy=scipy.__version__))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", required=True, choices=["fast","deep"])
    parser.parse_args()
    result = run()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
