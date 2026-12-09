"""Decode independently generated time series and compare to locked predictions."""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
import scipy

from generate import PROBES, records


HERE = Path(__file__).resolve().parent
READER = HERE.parent / "EXP-q07-expanding-phase" / "reader.py"


def decode(row):
    stdout = subprocess.check_output([sys.executable, str(READER)], text=True, input=json.dumps(row))
    return json.loads(stdout)


def compare(profile):
    lock = json.loads((HERE / "prediction.json").read_text())
    prior = json.loads((Path("results") / lock["reference_run"] / "stdout.txt").read_text())
    size, steps, samples = (63, 80, 21) if profile == "fast" else (95, 320, 41)
    raw, readings, diagnostics = {}, {}, {}
    for tag in ("A", "B"):
        raw[tag], diagnostics[tag] = records(tag, prior["numerics"][tag], lock["proper_time_window"],
                                               size, steps, samples)
        readings[tag] = {name: decode(row) for name, row in raw[tag].items()}
    contrasts = {name: readings["A"][name]["phase_rad"] - readings["B"][name]["phase_rad"] for name in PROBES}
    gap = prior["values_rad"]["instantaneous_gap_integral"]["A_minus_B"]
    full = prior["values_rad"]["ordered_full_state"]["A_minus_B"]
    targets = lock["contrast_A_minus_B_rad"]
    tol = lock["absolute_contrast_tolerance_rad"]
    checks = {
        "reference_and_start": all(prior["assertions"].values()) and all(d["start_scale_error"] < 1e-8 for d in diagnostics.values()),
        "reference_values_match_lock": max(abs(gap - lock["integral_gap_reference_rad"]),
                                            abs(full - lock["full_contrast_reference_rad"])) < 1e-11,
        "geometry_and_norm": all(max(d["sampled_norm_error"], d["sampled_constraint_error"]) < 1e-8 for d in diagnostics.values()),
        "two_entries_only_and_hermitian": all(max(d["max_instantaneous_matrix_error"], d["max_asymmetry"]) < 1e-9 for d in diagnostics.values()),
        "common_initial_readings": all(len({(v["q0"][0], v["q90"][0]) for v in rows.values()}) == 1 for rows in raw.values()),
        "same_resolved_window": all(r["samples"] == samples and abs(r["elapsed"] - lock["proper_time_window"]) < 1e-14 for rows in readings.values() for r in rows.values()),
        "full_probe_reproduced": all(abs(readings[t]["full"]["phase_rad"] - prior["values_rad"]["ordered_full_state"][t]) < tol for t in raw) and abs(contrasts["full"] - full) < tol,
        "omit_12_prediction": abs(contrasts["omit_12"] - targets["omit_12"]) < tol,
        "omit_03_prediction": abs(contrasts["omit_03"] - targets["omit_03"]) < tol,
        "swapped_masks_rejected": abs(contrasts["omit_12"] - targets["omit_03"]) > tol and abs(contrasts["omit_03"] - targets["omit_12"]) > tol,
        "gap_agreement_only_for_12_mask": abs(contrasts["omit_12"] - gap) < tol and abs(contrasts["omit_03"] - gap) > tol,
    }
    return {
        "assertions": checks, "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__},
        "grid_nodes": size, "propagation_steps": steps, "samples_per_row": samples,
        "diagnostics": diagnostics, "reader_outputs": readings, "raw": raw,
        "q10_input": {"sol_pair_readout": {
            "producer": "Q-07", "consumer": "Q10", "prior_run": lock["reference_run"],
            "proper_window": lock["proper_time_window"], "probe_pairs_omitted": PROBES,
            "A_minus_B_rad": contrasts, "instantaneous_gap_reference_rad": gap,
            "contrast_minus_gap_rad": {key: val - gap for key, val in contrasts.items()},
            "errors_against_predeclared_rad": {key: contrasts[key] - val for key, val in targets.items()},
            "absolute_tolerance_rad": tol, "physical_probe_readings": None,
        }},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    result = compare(parser.parse_args().profile)
    print(json.dumps(result, separators=(",", ":"), allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
