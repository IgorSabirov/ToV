"""Run two preparations; send only the paired readings and times to a separate decoder."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
import scipy

from probe import orbit_matrices, record


HERE = Path(__file__).resolve().parent
PRIOR = Path("results/RUN-20261130-9a0d7bb66630/stdout.txt")


def decode(row):
    output = subprocess.check_output([sys.executable, str(HERE / "reader.py")],
                                     input=json.dumps(row), text=True)
    return json.loads(output)


def with_contrast(a, b):
    return {"A": a, "B": b, "A_minus_B": a - b}


def compare(profile):
    lock = json.loads((HERE / "prediction.json").read_text())
    prior = json.loads(PRIOR.read_text())
    size, samples, rtol = (24, 21, 1e-9) if profile == "fast" else (36, 41, 2e-12)
    clock = np.linspace(0., lock["common_proper_time_window"], samples)
    matrices = orbit_matrices(size)
    diagnostics, reads, raw, swapped = {}, {}, {}, {}
    for tag in ("A", "B"):
        run = record(tag, prior["slices"][tag], clock, matrices, rtol)
        raw[tag] = {mode: run.pop(mode) for mode in ("moving", "fixed")}
        diagnostics[tag] = run
        reads[tag] = {mode: decode(row) for mode, row in raw[tag].items()}
        row = raw[tag]["moving"]
        swapped[tag] = decode({"clock": row["clock"], "q0": row["q90"], "q90": row["q0"]})["phase_rad"]

    values = {
        "ordered_full_state": with_contrast(*(reads[t]["moving"]["phase_rad"] for t in ("A", "B"))),
        "frozen": with_contrast(*(reads[t]["fixed"]["phase_rad"] for t in ("A", "B"))),
        "instantaneous_gap_integral": with_contrast(*(diagnostics[t]["instantaneous_gap_integral"] for t in ("A", "B"))),
    }
    tolerance = lock["absolute_tolerance_rad"]
    target = lock["predictions"]
    errors = {kind: {key: x - target[kind][key] for key, x in row.items()} for kind, row in values.items()}
    moving = values["ordered_full_state"]
    checks = {
        "matched_optical_start": all(prior["assertions"].values()) and abs(prior["optical_length_A_minus_B"]) < 1e-8,
        "registered_start_scales": max(v["start_scale_error"] for v in diagnostics.values()) < 1e-8,
        "background_constraint_and_state_norm": all(max(v["constraint_error"], v["norm_error"]) < 1e-8 for v in diagnostics.values()),
        "common_elapsed_time": all(abs(r["elapsed"] - lock["common_proper_time_window"]) < 1e-14 for tag in reads.values() for r in tag.values()),
        "ordered_phases_and_contrast": max(map(abs, errors["ordered_full_state"].values())) < tolerance and moving["A_minus_B"] > 0,
        "frozen_control": max(map(abs, errors["frozen"].values())) < tolerance,
        "instantaneous_reference": max(map(abs, errors["instantaneous_gap_integral"].values())) < tolerance,
        "contrast_resolves_both_alternatives": all(abs(moving["A_minus_B"] - target[k]["A_minus_B"]) > tolerance for k in ("frozen", "instantaneous_gap_integral")),
        "swapping_quadratures_reverses_sign": all(abs(swapped[t] + moving[t]) < 1e-10 for t in ("A", "B")),
    }
    return {
        "assertions": checks, "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__},
        "hermite_size": size, "samples_per_series": samples, "numerics": diagnostics,
        "reader_outputs": reads, "swapped_phase_rad": swapped, "values_rad": values,
        "residuals_rad": errors,
        "q10_input": {"sol_expanding_phase": {
            "producer": "Q-07", "consumer": "Q10", "law": "i dpsi/dtau=sqrt(L(tau)) psi in fixed L2(dw)",
            "proper_window": float(clock[-1]), "start_times": {t: v["start_time"] for t, v in diagnostics.items()},
            "decoded_phase_rad": moving, "fixed_control_contrast_rad": values["frozen"]["A_minus_B"],
            "instantaneous_gap_contrast_rad": values["instantaneous_gap_integral"]["A_minus_B"],
            "contrast_error_rad": errors["ordered_full_state"]["A_minus_B"],
            "absolute_tolerance_rad": tolerance, "physical_phase_readings": None,
        }},
        "raw": raw,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    result = compare(parser.parse_args().profile)
    print(json.dumps(result, separators=(",", ":"), allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
