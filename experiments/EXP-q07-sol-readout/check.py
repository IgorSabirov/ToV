"""Generate probe records, pass only observations to the reader, compare with the frozen targets."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

# Small dense matrices are faster on one thread; keep CI and local runs comparable.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import scipy

from source import copies, trace


HERE = Path(__file__).resolve().parent


def decode(clock, signal):
    raw = json.dumps({"clock": clock, "signal": signal})
    out = subprocess.check_output([sys.executable, str(HERE / "readout.py")], input=raw, text=True)
    return json.loads(out)


def run(profile):
    lock = json.loads((HERE / "prediction.json").read_text())
    size, steps = (63, 256) if profile == "fast" else (95, 512)
    states = copies(lock, steps)
    dt = lock["sample_interval"]
    model_time = dt * np.arange(1 + round(lock["signal_duration"] / dt))
    clock = np.round(lock["clock_origin"] + lock["clock_gain"] * model_time, 9).tolist()
    records, numerical = {}, {}
    setups = {
        "reference": (1., 1., 0.37),
        "A": (states["A"]["a"], states["A"]["c"], 0.71),
        "B": (states["B"]["a"], states["B"]["c"], -0.44),
        "common_a_A": (1., states["A"]["c"], 0.71),
        "common_a_B": (1., states["B"]["c"], -0.44),
    }
    for name, (a, c, phase) in setups.items():
        odd, even, numerical[name] = trace(a, c, phase, model_time, size, lock["signal_decimal_places"])
        records[name] = odd
        if name == "A":
            records["even_A"] = even
    readings = {name: decode(clock, values) for name, values in records.items()}
    lines = {name: readings[name]["frequency"] for name in setups}
    if any(f is None for f in lines.values()):
        raise ValueError("Missing expected line in odd-probe receiver")
    ratios = {name: f / lines["reference"] for name, f in lines.items()}
    split = ratios["A"] - ratios["B"]
    control = ratios["common_a_A"] - ratios["common_a_B"]
    pred = lock["ratios"]
    tol = lock["tolerance_in_units_of_f0"]
    residuals = {name: ratios[name] - pred[name] for name in pred}
    length_difference = states["A"]["length"] - states["B"]["length"]
    checks = {
        "matched_optical_lengths": abs(length_difference) < lock["clock_length_tolerance"],
        "hamiltonian_constraint": max(row["max_constraint"] for row in states.values()) < 1e-8,
        "unitary_probe_and_square_root": all(max(row["max_norm_error"], row["sqrt_relative_residual"]) < 1e-9 for row in numerical.values()),
        "five_rising_crossings_or_more": all(len(readings[name]["rising_crossings"]) >= lock["minimum_rising_crossings"] for name in setups),
        "both_locked_ratios": max(abs(v) for v in residuals.values()) < tol,
        "positive_locked_splitting": split > 0 and abs(split - lock["A_minus_B"]) < tol,
        "axis_only_null_rejected": split > tol,
        "swapped_labels_rejected": abs(ratios["B"] - pred["A"]) > tol and abs(ratios["A"] - pred["B"]) > tol,
        "common_transverse_scale_null": abs(control) < lock["common_transverse_control_max_contrast"],
        "even_probe_constant": readings["even_A"]["frequency"] is None and numerical["A"]["even_peak_to_peak_before_rounding"] < 1e-9,
    }
    return {
        "assertions": checks, "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__},
        "spatial_nodes": size, "slices": states, "optical_length_A_minus_B": length_difference,
        "propagation": numerical, "readings": readings, "normalized_lines": ratios,
        "errors_against_locked_ratios": residuals,
        "q10_input": {"sol_equal_axis_beat": {
            "producer": "Q-07", "consumer": "Q10", "stationary_copies": True,
            "optical_lengths": {tag: row["length"] for tag, row in states.items()},
            "frequency_over_common_standard": {tag: ratios[tag] for tag in ("A", "B")},
            "A_minus_B_over_f0": split, "common_a_contrast_over_f0": control,
            "split_error_against_locked_prediction": split - lock["A_minus_B"], "physical_readings_hz": None,
        }},
        "raw": {"clock": clock, "signals": records},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    result = run(parser.parse_args().profile)
    print(json.dumps(result, separators=(",", ":"), allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
