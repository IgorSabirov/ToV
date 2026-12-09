"""Two contiguous phase windows, a separately prepared control and a gap reference."""
import argparse
import json
import os
import subprocess
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import scipy
from scipy.linalg import eigh_tridiagonal
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "EXP-q07-pair-readout"))
from generate import PROBES, background, records


def decode(row):
    reader = HERE.parent / "EXP-q07-expanding-phase" / "reader.py"
    output = subprocess.check_output([sys.executable, str(reader)], input=json.dumps(row), text=True)
    return json.loads(output)


def read_run(run_id):
    return json.loads((Path("results") / run_id / "stdout.txt").read_text())


def gap_integral(scales, start, end, intervals, quadrature_order):
    radius = 3.5

    def levels(a, c, n):
        w = np.linspace(-radius, radius, n + 1)[1:-1]
        hopping = (n / (2 * radius * c))**2
        diagonal = 2 * hopping + 8 * np.pi**2 / (a*a * np.sqrt(5)) * np.cosh(2*w)
        return eigh_tridiagonal(diagonal, np.full(len(w)-1, -hopping),
                                select="i", select_range=(0, 1), eigvals_only=True)

    nodes, weights = roots_legendre(quadrature_order)
    half = (end - start) / 2
    gaps = []
    for s in start + half * (nodes + 1):
        a, c = scales(s)
        coarse, fine = levels(a, c, intervals // 2), levels(a, c, intervals)
        omega = np.sqrt((4 * fine - coarse) / 3)
        gaps.append(omega[1] - omega[0])
    return float(half * (weights @ gaps))


def section(row, part):
    return {key: values[part] for key, values in row.items()}


def observe(tag, initial, archived, lock, profile):
    nodes, steps, samples, grid = (63, 80, 21, 1024) if profile == "fast" else (95, 320, 41, 2048)
    start, joint = lock["first_window"]
    left, end = lock["second_window"]
    if start != 0 or left != joint or end != 2 * joint:
        raise ValueError("This protocol requires two adjacent equal windows from zero")
    continuous, runs = records(tag, initial, end, nodes, 2 * steps, 2 * samples - 1)
    scales, _ = background(tag, initial["start_time"], np.array([0., joint, end]))
    a, c = scales(joint)
    fresh_start = {"start_time": initial["start_time"] + joint, "a_start": a, "c_start": c}
    fresh, reset_run = records(tag, fresh_start, end - joint, nodes, steps, samples)
    reset = fresh["full"]
    reset["clock"] = [t + joint for t in reset["clock"]]
    phases, legacy_error = {}, 0.
    for probe, row in continuous.items():
        first = section(row, slice(0, samples))
        second = section(row, slice(samples - 1, None))
        phases[probe] = {name: decode(window)["phase_rad"] for name, window in
                         (("first", first), ("second", second), ("both", row))}
        archive = archived[probe]
        stride, rem = divmod(len(archive["clock"]) - 1, samples - 1)
        if rem or stride < 1 or not np.allclose(first["clock"], archive["clock"][::stride], atol=1e-14, rtol=0):
            raise ValueError("Archived first window is not sampled at these stamps")
        for key in ("q0", "q90"):
            legacy_error = max(legacy_error, max(abs(np.asarray(first[key]) - archive[key][::stride])))
    fresh_phase = decode(reset)
    second_full = section(continuous["full"], slice(samples - 1, None))
    return {
        "raw_continuous": continuous, "raw_fresh_full": reset,
        "phases_rad": phases, "fresh_phase_rad": fresh_phase["phase_rad"],
        "second_gap_rad": gap_integral(scales, joint, end, grid, 12),
        "diagnostics": {
            "continuous": runs, "fresh": reset_run, "first_window_signal_error": float(legacy_error),
            "per_window_samples": samples, "per_window_steps": steps, "spatial_nodes": nodes,
            "second_clock_mismatch": float(max(abs(np.array(reset["clock"]) - second_full["clock"]))),
            "second_absolute_time_window": [initial["start_time"] + joint, initial["start_time"] + end],
        },
    }


def run(profile):
    lock = json.loads((HERE / "prediction.json").read_text())
    geometry = read_run(lock["initial_geometry_run"])
    previous = read_run(lock["first_window_signal_run"])
    observed = {tag: observe(tag, geometry["numerics"][tag], previous["raw"][tag], lock, profile)
                for tag in ("A", "B")}
    a, b = observed["A"], observed["B"]
    contrast = {k: a["phases_rad"][k]["second"] - b["phases_rad"][k]["second"] for k in PROBES}
    contrast["fresh_full"] = a["fresh_phase_rad"] - b["fresh_phase_rad"]
    contrast["instantaneous_gap"] = a["second_gap_rad"] - b["second_gap_rad"]
    gap = contrast["instantaneous_gap"]
    targets = lock["predicted_second_window_A_minus_B_rad"]
    tol = lock["absolute_tolerance_rad"]
    errors = {key: contrast[key] - val for key, val in targets.items()}
    residuals = {key: contrast[key] - gap for key in PROBES}
    checks = {
        "upstream_runs_pass": all(geometry["assertions"].values()) and all(previous["assertions"].values()),
        "first_window_matches_archived_rows": all(r["diagnostics"]["first_window_signal_error"] < 2e-7 for r in observed.values()),
        "continuous_phase_addition": all(abs(v["both"] - v["first"] - v["second"]) < 1e-11
                                         for r in observed.values() for v in r["phases_rad"].values()),
        "fresh_control_same_clock": all(r["diagnostics"]["second_clock_mismatch"] < 1e-14 for r in observed.values()),
        "geometry_states_probes_verified": all(max(d.values()) < 1e-8 for r in observed.values()
                                               for d in (r["diagnostics"]["continuous"], r["diagnostics"]["fresh"])),
        "all_five_locked_targets": max(map(abs, errors.values())) < tol,
        "only_omit_12_matches_gap": abs(residuals["omit_12"]) < tol < min(abs(residuals[k]) for k in ("full", "omit_03")),
        "preparations_separated": contrast["fresh_full"] - contrast["full"] > 2 * tol,
        "swapped_preparations_rejected": abs(contrast["fresh_full"] - targets["full"]) > tol and abs(contrast["full"] - targets["fresh_full"]) > tol,
    }
    return {
        "assertions": checks, "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__},
        "observations": observed,
        "q10_input": {"sol_second_window": {
            "producer": "Q-07", "consumer": "Q10", "source_first_window": lock["first_window_signal_run"],
            "window_since_initial_event": lock["second_window"], "second_A_minus_B_rad": contrast,
            "residuals_to_gap_rad": residuals, "fresh_minus_continuous_rad": contrast["fresh_full"] - contrast["full"],
            "errors_against_predeclared_rad": errors, "absolute_tolerance_rad": tol, "physical_readings": None,
        }},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    result = run(parser.parse_args().profile)
    print(json.dumps(result, separators=(",", ":"), allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
