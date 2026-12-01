"""Two overlapping clock windows from one continuous trajectory per preparation."""
import argparse
import json
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "EXP-q07-second-window"))
from check import PROBES, background, decode, gap_integral, read_run, records, section


def clock_index(clock, time):
    matches = np.flatnonzero(np.isclose(clock, time, rtol=0, atol=1e-14))
    if len(matches) != 1:
        raise ValueError(f"Clock does not have a unique stamp at {time}")
    return int(matches[0])


def observe(tag, initial, previous, lock, profile):
    unit, width = lock["start_tick_unit"], lock["window_width_ticks"]
    starts = [w["start_tick"] for w in lock["windows"]]
    ticks = max(starts) + width
    duration = ticks * unit
    nodes, steps, samples, fd_grid = (63, 184, 47, 1024) if profile == "fast" else (95, 736, 93, 2048)
    raw, diagnostics = records(tag, initial, duration, nodes, steps, samples)
    clock = np.asarray(raw["full"]["clock"])
    scales, _ = background(tag, initial["start_time"], clock)
    prefix_error = 0.
    for key in PROBES:
        archive = previous["raw_continuous"][key]
        times = archive["clock"]
        for i, t in enumerate(clock[:clock_index(clock, times[-1]) + 1]):
            j = clock_index(times, t)
            prefix_error = max(prefix_error, *(abs(raw[key][q][i] - archive[q][j]) for q in ("q0", "q90")))
    windows = []
    for k in starts:
        lo, hi = k * unit, (k + width) * unit
        indices = [clock_index(clock, lo), clock_index(clock, hi)]
        cut = slice(indices[0], indices[1] + 1)
        phases = {key: decode(section(row, cut)) for key, row in raw.items()}
        windows.append({"start_tick": k, "indices_inclusive": indices, "readings": phases,
                        "gap_integral_rad": gap_integral(scales, lo, hi, fd_grid, 12)})
    return {"windows": windows, "raw": raw, "dynamics": diagnostics, "prefix_error": prefix_error,
            "spatial_nodes": nodes, "propagation_steps": steps, "fd_grid": fd_grid}


def compare(profile):
    lock = json.loads((HERE / "prediction.json").read_text())
    geo, prior = (read_run(lock[key]) for key in ("source_geometry", "source_two_windows"))
    data = {tag: observe(tag, geo["numerics"][tag], prior["observations"][tag], lock, profile)
            for tag in ("A", "B")}
    threshold = lock["threshold_rad"]
    tol = lock["prediction_comparison_tolerance_rad"]
    rows, errors = [], []
    for target, a, b in zip(lock["windows"], data["A"]["windows"], data["B"]["windows"], strict=True):
        if not target["start_tick"] == a["start_tick"] == b["start_tick"]:
            raise ValueError("Window tags differ")
        contrast = {key: a["readings"][key]["phase_rad"] - b["readings"][key]["phase_rad"] for key in PROBES}
        gap = a["gap_integral_rad"] - b["gap_integral_rad"]
        residual = gap - contrast["omit_12"]
        observed = {"omit_12_contrast_rad": contrast["omit_12"], "gap_contrast_rad": gap,
                    "signed_gap_minus_probe_rad": residual}
        errors.append({key: value - target[key] for key, value in observed.items()})
        tick = target["start_tick"]
        rows.append({"start": tick * lock["start_tick_unit"],
                     "end": (tick + lock["window_width_ticks"]) * lock["start_tick_unit"],
                     **observed, "margin_to_threshold_rad": threshold - abs(residual),
                     "within_threshold": abs(residual) <= threshold, "controls_A_minus_B_rad": {
                         key: contrast[key] for key in ("full", "omit_03")}})
    checks = {
        "upstream_runs_pass": all(geo["assertions"].values()) and all(prior["assertions"].values()),
        "prefix_matches_published_run": max(r["prefix_error"] for r in data.values()) < 2e-7,
        "matched_geometry_norm_and_probe": all(max(r["dynamics"].values()) < 1e-8 for r in data.values()),
        "window_width_preserved": all(abs(v["elapsed"] - lock["window_width_ticks"] * lock["start_tick_unit"]) < 1e-14
                                      for r in data.values() for win in r["windows"] for v in win["readings"].values()),
        "all_locked_values_reproduced": all(max(map(abs, r.values())) < tol for r in errors),
        "opposite_threshold_outcomes": [r["within_threshold"] for r in rows] == [True, False] == [r["within_threshold"] for r in lock["windows"]],
        "endpoint_margins_resolve_classification": min(abs(r["margin_to_threshold_rad"]) for r in rows) > tol,
        "swapping_window_predictions_rejected": all(abs(r["signed_gap_minus_probe_rad"] - target["signed_gap_minus_probe_rad"]) > tol
                                                   for r, target in zip(rows, reversed(lock["windows"]), strict=True)),
    }
    return {"assertions": checks, "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__},
            "observations": data, "errors_against_locked_predictions_rad": errors,
            "q10_input": {"sol_window_bracket": {"producer": "Q-07", "consumer": "Q10",
                "source_two_windows": lock["source_two_windows"], "same_continuous_history": True,
                "threshold_rad": threshold, "window_width": lock["window_width_ticks"] * lock["start_tick_unit"],
                "tested_start_bracket": [r["start"] for r in rows], "windows": rows,
                "physical_readings": None}}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    result = compare(parser.parse_args().profile)
    print(json.dumps(result, separators=(",", ":"), allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
