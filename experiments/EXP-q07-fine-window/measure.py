"""Test two near-threshold phase windows with separate numerical refinements."""
import argparse
import json
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
import scipy
from scipy.fft import dst
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "EXP-q07-second-window"))
from check import background, decode, gap_integral, read_run, section
from generate import observable


def continuous(scales, ticks, unit, nodes, max_step, decimals):
    radius = 3.5
    indices = np.arange(1, nodes + 1)
    w = np.diag(-radius + 2 * radius * indices / (nodes + 1))
    sine = dst(np.eye(nodes), type=1, axis=0, norm="ortho")
    kinetic = (sine * (np.pi * indices / (2 * radius))**2) @ sine.T
    potential = np.diag(8 * np.pi**2 / np.sqrt(5) * np.cosh(2 * np.diag(w)))

    def modes(time):
        a, c = scales(time)
        values, basis = eigh(kinetic / c**2 + potential / a**2)
        return np.sqrt(values), basis

    _, initial = modes(0.)
    even, odd = initial[:, 0], initial[:, 1]
    if even @ w @ odd < 0:
        odd = -odd
    states = np.column_stack((even + odd, even + 1j * odd)) / np.sqrt(2)
    raw = {"clock": [], "q0": [], "q90": []}
    norm_error = 0.
    nsteps = 0
    previous = 0
    for tick in ticks:
        span = tick - previous
        if span:
            count = (span + max_step - 1) // max_step
            dt = span / (unit * count)
            for k in range(count):
                frequencies, basis = modes(previous / unit + (k + 0.5) * dt)
                states = basis @ (np.exp(-1j * dt * frequencies)[:, None] * (basis.T @ states))
            nsteps += count
        _, basis = modes(tick / unit)
        probe = observable(w, basis, (1, 2))
        values = np.sum(states.conj() * (probe @ states), axis=0).real
        raw["clock"].append(tick / unit)
        raw["q0"].append(float(np.round(values[0], decimals)))
        raw["q90"].append(float(np.round(values[1], decimals)))
        norm_error = max(norm_error, float(np.max(abs(np.sum(abs(states)**2, axis=0) - 1))))
        previous = tick
    return raw, norm_error, nsteps


def observations(tag, initial, lock, mesh):
    unit, width = lock["clock_ticks_per_unit"], lock["width_ticks"]
    starts = [row["start_tick"] for row in lock["windows"]]
    end = lock["final_tick"]
    ticks = sorted({*range(0, end + 1, unit // 100), end, *starts, *(left + width for left in starts)})
    scales, constraint = background(tag, initial["start_time"], np.array(ticks) / unit)
    a, c = scales(0.)
    scale_error = float(max(abs(a - initial["a_start"]), abs(c - initial["c_start"])))
    n0, n1 = mesh["sine_nodes"]
    h0, h1 = mesh["maximum_step_ticks"]
    signals = {}
    for name, nodes, max_step in (("fine", n1, h1), ("space_control", n0, h1), ("time_control", n1, h0)):
        raw, norm, steps = continuous(scales, ticks, unit, nodes, max_step, lock["quadrature_decimals"])
        windows = []
        for left in starts:
            lo, hi = ticks.index(left), ticks.index(left + width)
            decoded = decode(section(raw, slice(lo, hi + 1)))
            eps = 10.**(-lock["quadrature_decimals"]) / np.sqrt(2)
            z = np.hypot(np.array(raw["q0"])[[lo, hi]], np.array(raw["q90"])[[lo, hi]])
            windows.append({**decoded, "rounding_bound_rad": float(np.arcsin(eps / z).sum())})
        signals[name] = {"raw": raw, "windows": windows, "norm_error": norm, "steps": steps}
    grid0, grid1 = mesh["fd_intervals"]
    order0, order1 = mesh["gauss_orders"]
    gaps = {name: [gap_integral(scales, lo / unit, (lo + width) / unit, grid, order) for lo in starts]
            for name, grid, order in (("fine", grid1, order1), ("space_control", grid0, order1),
                                      ("quadrature_control", grid1, order0))}
    return {"signals": signals, "gaps_rad": gaps, "constraint_error": constraint, "start_scale_error": scale_error}


def run(profile):
    lock = json.loads((HERE / "prediction.json").read_text())
    geometry = read_run(lock["geometry_run"])
    coarse = read_run(lock["coarse_bracket_run"])
    mesh = lock["refinements"][profile]
    obs = {tag: observations(tag, geometry["numerics"][tag], lock, mesh) for tag in ("A", "B")}
    threshold, target = lock["threshold_rad"], lock["resolution_target_rad"]
    rows = []
    for i, expected in enumerate(lock["windows"]):
        def probe(tag, name):
            return obs[tag]["signals"][name]["windows"][i]
        def phase(name):
            return probe("A", name)["phase_rad"] - probe("B", name)["phase_rad"]
        def gap(name):
            return obs["A"]["gaps_rad"][name][i] - obs["B"]["gaps_rad"][name][i]
        contrast, reference = phase("fine"), gap("fine")
        residual = reference - contrast
        budget = {"sine_grid": abs(contrast - phase("space_control")), "time_step": abs(contrast - phase("time_control")),
                  "fd_grid": abs(reference - gap("space_control")), "gauss_order": abs(reference - gap("quadrature_control")),
                  "quadrature_rounding": sum(probe(tag, "fine")["rounding_bound_rad"] for tag in ("A", "B"))}
        total = sum(budget.values())
        left = expected["start_tick"]
        unit = lock["clock_ticks_per_unit"]
        rows.append({"start": left / unit, "end": (left + lock["width_ticks"]) / unit,
                     "probe_contrast_rad": contrast, "gap_contrast_rad": reference, "residual_rad": residual,
                     "prediction_error_rad": residual - expected["residual_rad"], "error_components_rad": budget,
                     "estimated_uncertainty_rad": total, "residual_interval_rad": [residual - total, residual + total],
                     "margin_to_threshold_rad": threshold - abs(residual), "within_threshold": abs(residual) <= threshold})
    arch = coarse["q10_input"]["sol_window_bracket"]
    checks = {
        "registered_inputs_pass": all(geometry["assertions"].values()) and all(coarse["assertions"].values()),
        "nested_in_registered_bracket": arch["threshold_rad"] == threshold and
            arch["tested_start_bracket"][0] < rows[0]["start"] < rows[1]["start"] < arch["tested_start_bracket"][1],
        "continuous_norm_and_geometry": all(max(v["constraint_error"], v["start_scale_error"],
            *(s["norm_error"] for s in v["signals"].values())) < 1e-8 for v in obs.values()),
        "width_and_readable_phase": all(abs(w["elapsed"] - arch["window_width"]) < 1e-14
            and w["samples"] > 2 and w["minimum_signal"] > 0.2 and w["max_abs_increment_rad"] < 0.1
            for v in obs.values() for s in v["signals"].values() for w in s["windows"]),
        "independent_prediction_agrees": all(abs(r["prediction_error_rad"]) < target for r in rows),
        "refinement_and_rounding_resolve_target": all(r["estimated_uncertainty_rad"] < target for r in rows),
        "opposite_signs_with_margin": all(r["within_threshold"] == w["within_threshold"]
            and abs(r["margin_to_threshold_rad"]) > r["estimated_uncertainty_rad"]
            for r, w in zip(rows, lock["windows"], strict=True)),
    }
    result = {"assertions": checks, "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__},
              "mesh": mesh, "observations": obs, "comparisons": rows}
    if all(checks.values()):
        result["q10_input"] = {"sol_fine_window_bracket": {"producer": "Q-07", "consumer": "Q10",
            "source_bracket": lock["coarse_bracket_run"], "tested_start_bracket": [r["start"] for r in rows],
            "window_width": arch["window_width"], "threshold_rad": threshold, "resolution_target_rad": target,
            "windows": rows, "physical_readings": None}}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    result = run(parser.parse_args().profile)
    print(json.dumps(result, allow_nan=False, separators=(",", ":")))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
