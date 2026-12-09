"""Chebyshev cell bounds for the derivative of a sliding phase window."""
import argparse
import json
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import scipy
from scipy.fft import dct

from model import Orbit, disk_bounds

HERE = Path(__file__).resolve().parent


def read_run(run):
    return json.loads((HERE.parents[1] / "results" / run / "stdout.txt").read_text())


def band(orbits, left, right, count, lock):
    degree, rho, radius = (lock[k] for k in ("degree", "ellipse", "radius"))
    edges = np.linspace(left, right, count + 1)
    x = np.cos(np.pi * np.arange(degree + 1) / degree)
    max_half = max(np.diff(edges)) / 2
    if max_half * (rho + 1/rho) / 2 >= radius / 2:
        raise ValueError("Interpolation ellipse exceeds derivative disk")
    node_pad = lock["node_allowance"]
    differences = np.zeros(3)
    guard_max = np.zeros(2)
    tails_max = np.zeros(3)
    bound_rows = []
    previous = None
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        mid = (lo + hi) / 2
        values = []
        for i, xi in enumerate(x):
            t = mid + (hi - lo) * xi / 2
            # Cosine order visits the right endpoint first and the left endpoint last.
            if i == degree and previous is not None:
                fine, control = previous
            else:
                fine, control = (orb.sample(t) for orb in orbits)
            if i == 0:
                new_right = fine, control
            if i == degree // 2:
                majorant, guards = disk_bounds(orbits[0], mid, fine[1], radius)
            differences = np.maximum(differences, abs(fine[0] - control[0]))
            values.append(fine[0])
        previous = new_right
        guard_max = np.maximum(guard_max, guards)
        tail = 4 * majorant * rho**(-degree) / (rho - 1)
        tails_max = np.maximum(tails_max, tail)
        coeff = dct(values, type=1, axis=0) / degree
        coeff[[0, -1]] /= 2
        # Nodal perturbations are magnified by at most 2n+1 (DCT-I coefficients).
        variation = np.sum(abs(coeff[1:]), axis=0) + tail + (2*degree + 1)*node_pad + 1e-12
        g, z, zd = coeff[0]
        dg, dz, dzd = variation
        amp = abs(z) - dz
        if amp <= 0:
            raise ArithmeticError("Unresolved phase denominator")
        rate = float(g.real - (zd/z).imag)
        drift = dg + (dzd + abs(zd/z)*dz) / amp
        bound_rows.append((rate, drift, amp, (abs(zd)+dzd)/amp))
    return np.array(bound_rows), differences, tails_max, guard_max


def endpoint_read(orbit, start, width):
    clock = np.linspace(start, start + width, 101)
    readings = [orbit.sample(t) for t in clock]
    z = np.array([row[0][1] for row in readings])
    dphase = np.sum(np.angle(z[1:] * z[:-1].conj()))
    return float((readings[-1][2] - readings[0][2]) - dphase)


def run(profile, export=None):
    lock = json.loads((HERE / "prediction.json").read_text())
    config = lock["profiles"][profile]
    geo, prior = (read_run(lock[k]) for k in ("source_geometry", "source_bracket"))
    source = prior["q10_input"]["sol_fine_window_bracket"]
    width, cells = lock["width"], config["cells"]
    left, right = lock["start_interval"]
    starts = [left, *source["tested_start_bracket"], right]
    intervals = [(left, right, cells), (left + width, right + width, cells),
                 (right, left + width, 600)]
    signed_rate = np.zeros(cells)
    rate_spread = np.zeros(cells)
    amplitude = np.full(cells, np.inf)
    max_grid, max_tail, max_guard = np.zeros(3), np.zeros(3), np.zeros(2)
    sampled_slopes, residuals = np.zeros(2), np.zeros(4)
    min_amp, max_phase_speed, center_error = 1., 0., 0.
    for tag, sign in (("A", 1), ("B", -1)):
        origin = geo["numerics"][tag]["start_time"]
        coarse, fine = config["nodes"]
        high_tol = 4e-13 if profile == "deep" else 2e-12
        orbits = [Orbit(tag, origin, fine, high_tol), Orbit(tag, origin, coarse, 20 * high_tol)]
        for j, (lo, hi, count) in enumerate(intervals):
            rows, grid, tail, guard = band(orbits, lo, hi, count, lock)
            max_grid, max_tail, max_guard = (np.maximum(a, b) for a, b in
                zip((max_grid, max_tail, max_guard), (grid, tail, guard), strict=True))
            min_amp = min(min_amp, float(min(rows[:, 2])))
            max_phase_speed = max(max_phase_speed, float(max(rows[:, 3])))
            if j < 2:
                direction = sign * (2*j-1)
                signed_rate += direction * rows[:, 0]
                rate_spread += rows[:, 1]
                amplitude = np.minimum(amplitude, rows[:, 2])
                for k, t in enumerate((lo, hi)):
                    (g,z,zd), _, _ = orbits[0].sample(t)
                    sampled_slopes[k] += direction * (g.real - (zd/z).imag)
            centers = origin + lo + (np.arange(count) + 0.5) * (hi - lo) / count
            center_error = max(center_error, float(np.max(abs(orbits[0].geometry(centers) - orbits[1].geometry(centers)))))
        residuals += sign * np.array([endpoint_read(orbits[0], s, width) for s in starts])

    low, high = signed_rate - rate_spread, signed_rate + rate_spread
    if export:
        edges = np.linspace(left, right, cells + 1)
        np.savetxt(export, np.column_stack((edges[:-1], edges[1:], low, high, amplitude)), delimiter=",",
                   header="start,end,slope_lower_rad,slope_upper_rad,endpoint_amplitude_lower", comments="")
    worst = int(np.argmin(low))
    lower = float(low[worst])
    expected = np.array(lock["forecast_endpoint_slopes_urad"])
    known = np.array([win["residual_rad"] for win in source["windows"]])
    threshold = lock["threshold_rad"]
    checks = {
        "producer_inputs_pass": all(geo["assertions"].values()) and all(prior["assertions"].values()),
        "node_refinement_within_allowance": bool(np.max(max_grid) < lock["node_allowance"] and center_error < 1e-8),
        "analytic_disk_guards_hold": bool(max_guard[0] < .10 and max_guard[1] < 1),
        "nonzero_signal_whole_path_and_unambiguous_phase": bool(min_amp > 0 and max_phase_speed*width/100 < np.pi/2),
        "two_locked_endpoint_slopes": bool(np.max(abs(sampled_slopes*1e6 - expected)) < lock["endpoint_tolerance_urad"]),
        "positive_lower_slope_in_every_cell": bool(lower > 0),
        "positive_start_and_fine_bracket_reproduced": bool(source["threshold_rad"] == threshold and source["window_width"] == width
            and 0 < residuals[0] < threshold and residuals[1] < threshold < residuals[2]
            and np.max(abs(residuals[1:3]-known)) < 3e-10),
    }
    edges = np.linspace(left, right, cells + 1)
    result = {"assertions": checks, "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__},
              "profile": profile, "sine_nodes_control_and_final": config["nodes"], "start_cells": cells,
              "bridge_cells": intervals[-1][2], "sampled_endpoint_slopes_urad": (sampled_slopes*1e6).tolist(),
              "derivative_lower_rad": lower, "derivative_upper_rad": float(max(high)),
              "worst_cell": edges[worst:worst+2].tolist(), "amplitude_lower_whole_path": min_amp,
              "phase_speed_upper": max_phase_speed, "cell_analytic_remainders_gap_z_zprime": max_tail.tolist(),
              "max_refinement_changes_gap_z_zprime": max_grid.tolist(), "background_refinement_change": center_error,
              "max_complex_background_displacement_and_resolvent_factor": max_guard.tolist(),
              "window_starts": starts, "residuals_rad": residuals.tolist(),
              "lower_slopes_by_start_cell_urad_rounded_down": np.floor(low*1e6).astype(int).tolist()}
    if all(checks.values()):
        result["q10_input"] = {"sol_window_monotonicity": {"producer": "Q-07", "consumer": "Q10",
            "source_bracket": lock["source_bracket"], "interval": [left,right], "start_bracket": starts[1:3],
            "threshold_rad": threshold, "slope_lower_rad": lower, "signal_amplitude_lower": min_amp,
            "unique_crossing_in_finite_model_under_numerical_allowance": True, "node_allowance": lock["node_allowance"],
            "rigorous_node_error_certificate": False, "infinite_operator_uniqueness_established": False,
            "physical_readings": None}}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    parser.add_argument("--export-cells", type=Path)
    args = parser.parse_args()
    result = run(args.profile, args.export_cells)
    print(json.dumps(result, allow_nan=False, separators=(",", ":")))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
