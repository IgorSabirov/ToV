#!/usr/bin/env python3
"""Profile-resolved 10% threshold scan for the four-site MFPT model.

The quantum and classical solvers are injected by check.py so this module
uses exactly the implementations already registered in EXP-mfpt-projection-closure.
The primary classical model is the bond-detuning rate
    k_i = 2 J^2 gamma / (gamma^2 + delta_i^2),
with delta = (d1, d2-d1, -d2) and
    T_cl = sum_{i=0}^2 (i+1)/k_i + 4/kappa.

A sink-broadened version is retained as a named sensitivity control, not
substituted for the primary formula.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Callable, Any

import numpy as np
from scipy.optimize import brentq

J_FIXED = 0.25
KAPPA_FIXED = 1.0
GAMMA_MIN = 1.0e-8
GAMMA_MAX = 1.0e5
THRESHOLD_TOLERANCE = 0.10
THETA_START_DEG = 30.0
THETA_END_DEG = 90.0
PROFILE_COUNT = 10


def profile_from_theta(theta_deg: float) -> dict[str, Any]:
    """Return a 4-site profile on a constant bond-detuning-norm arc.

    delta = sqrt(54) * (cos(theta) e1 + sin(theta) e2), where
    e1=(1,-1,0)/sqrt(2), e2=(1,1,-2)/sqrt(6).
    The two endpoints reproduce (d1,d2)=(6,3) and (3,6).
    Every profile has sum(delta)=0 and ||delta||_2^2=54.
    """
    theta = math.radians(float(theta_deg))
    scale = math.sqrt(54.0)
    c, s = math.cos(theta), math.sin(theta)
    delta1 = scale * (c / math.sqrt(2.0) + s / math.sqrt(6.0))
    delta2 = scale * (-c / math.sqrt(2.0) + s / math.sqrt(6.0))
    delta3 = -2.0 * scale * s / math.sqrt(6.0)
    d1 = delta1
    d2 = delta1 + delta2
    ratio = None if abs(delta2) < 1e-12 else delta1 / delta2
    return {
        "theta_deg": float(theta_deg),
        "d1": float(d1),
        "d2": float(d2),
        "onsite_energies": [0.0, float(d1), float(d2), 0.0],
        "bond_detunings": [float(delta1), float(delta2), float(delta3)],
        "delta1_over_delta2": None if ratio is None else float(ratio),
        "bond_detuning_norm_squared": float(delta1 * delta1 + delta2 * delta2 + delta3 * delta3),
    }


def _ratio(
    quantum_solver: Callable[..., float],
    classical_solver: Callable[..., float],
    dets: tuple[float, float],
    gamma: float,
    J: float,
    kappa: float,
) -> float:
    tq = float(quantum_solver(dets, gamma, J, kappa))
    tcl = float(classical_solver(dets, gamma, J, kappa))
    if not (math.isfinite(tq) and math.isfinite(tcl) and tq > 0.0 and tcl > 0.0):
        raise ArithmeticError(f"Non-positive/non-finite MFPT at gamma={gamma}: Tq={tq}, Tcl={tcl}")
    return tq / tcl


def _all_crossings(
    ratio_grid: np.ndarray,
    gamma_grid: np.ndarray,
    level: float,
    ratio_at_log_gamma: Callable[[float], float],
) -> list[float]:
    residual = ratio_grid - level
    indices = np.flatnonzero(residual[:-1] * residual[1:] < 0.0)
    roots: list[float] = []
    for i in indices:
        lo = math.log10(float(gamma_grid[i]))
        hi = math.log10(float(gamma_grid[i + 1]))
        root_log = brentq(
            lambda x: ratio_at_log_gamma(x) - level,
            lo,
            hi,
            xtol=1e-13,
            rtol=1e-14,
        )
        roots.append(float(10.0 ** root_log))
    return roots


def _grid_windows(good: np.ndarray, gamma_grid: np.ndarray) -> list[list[float]]:
    windows: list[list[float]] = []
    start: int | None = None
    for i, ok in enumerate(good):
        if bool(ok) and start is None:
            start = i
        if start is not None and (not bool(ok) or i == len(good) - 1):
            end = i - 1 if not bool(ok) else i
            windows.append([float(gamma_grid[start]), float(gamma_grid[end])])
            start = None
    return windows


def _analyse_model(
    dets: tuple[float, float],
    gamma_grid: np.ndarray,
    ratio_grid: np.ndarray,
    ratio_at_log_gamma: Callable[[float], float],
) -> dict[str, Any]:
    error = np.abs(ratio_grid - 1.0)
    good = error < THRESHOLD_TOLERANCE
    # A persistent-tail threshold is stricter than first entry into the band.
    good_tail = np.logical_and.accumulate(good[::-1])[::-1]
    tail_candidates = np.flatnonzero(good_tail)
    if len(tail_candidates) == 0:
        raise AssertionError("No persistent 10% tail exists on the declared gamma domain")
    tail_index = int(tail_candidates[0])

    crossings_09 = _all_crossings(ratio_grid, gamma_grid, 0.9, ratio_at_log_gamma)
    crossings_11 = _all_crossings(ratio_grid, gamma_grid, 1.1, ratio_at_log_gamma)

    if tail_index == 0:
        threshold = float(gamma_grid[0])
        threshold_boundary = "lower_scan_boundary_already_inside_tolerance"
    else:
        left = float(ratio_grid[tail_index - 1])
        right = float(ratio_grid[tail_index])
        if left < 0.9 <= right:
            candidates = crossings_09
            threshold_boundary = "Tq_over_Tcl_equals_0.9"
        elif left > 1.1 >= right:
            candidates = crossings_11
            threshold_boundary = "Tq_over_Tcl_equals_1.1"
        else:
            raise AssertionError(
                "Persistent-tail entry is not bracketed by a declared 0.9 or 1.1 crossing"
            )
        if not candidates:
            raise AssertionError("Persistent-tail boundary has no refined crossing")
        threshold = min(
            candidates,
            key=lambda x: abs(math.log(x / float(gamma_grid[tail_index]))),
        )

    ratio_at_threshold = float(ratio_at_log_gamma(math.log10(threshold)))
    imax = int(np.argmax(ratio_grid))
    imin = int(np.argmin(ratio_grid))
    return {
        "gamma_thr": float(threshold),
        "gamma_thr_over_J": float(threshold / J_FIXED),
        "threshold_boundary": threshold_boundary,
        "ratio_at_gamma_thr": ratio_at_threshold,
        "threshold_residual": float(abs(ratio_at_threshold - (0.9 if threshold_boundary.endswith("0.9") else 1.1))),
        "grid_tail_entry_gamma": float(gamma_grid[tail_index]),
        "all_grid_points_after_tail_inside_10pct": bool(np.all(good[tail_index:])),
        "max_error_after_tail_on_grid": float(np.max(error[tail_index:])),
        "crossings_of_0p9": crossings_09,
        "crossings_of_1p1": crossings_11,
        "tolerance_windows_on_grid": _grid_windows(good, gamma_grid),
        "ratio_at_gamma_0p01": float(
            ratio_at_log_gamma(math.log10(1.0e-2))
        ),
        "ratio_min_on_grid": float(ratio_grid[imin]),
        "gamma_at_ratio_min": float(gamma_grid[imin]),
        "ratio_max_on_grid": float(ratio_grid[imax]),
        "gamma_at_ratio_max": float(gamma_grid[imax]),
        "ratio_at_gamma_max": float(ratio_grid[-1]),
        "scan_points": int(len(gamma_grid)),
        "scan_gamma_min": float(gamma_grid[0]),
        "scan_gamma_max": float(gamma_grid[-1]),
    }


def run_classical_threshold_scan(
    quantum_solver: Callable[..., float],
    bond_classical_solver: Callable[..., float],
    sink_broadened_solver: Callable[..., float],
    profile: str = "deep",
) -> dict[str, Any]:
    """Scan ten controlled profiles; root-refine every 10% band boundary."""
    if profile not in {"fast", "deep"}:
        raise ValueError("profile must be 'fast' or 'deep'")
    scan_points = 1001 if profile == "fast" else 4001
    gamma_grid = np.logspace(math.log10(GAMMA_MIN), math.log10(GAMMA_MAX), scan_points)
    theta_grid = np.linspace(THETA_START_DEG, THETA_END_DEG, PROFILE_COUNT)
    rows: list[dict[str, Any]] = []

    for profile_index, theta_deg in enumerate(theta_grid, start=1):
        p = profile_from_theta(float(theta_deg))
        dets = (p["d1"], p["d2"])

        # Quantum MFPT is solved once per gamma; both classical variants
        # share this exact same quantum result.
        tq_grid = np.asarray(
            [quantum_solver(dets, float(g), J_FIXED, KAPPA_FIXED) for g in gamma_grid],
            dtype=float,
        )
        tcl_bond_grid = np.asarray(
            [bond_classical_solver(dets, float(g), J_FIXED, KAPPA_FIXED) for g in gamma_grid],
            dtype=float,
        )
        tcl_sink_grid = np.asarray(
            [sink_broadened_solver(dets, float(g), J_FIXED, KAPPA_FIXED) for g in gamma_grid],
            dtype=float,
        )
        ratio_bond = tq_grid / tcl_bond_grid
        ratio_sink = tq_grid / tcl_sink_grid

        def bond_ratio_at_log(log_gamma: float) -> float:
            return _ratio(
                quantum_solver, bond_classical_solver, dets,
                10.0 ** log_gamma, J_FIXED, KAPPA_FIXED,
            )

        def sink_ratio_at_log(log_gamma: float) -> float:
            return _ratio(
                quantum_solver, sink_broadened_solver, dets,
                10.0 ** log_gamma, J_FIXED, KAPPA_FIXED,
            )

        bond = _analyse_model(dets, gamma_grid, ratio_bond, bond_ratio_at_log)
        sink = _analyse_model(dets, gamma_grid, ratio_sink, sink_ratio_at_log)
        rows.append({
            "profile_index": profile_index,
            **p,
            "Tq_gamma_0p01": float(
                quantum_solver(dets, 1.0e-2, J_FIXED, KAPPA_FIXED)
            ),
            "Tcl_bond_gamma_0p01": float(
                bond_classical_solver(dets, 1.0e-2, J_FIXED, KAPPA_FIXED)
            ),
            "Tq_over_Tcl_bond_gamma_0p01": bond["ratio_at_gamma_0p01"],
            "gamma_thr_bond": bond["gamma_thr"],
            "gamma_thr_bond_over_J": bond["gamma_thr_over_J"],
            "bond_max_ratio_on_grid": bond["ratio_max_on_grid"],
            "bond_gamma_at_max_ratio": bond["gamma_at_ratio_max"],
            "bond_crossings_0p9": len(bond["crossings_of_0p9"]),
            "bond_crossings_1p1": len(bond["crossings_of_1p1"]),
            "bond_tolerance_windows": len(bond["tolerance_windows_on_grid"]),
            "bond_max_error_after_threshold": bond["max_error_after_tail_on_grid"],
            "Tcl_sink_broadened_gamma_0p01": float(
                sink_broadened_solver(dets, 1.0e-2, J_FIXED, KAPPA_FIXED)
            ),
            "Tq_over_Tcl_sink_broadened_gamma_0p01": sink["ratio_at_gamma_0p01"],
            "gamma_thr_sink_broadened": sink["gamma_thr"],
            "gamma_thr_sink_broadened_over_J": sink["gamma_thr_over_J"],
            "sink_crossings_0p9": len(sink["crossings_of_0p9"]),
            "sink_crossings_1p1": len(sink["crossings_of_1p1"]),
            "sink_tolerance_windows": len(sink["tolerance_windows_on_grid"]),
            "bond_threshold_residual": bond["threshold_residual"],
            "sink_threshold_residual": sink["threshold_residual"],
            "bond_grid_tail_pass": bond["all_grid_points_after_tail_inside_10pct"],
            "sink_grid_tail_pass": sink["all_grid_points_after_tail_inside_10pct"],
        })

    # Scale covariance: if every energy/rate is multiplied by c, gamma_thr
    # must multiply by c while the dimensionless Tq/Tcl curve is unchanged.
    scale = 2.0
    scale_profile = profile_from_theta(THETA_END_DEG)
    dets = (scale_profile["d1"], scale_profile["d2"])
    gamma_probe = rows[-1]["gamma_thr_bond"]
    ratio_unscaled = _ratio(
        quantum_solver, bond_classical_solver, dets,
        gamma_probe, J_FIXED, KAPPA_FIXED,
    )
    ratio_scaled = _ratio(
        quantum_solver, bond_classical_solver,
        (scale * dets[0], scale * dets[1]),
        scale * gamma_probe, scale * J_FIXED, scale * KAPPA_FIXED,
    )

    bond_thresholds = [r["gamma_thr_bond"] for r in rows]
    sink_thresholds = [r["gamma_thr_sink_broadened"] for r in rows]
    threshold_spread = max(bond_thresholds) / min(bond_thresholds)
    endpoint_abs_detunings_30 = sorted(abs(x) for x in rows[0]["bond_detunings"])
    endpoint_abs_detunings_90 = sorted(abs(x) for x in rows[-1]["bond_detunings"])
    endpoint_abs_multiset_match = bool(np.allclose(
        endpoint_abs_detunings_30, endpoint_abs_detunings_90,
        rtol=0.0, atol=1e-11
    ))
    endpoint_threshold_ratio = (
        max(rows[0]["gamma_thr_bond"], rows[-1]["gamma_thr_bond"])
        / min(rows[0]["gamma_thr_bond"], rows[-1]["gamma_thr_bond"])
    )
    assertions = {
        "exact_anchor_profiles_reproduced": (
            abs(rows[0]["d1"] - 6.0) < 1e-12
            and abs(rows[0]["d2"] - 3.0) < 1e-12
            and abs(rows[-1]["d1"] - 3.0) < 1e-12
            and abs(rows[-1]["d2"] - 6.0) < 1e-12
        ),
        "ten_profiles_share_constant_bond_detuning_norm": max(
            abs(r["bond_detuning_norm_squared"] - 54.0) for r in rows
        ) < 1e-11,
        "gamma_0p01_anchor_ratios_reproduced": (
            abs(rows[-1]["Tq_over_Tcl_bond_gamma_0p01"] - 0.17222190326851283) < 2e-8
            and abs(rows[0]["Tq_over_Tcl_bond_gamma_0p01"] - 0.5891950900011932) < 2e-8
        ),
        "all_profiles_have_one_persistent_10pct_window": all(
            r["bond_crossings_0p9"] == 1
            and r["bond_crossings_1p1"] == 0
            and r["bond_tolerance_windows"] == 1
            and r["bond_grid_tail_pass"]
            for r in rows
        ),
        "bond_threshold_root_residuals_below_1e_9": max(
            r["bond_threshold_residual"] for r in rows
        ) < 1e-9,
        "threshold_changes_across_equal_norm_profiles": (
            threshold_spread > 2.4
            and max(bond_thresholds) - min(bond_thresholds) > 1.0
        ),
        "endpoint_profiles_have_same_sorted_absolute_bond_detunings": (
            endpoint_abs_multiset_match
            and max(abs(a - b) for a, b in zip(endpoint_abs_detunings_30, [3.0, 3.0, 6.0])) < 1e-11
        ),
        "threshold_differs_for_same_absolute_detuning_multiset": (
            endpoint_abs_multiset_match and endpoint_threshold_ratio > 2.4
        ),
        "sink_broadening_is_separately_reported": (
            all(math.isfinite(x) and x > 0.0 for x in sink_thresholds)
            and max(sink_thresholds) / min(sink_thresholds) > 5.0
            and all(r["sink_grid_tail_pass"] for r in rows)
        ),
        "dimensionless_scale_covariance": abs(ratio_scaled / ratio_unscaled - 1.0) < 2e-8,
        "high_gamma_ratio_returns_to_unity": max(
            abs(r["bond_max_ratio_on_grid"] - 1.0) for r in rows
        ) < 0.03 and max(
            abs(
                _ratio(
                    quantum_solver,
                    bond_classical_solver,
                    (r["d1"], r["d2"]),
                    GAMMA_MAX,
                    J_FIXED,
                    KAPPA_FIXED,
                ) - 1.0
            )
            for r in rows
        ) < 1e-3,
    }

    return {
        "audit": "classical-intermediate-threshold-v1",
        "primary_model": {
            "rate": "k_i = 2 J^2 gamma / (gamma^2 + delta_i^2)",
            "bond_detunings": "delta=(d1,d2-d1,-d2)",
            "mfpt": "T_cl=sum_{i=0}^2 (i+1)/k_i + 4/kappa",
            "quantum_observable": "T_q=Tr[(-L)^(-1)|0><0|], full four-site transient Lindblad MFPT",
            "error": "abs(T_q/T_cl - 1)",
            "tolerance": THRESHOLD_TOLERANCE,
            "threshold": "inf{gamma: error(gamma')<0.1 for every gamma'>=gamma on the declared domain}",
        },
        "sensitivity_model": {
            "rate": "k_i=2 J^2 Gamma_i/(Gamma_i^2+delta_i^2)",
            "widths": "Gamma=(gamma,gamma,gamma+kappa/2)",
            "interpretation": "pairwise sink-broadened approximation; separate sensitivity control, not the primary model",
        },
        "profile_design": {
            "count": PROFILE_COUNT,
            "theta_degrees": [float(x) for x in theta_grid],
            "parameterization": "delta=sqrt(54)*(cos(theta)*e1+sin(theta)*e2), e1=(1,-1,0)/sqrt(2), e2=(1,1,-2)/sqrt(6)",
            "constraints": "sum(delta_i)=0 and sum(delta_i^2)=54 for every profile",
            "anchor_theta_30": "(d1,d2)=(6,3), delta1/delta2=-2",
            "anchor_theta_90": "(d1,d2)=(3,6), delta1/delta2=1",
            "J": J_FIXED,
            "kappa": KAPPA_FIXED,
        },
        "scan": {
            "gamma_min": GAMMA_MIN,
            "gamma_max": GAMMA_MAX,
            "points_per_profile": scan_points,
            "grid": "logarithmic",
            "root_refinement": "Brent in log10(gamma), separately for the 0.9 and 1.1 boundaries",
            "persistent_tail_test": "all sampled points from the tail entry to gamma_max remain within 10%",
            "domain_note": "Threshold persistence is established on the declared finite scan interval, with the high-gamma approach to unity checked at gamma_max; not a theorem for arbitrary gamma or profiles.",
        },
        "profiles": rows,
        "summary": {
            "bond_gamma_thr_min": float(min(bond_thresholds)),
            "bond_gamma_thr_max": float(max(bond_thresholds)),
            "bond_gamma_thr_max_over_min": float(threshold_spread),
            "sink_broadened_gamma_thr_min": float(min(sink_thresholds)),
            "sink_broadened_gamma_thr_max": float(max(sink_thresholds)),
            "sink_broadened_gamma_thr_max_over_min": float(max(sink_thresholds) / min(sink_thresholds)),
            "threshold_is_profile_independent": False,
        },
        "assertions": assertions,
    }


REFERENCE_FIELDS = (
    "profile_index",
    "theta_deg",
    "d1",
    "d2",
    "delta1",
    "delta2",
    "delta3",
    "delta1_over_delta2",
    "bond_detuning_norm_squared",
    "Tq_gamma_0p01",
    "Tcl_bond_gamma_0p01",
    "Tq_over_Tcl_bond_gamma_0p01",
    "gamma_thr_bond",
    "gamma_thr_bond_over_J",
    "Tcl_sink_broadened_gamma_0p01",
    "Tq_over_Tcl_sink_broadened_gamma_0p01",
    "gamma_thr_sink_broadened",
    "gamma_thr_sink_broadened_over_J",
)


def reference_payload(result: dict[str, Any]) -> dict[str, Any]:
    """Compact stable dataset committed beside the executable audit."""
    profiles = []
    for row in result["profiles"]:
        delta = row["bond_detunings"]
        reduced = {
            "profile_index": row["profile_index"],
            "theta_deg": row["theta_deg"],
            "d1": row["d1"],
            "d2": row["d2"],
            "delta1": delta[0],
            "delta2": delta[1],
            "delta3": delta[2],
        }
        for key in REFERENCE_FIELDS:
            if key not in reduced:
                reduced[key] = row[key]
        profiles.append(reduced)
    return {
        "audit": result["audit"],
        "primary_model": result["primary_model"],
        "sensitivity_model": result["sensitivity_model"],
        "profile_design": result["profile_design"],
        "scan": result["scan"],
        "summary": result["summary"],
        "profiles": profiles,
    }


def validate_reference_files(
    result: dict[str, Any],
    json_path: Path,
    csv_path: Path,
) -> bool:
    """Check the committed JSON/CSV data against a fresh solver execution.

    The scan density may differ between fast and deep profiles; continuous
    Brent-refined thresholds and anchor values must nevertheless agree.
    """
    try:
        expected = json.loads(json_path.read_text(encoding="utf-8"))
        actual = reference_payload(result)
        if expected.get("audit") != actual["audit"]:
            return False
        if len(expected.get("profiles", [])) != PROFILE_COUNT:
            return False
        if len(actual["profiles"]) != PROFILE_COUNT:
            return False
        if expected.get("primary_model") != actual["primary_model"]:
            return False
        if expected.get("sensitivity_model") != actual["sensitivity_model"]:
            return False
        for key in ("count", "J", "kappa", "constraints", "anchor_theta_30", "anchor_theta_90"):
            if expected["profile_design"].get(key) != actual["profile_design"].get(key):
                return False
        for key in ("gamma_min", "gamma_max", "grid", "root_refinement"):
            if expected["scan"].get(key) != actual["scan"].get(key):
                return False

        def same_number(a: Any, b: Any) -> bool:
            if a is None or b is None:
                return a is b
            try:
                return math.isclose(float(a), float(b), rel_tol=2e-8, abs_tol=2e-10)
            except (TypeError, ValueError):
                return a == b

        for key in actual["summary"]:
            if not same_number(expected["summary"].get(key), actual["summary"].get(key)):
                return False
        for expected_row, actual_row in zip(expected["profiles"], actual["profiles"]):
            for key in REFERENCE_FIELDS:
                if not same_number(expected_row.get(key), actual_row.get(key)):
                    return False

        with csv_path.open("r", newline="", encoding="utf-8") as handle:
            csv_rows = list(csv.DictReader(handle))
        if len(csv_rows) != PROFILE_COUNT:
            return False
        for csv_row, expected_row in zip(csv_rows, expected["profiles"]):
            for key in REFERENCE_FIELDS:
                if not same_number(csv_row.get(key), expected_row.get(key)):
                    return False
        return True
    except (OSError, ValueError, KeyError, TypeError):
        return False


def write_outputs(result: dict[str, Any], json_path: Path, csv_path: Path) -> None:
    payload = reference_payload(result)
    json_path.parent.mkdir(parents=True, exist_ok=True)
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    rows = payload["profiles"]
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(REFERENCE_FIELDS))
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", type=Path, default=Path(__file__).with_name("CLASSICAL_THRESHOLD_SCAN.json"))
    parser.add_argument("--csv", type=Path, default=Path(__file__).with_name("CLASSICAL_THRESHOLD_SCAN.csv"))
    args = parser.parse_args()

    # Import at CLI time to keep the scan module independently importable
    # from check.py (which injects the already-defined solver functions).
    from check import mfpt, classical_mfpt, classical_mfpt_sink_broadened

    result = run_classical_threshold_scan(
        quantum_solver=lambda dets, gamma, J, kappa: mfpt(dets, gamma, J, kappa)[0],
        bond_classical_solver=lambda dets, gamma, J, kappa: classical_mfpt(dets, gamma, J, kappa, mode="bond"),
        sink_broadened_solver=lambda dets, gamma, J, kappa: classical_mfpt_sink_broadened(dets, gamma, J, kappa),
        profile="deep",
    )
    write_outputs(result, args.json, args.csv)
    print(json.dumps({
        "audit": result["audit"],
        "json": str(args.json),
        "csv": str(args.csv),
        "assertions": result["assertions"],
        "summary": result["summary"],
    }, ensure_ascii=False, indent=2))
    return 0 if all(result["assertions"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
