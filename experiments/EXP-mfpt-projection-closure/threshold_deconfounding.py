#!/usr/bin/env python3
"""Deconfounding and persistent-tail audit for the four-site MFPT threshold.

This module reuses the full Lindblad solver and the same persistent-band
threshold classifier as classical_threshold_scan.py. It does not implement a
second quantum generator.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any, Callable

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from classical_threshold_scan import (
    GAMMA_MAX,
    GAMMA_MIN,
    J_FIXED,
    THRESHOLD_TOLERANCE,
    _analyse_model,
    _ratio,
)

PROFILE_CASES = (
    ("fixed_d2_6", "fixed_sink_detuning_6", 1.0, 6.0),
    ("fixed_d2_6", "fixed_sink_detuning_6", 2.0, 6.0),
    ("fixed_d2_6", "fixed_sink_detuning_6", 3.0, 6.0),
    ("fixed_d2_6", "fixed_sink_detuning_6", 4.0, 6.0),
    ("fixed_d2_6", "fixed_sink_detuning_6", 5.0, 6.0),
    ("fixed_d2_6", "fixed_sink_detuning_6", 5.5, 6.0),
    ("fixed_d2_3", "fixed_sink_detuning_3", 1.0, 3.0),
    ("fixed_d2_3", "fixed_sink_detuning_3", 2.0, 3.0),
    ("fixed_d2_3", "fixed_sink_detuning_3", 3.0, 3.0),
    ("fixed_d2_3", "fixed_sink_detuning_3", 4.0, 3.0),
    ("fixed_d2_3", "fixed_sink_detuning_3", 6.0, 3.0),
    ("permutation_336", "same_abs_multiset_3_3_6", 6.0, 3.0),
    ("permutation_336", "same_abs_multiset_3_3_6", 3.0, -3.0),
    ("permutation_336", "same_abs_multiset_3_3_6", 3.0, 6.0),
    ("symmetric_sink_scale", "symmetric_d1_D2", 1.0, 2.0),
    ("symmetric_sink_scale", "symmetric_d1_D2", 1.5, 3.0),
    ("symmetric_sink_scale", "symmetric_d1_D2", 2.0, 4.0),
    ("symmetric_sink_scale", "symmetric_d1_D2", 2.5, 5.0),
    ("symmetric_sink_scale", "symmetric_d1_D2", 3.0, 6.0),
    ("symmetric_sink_scale", "symmetric_d1_D2", 4.0, 8.0),
)

KAPPA_VALUES = (0.01, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 6.0, 6.5, 7.0, 8.0, 16.0, 32.0, 64.0)
J0 = J_FIXED
D3_FIXED = 6.0


def _bond_data(d1: float, d2: float) -> dict[str, Any]:
    delta = (float(d1), float(d2 - d1), float(-d2))
    return {
        "d1": float(d1),
        "d2": float(d2),
        "delta": [float(x) for x in delta],
        "sorted_abs_delta": sorted(float(abs(x)) for x in delta),
        "abs_delta3": float(abs(delta[2])),
        "delta_norm_squared": float(sum(x * x for x in delta)),
        "weighted_W": float(sum((i + 1) * x * x for i, x in enumerate(delta))),
    }


def _profile_threshold(
    dets: tuple[float, float],
    kappa: float,
    quantum_solver: Callable[..., float],
    classical_solver: Callable[..., float],
    scan_points: int,
) -> dict[str, Any]:
    grid = np.logspace(math.log10(GAMMA_MIN), math.log10(GAMMA_MAX), scan_points)
    tq = np.asarray(
        [quantum_solver(dets, float(g), J0, kappa) for g in grid], dtype=float
    )
    tc = np.asarray(
        [classical_solver(dets, float(g), J0, kappa) for g in grid], dtype=float
    )
    if not (np.all(np.isfinite(tq)) and np.all(np.isfinite(tc))):
        raise ArithmeticError(f"Non-finite MFPT scan for detunings={dets}, kappa={kappa}")
    ratios = tq / tc

    def ratio_at_log(log_gamma: float) -> float:
        return _ratio(
            quantum_solver, classical_solver, dets, 10.0 ** log_gamma, J0, kappa
        )

    analysis = _analyse_model(dets, grid, ratios, ratio_at_log)
    return {
        "gamma_thr": float(analysis["gamma_thr"]),
        "threshold_boundary": analysis["threshold_boundary"],
        "ratio_at_gamma_thr": float(analysis["ratio_at_gamma_thr"]),
        "threshold_residual": float(analysis["threshold_residual"]),
        "crossings_0p9": [float(x) for x in analysis["crossings_of_0p9"]],
        "crossings_1p1": [float(x) for x in analysis["crossings_of_1p1"]],
        "ratio_at_gamma_0p01": float(ratio_at_log(-2.0)),
        "ratio_max_on_grid": float(np.max(ratios)),
        "gamma_at_ratio_max_on_grid": float(grid[int(np.argmax(ratios))]),
        "grid_tail_entry_gamma": float(analysis["grid_tail_entry_gamma"]),
        "all_grid_points_after_tail_inside_10pct": bool(
            analysis["all_grid_points_after_tail_inside_10pct"]
        ),
        "max_error_after_tail_on_grid": float(analysis["max_error_after_tail_on_grid"]),
        "scan_points": int(scan_points),
    }


def _gamma0(D: float, kappa: float) -> float:
    """Positive root where the last-bond sink/no-sink rate ratio is 1.1."""
    a = kappa / 2.0
    coefficients = (
        0.1,
        1.2 * a,
        1.1 * a * a + 0.1 * D * D,
        -a * D * D,
    )
    roots = np.roots(coefficients)
    positive = [
        float(root.real)
        for root in roots
        if abs(float(root.imag)) < 1e-9 and float(root.real) > 0.0
    ]
    if len(positive) != 1:
        raise ArithmeticError(f"Expected one positive gamma0 root, got {roots!r}")
    return positive[0]


def _gpred(
    dets: tuple[float, float],
    kappa: float,
    sink_classical_solver: Callable[..., float],
) -> float:
    """Last-bond-only correction prediction from the sink-broadened model."""
    d3 = abs(float(dets[1]))
    a = kappa / 2.0

    def reciprocal_last_rate(gamma: float, broadened: bool) -> float:
        width = gamma + (a if broadened else 0.0)
        rate = 2.0 * J0 * J0 * width / (width * width + d3 * d3)
        return 1.0 / rate

    def residual(log_gamma: float) -> float:
        gamma = 10.0 ** log_gamma
        delta_last = 3.0 * (
            reciprocal_last_rate(gamma, False)
            - reciprocal_last_rate(gamma, True)
        )
        t_sink = sink_classical_solver(dets, gamma, J0, kappa)
        return delta_last / t_sink - 1.0 / 9.0

    return float(10.0 ** brentq(residual, -8.0, 3.0, xtol=1e-13, rtol=1e-14))


def _peak_ratio(
    kappa: float,
    quantum_solver: Callable[..., float],
    classical_solver: Callable[..., float],
) -> tuple[float, float]:
    """Global-on-grid peak, locally Brent-refined in log10(gamma)."""
    z_grid = np.linspace(-8.0, 5.0, 1001)
    values = np.asarray(
        [
            _ratio(
                quantum_solver,
                classical_solver,
                (3.0, 6.0),
                10.0 ** float(z),
                J0,
                kappa,
            )
            for z in z_grid
        ],
        dtype=float,
    )
    index = int(np.argmax(values))
    left = float(z_grid[max(0, index - 1)])
    right = float(z_grid[min(len(z_grid) - 1, index + 1)])
    optimum = minimize_scalar(
        lambda z: -_ratio(
            quantum_solver,
            classical_solver,
            (3.0, 6.0),
            10.0 ** float(z),
            J0,
            kappa,
        ),
        bounds=(left, right),
        method="bounded",
        options={"xatol": 1e-12},
    )
    return float(-optimum.fun), float(10.0 ** optimum.x)


def _near(a: float, b: float, rel: float = 2e-8, abs_tol: float = 2e-10) -> bool:
    return math.isclose(float(a), float(b), rel_tol=rel, abs_tol=abs_tol)


def run_threshold_deconfounding(
    quantum_solver: Callable[..., float],
    classical_solver: Callable[..., float],
    sink_classical_solver: Callable[..., float],
    profile: str = "deep",
) -> dict[str, Any]:
    if profile not in {"fast", "deep"}:
        raise ValueError("profile must be 'fast' or 'deep'")
    scan_points = 1001 if profile == "fast" else 4001

    cache: dict[tuple[float, float, float], dict[str, Any]] = {}
    profile_rows: list[dict[str, Any]] = []
    for case_id, group, d1, d2 in PROFILE_CASES:
        key = (float(d1), float(d2), 1.0)
        if key not in cache:
            cache[key] = _profile_threshold(
                (float(d1), float(d2)),
                1.0,
                quantum_solver,
                classical_solver,
                scan_points,
            )
        geometry = _bond_data(d1, d2)
        values = cache[key]
        profile_rows.append({
            "case_id": case_id,
            "group": group,
            **geometry,
            "gamma_thr": values["gamma_thr"],
            "threshold_boundary": values["threshold_boundary"],
            "ratio_at_gamma_thr": values["ratio_at_gamma_thr"],
            "threshold_residual": values["threshold_residual"],
            "crossings_0p9": values["crossings_0p9"],
            "crossings_1p1": values["crossings_1p1"],
            "ratio_at_gamma_0p01": values["ratio_at_gamma_0p01"],
            "all_grid_points_after_tail_inside_10pct": values[
                "all_grid_points_after_tail_inside_10pct"
            ],
            "max_error_after_tail_on_grid": values["max_error_after_tail_on_grid"],
            "scan_points": scan_points,
        })

    kappa_rows: list[dict[str, Any]] = []
    for kappa in KAPPA_VALUES:
        dets = (3.0, 6.0)
        values = _profile_threshold(
            dets, kappa, quantum_solver, classical_solver, scan_points
        )
        gamma0 = _gamma0(D3_FIXED, kappa)
        gpred = _gpred(dets, kappa, sink_classical_solver)
        gamma_thr = values["gamma_thr"]
        tq_at_thr = quantum_solver(dets, gamma_thr, J0, kappa)
        tsink_at_thr = sink_classical_solver(dets, gamma_thr, J0, kappa)
        gamma_asymptote = float(3.0 * kappa / (4.0 * J0 * J0))
        tq_high = quantum_solver(dets, 1.0e5, J0, kappa)
        tc_high = classical_solver(dets, 1.0e5, J0, kappa)
        ts_high = sink_classical_solver(dets, 1.0e5, J0, kappa)
        kappa_rows.append({
            "kappa": float(kappa),
            "gamma_thr": gamma_thr,
            "threshold_boundary": values["threshold_boundary"],
            "crossings_0p9": values["crossings_0p9"],
            "crossings_1p1": values["crossings_1p1"],
            "ratio_at_gamma_thr": values["ratio_at_gamma_thr"],
            "gamma0_single_bond": gamma0,
            "gpred_sink_correction": gpred,
            "gamma_thr_over_gamma0": float(gamma_thr / gamma0),
            "gamma_thr_over_gpred": float(gamma_thr / gpred),
            "gamma_thr_over_kappa": float(gamma_thr / kappa),
            "ratio_peak_on_grid": values["ratio_max_on_grid"],
            "gamma_at_ratio_peak_on_grid": values["gamma_at_ratio_max_on_grid"],
            "relative_q_vs_sink_at_threshold": float(1.0 - tq_at_thr / tsink_at_thr),
            "high_gamma_Tq_minus_Tcl": float(tq_high - tc_high),
            "high_gamma_Tq_minus_Tsink": float(tq_high - ts_high),
            "high_gamma_Tq_minus_Tcl_prediction": gamma_asymptote,
            "high_gamma_limit_relative_residual": float(
                abs((tq_high - tc_high) / gamma_asymptote - 1.0)
            ),
            "scan_points": scan_points,
        })

    def peak_residual(kappa: float) -> float:
        peak, _ = _peak_ratio(kappa, quantum_solver, classical_solver)
        return peak - 1.1

    kappa_critical = float(
        brentq(peak_residual, 6.5, 7.0, xtol=1e-10, rtol=1e-12)
    )
    critical_peak, critical_gamma = _peak_ratio(
        kappa_critical, quantum_solver, classical_solver
    )

    # Matched controls: same sink detuning and same unordered |delta| set,
    # with the two source-side bonds interchanged.
    by_dets = {
        (round(row["d1"], 10), round(row["d2"], 10)): row
        for row in profile_rows
    }
    matched_pairs = []
    for first, second in (
        ((1.0, 6.0), (5.0, 6.0)),
        ((2.0, 6.0), (4.0, 6.0)),
        ((1.0, 3.0), (2.0, 3.0)),
    ):
        a = by_dets[first]
        b = by_dets[second]
        matched_pairs.append({
            "profiles": [list(first), list(second)],
            "same_abs_delta3": _near(a["abs_delta3"], b["abs_delta3"], abs_tol=1e-12),
            "same_sorted_abs_detunings": all(
                _near(x, y, abs_tol=1e-12)
                for x, y in zip(a["sorted_abs_delta"], b["sorted_abs_delta"])
            ),
            "thresholds": [a["gamma_thr"], b["gamma_thr"]],
            "threshold_ratio_max_over_min": float(
                max(a["gamma_thr"], b["gamma_thr"])
                / min(a["gamma_thr"], b["gamma_thr"])
            ),
        })

    permutation_rows = [
        row for row in profile_rows
        if row["group"] == "same_abs_multiset_3_3_6"
    ]
    permutation_common_set = all(
        all(
            _near(x, y, abs_tol=1e-11)
            for x, y in zip(
                permutation_rows[0]["sorted_abs_delta"],
                row["sorted_abs_delta"],
            )
        )
        for row in permutation_rows[1:]
    )
    same_sink_pair = [row for row in permutation_rows if _near(row["abs_delta3"], 3.0)]
    same_sink_permutation_ratio = (
        max(row["gamma_thr"] for row in same_sink_pair)
        / min(row["gamma_thr"] for row in same_sink_pair)
    )

    symmetric_rows = [
        row for row in profile_rows if row["group"] == "symmetric_d1_D2"
    ]
    symmetric_monotone = all(
        symmetric_rows[i]["gamma_thr"] < symmetric_rows[i + 1]["gamma_thr"]
        for i in range(len(symmetric_rows) - 1)
    )

    kappa_by_value = {row["kappa"]: row for row in kappa_rows}
    high_kappa_row = kappa_by_value[64.0]
    low_kappa_gamma0 = _gamma0(D3_FIXED, 0.01)
    high_kappa_gamma0 = _gamma0(D3_FIXED, 1024.0)
    high_kappa_gamma0_asymptote = 20.0 * D3_FIXED * D3_FIXED / (11.0 * 1024.0)

    assertions = {
        "fixed_sink_detuning_6_is_preserved": all(
            _near(row["abs_delta3"], 6.0, abs_tol=1e-12)
            for row in profile_rows if row["group"] == "fixed_sink_detuning_6"
        ),
        "fixed_sink_detuning_3_is_preserved": all(
            _near(row["abs_delta3"], 3.0, abs_tol=1e-12)
            for row in profile_rows if row["group"] == "fixed_sink_detuning_3"
        ),
        "matched_source_side_swaps_keep_sink_and_abs_multiset": all(
            pair["same_abs_delta3"] and pair["same_sorted_abs_detunings"]
            for pair in matched_pairs
        ),
        "matched_source_side_swaps_change_threshold": all(
            pair["threshold_ratio_max_over_min"] > 1.005
            for pair in matched_pairs
        ),
        "336_permutations_share_same_abs_multiset": permutation_common_set,
        "336_bond0_vs_bond1_move_changes_threshold_at_fixed_sink_detuning": (
            same_sink_permutation_ratio > 1.10
        ),
        "336_full_position_permutation_threshold_spread": (
            max(row["gamma_thr"] for row in permutation_rows)
            / min(row["gamma_thr"] for row in permutation_rows) > 2.7
        ),
        "symmetric_sink_detuning_scale_is_monotone": symmetric_monotone,
        "all_profile_scans_have_a_persistent_10pct_tail": all(
            row["all_grid_points_after_tail_inside_10pct"]
            and row["threshold_residual"] < 1e-9
            for row in profile_rows
        ),
        "kappa_7_and_above_select_last_1p1_crossing": all(
            row["threshold_boundary"] == "Tq_over_Tcl_equals_1.1"
            and len(row["crossings_1p1"]) == 2
            and _near(row["gamma_thr"], row["crossings_1p1"][-1], rel=1e-8)
            and row["gamma_thr"] > row["crossings_0p9"][0]
            for row in kappa_rows if row["kappa"] >= 7.0
        ),
        "kappa_up_to_6p5_has_no_upper_band_exit": all(
            row["threshold_boundary"] == "Tq_over_Tcl_equals_0.9"
            and len(row["crossings_1p1"]) == 0
            for row in kappa_rows if row["kappa"] <= 6.5
        ),
        "upper_band_tangency_kappa_reproduced": (
            abs(kappa_critical - 6.72033128) < 2e-6
            and abs(critical_peak - 1.1) < 1e-9
            and abs(critical_gamma - 10.0770620) < 2e-4
        ),
        "high_kappa_persistent_threshold_approaches_2p5_kappa": (
            abs(high_kappa_row["gamma_thr_over_kappa"] - 2.5) < 0.01
        ),
        "gamma0_small_kappa_asymptote_5kappa": (
            abs(low_kappa_gamma0 / (5.0 * 0.01) - 1.0) < 1e-3
        ),
        "gamma0_large_kappa_asymptote_20D2_over_11kappa": (
            abs(high_kappa_gamma0 / high_kappa_gamma0_asymptote - 1.0) < 1e-3
        ),
        "strong_dephasing_plus_sink_residual_matches_3kappa_over_4J2": (
            max(row["high_gamma_limit_relative_residual"] for row in kappa_rows) < 1e-6
        ),
        "strong_dephasing_sink_broadened_residual_vanishes": (
            max(abs(row["high_gamma_Tq_minus_Tsink"]) for row in kappa_rows) < 2e-5
        ),
    }

    return {
        "audit": "mfpt-classical-threshold-deconfounding-v1",
        "definitions": {
            "observable": "Tq=Tr[(-L)^(-1)|0><0|], full four-site transient Lindblad MFPT",
            "primary_classical": "delta=(d1,d2-d1,-d2); k_i=2J^2 gamma/(gamma^2+delta_i^2); Tcl=sum((i+1)/k_i)+4/kappa",
            "error": "abs(Tq/Tcl-1)",
            "threshold": "inf{gamma: abs(Tq/Tcl-1)<0.1 for every later gamma on [1e-8,1e5]}",
            "persistent_boundary": "last crossing of either 0.9 or 1.1, selected by the all-later-points condition",
            "weighted_W": "sum_{i=0}^2 (i+1)*delta_i^2; a positional diagnostic, not the Euclidean detuning norm",
        },
        "fixed_parameters": {"J": J0, "profile_kappa": 1.0, "kappa_scan_profile": [3.0, 6.0]},
        "scan": {
            "gamma_min": GAMMA_MIN,
            "gamma_max": GAMMA_MAX,
            "grid": "logarithmic",
            "points_per_profile": scan_points,
            "root_refinement": "Brent in log10(gamma) at 0.9 and 1.1 boundaries",
            "persistence": "all sampled points from threshold entry through gamma_max satisfy strict 10% tolerance",
            "finite_domain_warning": "Numerically established on the declared finite gamma interval; not a continuum theorem.",
        },
        "profile_cases": profile_rows,
        "matched_source_side_swaps": matched_pairs,
        "permutation_336_summary": {
            "all_share_sorted_abs_detunings_3_3_6": permutation_common_set,
            "same_abs_delta3_pair_threshold_ratio": float(same_sink_permutation_ratio),
            "all_position_threshold_ratio": float(
                max(row["gamma_thr"] for row in permutation_rows)
                / min(row["gamma_thr"] for row in permutation_rows)
            ),
        },
        "kappa_scan": kappa_rows,
        "upper_band_tangency": {
            "kappa_critical": kappa_critical,
            "gamma_at_peak": critical_gamma,
            "peak_ratio": critical_peak,
            "interpretation": "At this parameter the finite-domain profile ratio first touches 1.1; above it two upper-band crossings appear and the persistent threshold switches to the later 1.1 crossing.",
            "domain": [GAMMA_MIN, GAMMA_MAX],
        },
        "asymptotic_laws": {
            "single_bond_gamma0": {
                "equation": "0.1*g^3+1.2*a*g^2+(1.1*a^2+0.1*D^2)*g-a*D^2=0, a=kappa/2",
                "small_kappa": "gamma0 ~ 5*kappa",
                "large_kappa": "gamma0 ~ 20*D^2/(11*kappa)",
                "meaning": "local 10% rate-width correction on the sink bond only; not the full-MFPT persistent threshold",
            },
            "full_mfpt_high_gamma": {
                "Tq_minus_Tcl_limit": "3*kappa/(4*J^2)",
                "Tcl_leading": "3*gamma/J^2",
                "relative_error": "Tq/Tcl-1 ~ kappa/(4*gamma)",
                "persistent_upper_boundary": "gamma_thr ~ 2.5*kappa",
            },
        },
        "assertions": assertions,
    }


def _stable_payload(result: dict[str, Any]) -> dict[str, Any]:
    """Drop grid-node-only diagnostics; retain root-refined reproducible values."""
    profile_fields = (
        "case_id", "group", "d1", "d2", "delta", "sorted_abs_delta",
        "abs_delta3", "delta_norm_squared", "weighted_W", "gamma_thr",
        "threshold_boundary", "ratio_at_gamma_thr", "threshold_residual",
        "crossings_0p9", "crossings_1p1", "ratio_at_gamma_0p01",
    )
    kappa_fields = (
        "kappa", "gamma_thr", "threshold_boundary", "crossings_0p9",
        "crossings_1p1", "ratio_at_gamma_thr", "gamma0_single_bond",
        "gpred_sink_correction", "gamma_thr_over_gamma0",
        "gamma_thr_over_gpred", "gamma_thr_over_kappa",
        "relative_q_vs_sink_at_threshold", "high_gamma_Tq_minus_Tcl",
        "high_gamma_Tq_minus_Tsink", "high_gamma_Tq_minus_Tcl_prediction",
        "high_gamma_limit_relative_residual",
    )
    return {
        "audit": result["audit"],
        "definitions": result["definitions"],
        "fixed_parameters": result["fixed_parameters"],
        "profile_cases": [
            {key: row[key] for key in profile_fields}
            for row in result["profile_cases"]
        ],
        "matched_source_side_swaps": result["matched_source_side_swaps"],
        "permutation_336_summary": result["permutation_336_summary"],
        "kappa_scan": [
            {key: row[key] for key in kappa_fields}
            for row in result["kappa_scan"]
        ],
        "upper_band_tangency": result["upper_band_tangency"],
        "asymptotic_laws": result["asymptotic_laws"],
    }


def validate_reference_files(
    result: dict[str, Any],
    json_path: Path,
    csv_path: Path,
    kappa_csv_path: Path,
) -> bool:
    try:
        expected = json.loads(json_path.read_text(encoding="utf-8"))
        actual = _stable_payload(result)

        def compare(a: Any, b: Any) -> bool:
            if isinstance(a, dict) and isinstance(b, dict):
                return set(a) == set(b) and all(compare(a[k], b[k]) for k in a)
            if isinstance(a, list) and isinstance(b, list):
                return len(a) == len(b) and all(compare(x, y) for x, y in zip(a, b))
            if isinstance(a, (int, float)) and not isinstance(a, bool):
                return _near(float(a), float(b), rel=3e-8, abs_tol=3e-10)
            return a == b

        if not compare(expected, actual):
            return False

        with csv_path.open("r", newline="", encoding="utf-8") as handle:
            profile_csv = list(csv.DictReader(handle))
        with kappa_csv_path.open("r", newline="", encoding="utf-8") as handle:
            kappa_csv = list(csv.DictReader(handle))
        if len(profile_csv) != len(actual["profile_cases"]):
            return False
        if len(kappa_csv) != len(actual["kappa_scan"]):
            return False

        for csv_row, json_row in zip(profile_csv, actual["profile_cases"]):
            for key in ("case_id", "group", "threshold_boundary"):
                if csv_row[key] != str(json_row[key]):
                    return False
            for key in ("d1", "d2", "abs_delta3", "delta_norm_squared",
                        "weighted_W", "gamma_thr", "ratio_at_gamma_thr",
                        "threshold_residual", "ratio_at_gamma_0p01"):
                if not _near(float(csv_row[key]), float(json_row[key])):
                    return False

        for csv_row, json_row in zip(kappa_csv, actual["kappa_scan"]):
            for key in ("threshold_boundary",):
                if csv_row[key] != str(json_row[key]):
                    return False
            for key in ("kappa", "gamma_thr", "gamma0_single_bond",
                        "gpred_sink_correction", "gamma_thr_over_gamma0",
                        "gamma_thr_over_gpred", "gamma_thr_over_kappa",
                        "ratio_at_gamma_thr", "relative_q_vs_sink_at_threshold",
                        "high_gamma_Tq_minus_Tcl", "high_gamma_Tq_minus_Tsink",
                        "high_gamma_Tq_minus_Tcl_prediction"):
                if not _near(float(csv_row[key]), float(json_row[key])):
                    return False
        return True
    except (OSError, ValueError, TypeError, KeyError):
        return False


PROFILE_CSV_FIELDS = (
    "case_id", "group", "d1", "d2", "delta1", "delta2", "delta3",
    "abs_delta3", "sorted_abs_1", "sorted_abs_2", "sorted_abs_3",
    "delta_norm_squared", "weighted_W", "gamma_thr", "threshold_boundary",
    "ratio_at_gamma_thr", "threshold_residual", "crossings_0p9",
    "crossings_1p1", "ratio_at_gamma_0p01",
)
KAPPA_CSV_FIELDS = (
    "kappa", "gamma_thr", "threshold_boundary", "crossings_0p9",
    "crossings_1p1", "gamma0_single_bond", "gpred_sink_correction",
    "gamma_thr_over_gamma0", "gamma_thr_over_gpred", "gamma_thr_over_kappa",
    "ratio_at_gamma_thr", "ratio_peak_on_grid", "gamma_at_ratio_peak_on_grid",
    "relative_q_vs_sink_at_threshold", "high_gamma_Tq_minus_Tcl",
    "high_gamma_Tq_minus_Tsink", "high_gamma_Tq_minus_Tcl_prediction",
    "high_gamma_limit_relative_residual",
)


def write_reference_files(
    result: dict[str, Any],
    json_path: Path,
    csv_path: Path,
    kappa_csv_path: Path,
) -> None:
    payload = _stable_payload(result)
    json_path.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=PROFILE_CSV_FIELDS)
        writer.writeheader()
        for row in result["profile_cases"]:
            delta = row["delta"]
            sorted_abs = row["sorted_abs_delta"]
            writer.writerow({
                "case_id": row["case_id"],
                "group": row["group"],
                "d1": row["d1"],
                "d2": row["d2"],
                "delta1": delta[0],
                "delta2": delta[1],
                "delta3": delta[2],
                "abs_delta3": row["abs_delta3"],
                "sorted_abs_1": sorted_abs[0],
                "sorted_abs_2": sorted_abs[1],
                "sorted_abs_3": sorted_abs[2],
                "delta_norm_squared": row["delta_norm_squared"],
                "weighted_W": row["weighted_W"],
                "gamma_thr": row["gamma_thr"],
                "threshold_boundary": row["threshold_boundary"],
                "ratio_at_gamma_thr": row["ratio_at_gamma_thr"],
                "threshold_residual": row["threshold_residual"],
                "crossings_0p9": json.dumps(row["crossings_0p9"]),
                "crossings_1p1": json.dumps(row["crossings_1p1"]),
                "ratio_at_gamma_0p01": row["ratio_at_gamma_0p01"],
            })
    with kappa_csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=KAPPA_CSV_FIELDS)
        writer.writeheader()
        for row in result["kappa_scan"]:
            writer.writerow({
                key: json.dumps(row[key]) if key in {"crossings_0p9", "crossings_1p1"}
                else row[key]
                for key in KAPPA_CSV_FIELDS
            })
