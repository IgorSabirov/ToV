#!/usr/bin/env python3
"""Reproducible descriptive diagnostics for Baker author-integrated Grace series.

The weighted fits and pairwise z-values use quoted marginal errors under an
independence approximation. The Grace files provide no cross-distance or
full/NP covariance matrices; this is not covariance-aware inference.
"""
from __future__ import annotations
import json
import math
import statistics
import sys
from pathlib import Path

TARGET_D_FM = 0.912182
PREVIOUS_D_FM = 0.886605
NEXT_D_FM = 0.949777


def read_grace_series(path: Path, target: str) -> list[tuple[float, float, float]]:
    rows: list[tuple[float, float, float]] = []
    active = False
    found = False
    for line in path.read_text(encoding="latin-1").splitlines():
        if line.startswith("@target "):
            active = line.split()[-1] == target
            found = found or active
            continue
        if not active:
            continue
        if line.strip() == "&":
            active = False
            continue
        parts = line.split()
        if len(parts) != 3:
            continue
        try:
            x, y, dy = map(float, parts)
        except ValueError:
            continue
        if not all(math.isfinite(v) for v in (x, y, dy)) or dy <= 0:
            raise ValueError(f"Invalid Grace row in {path}: {line!r}")
        rows.append((x, y, dy))
    if not found or not rows:
        raise ValueError(f"Grace data set {target} missing or empty in {path}")
    return rows


def row_at(rows: list[tuple[float, float, float]], d: float) -> tuple[float, float, float]:
    hits = [row for row in rows if abs(row[0] - d) < 5e-7]
    if len(hits) != 1:
        raise ValueError(f"Expected one row near d={d}, found {len(hits)}")
    return hits[0]


def weighted_constant_fit(rows: list[tuple[float, float, float]]) -> dict:
    if len(rows) < 2:
        raise ValueError("Need at least two rows")
    weights = [1.0 / err**2 for _, _, err in rows]
    total = sum(weights)
    mean = sum(value * weight for (_, value, _), weight in zip(rows, weights)) / total
    chi2 = sum(((value - mean) / err)**2 for _, value, err in rows)
    return {
        "n": len(rows),
        "weighted_mean_fm": mean,
        "standard_error_if_independent_fm": math.sqrt(1.0 / total),
        "chi2_if_independent": chi2,
        "degrees_of_freedom": len(rows) - 1,
    }


def pair_diagnostic(a: tuple[float, float, float],
                    b: tuple[float, float, float]) -> dict:
    delta = a[1] - b[1]
    combined = math.hypot(a[2], b[2])
    z = delta / combined
    return {
        "delta_a_minus_b": delta,
        "combined_error_if_independent": combined,
        "z_if_independent": z,
        "two_sided_p_if_independent": math.erfc(abs(z) / math.sqrt(2.0)),
    }


def summarize(ancillary_dir: Path) -> dict:
    width = ancillary_dir / "width_from_integral.agr"
    sigma = ancillary_dir / "sqrtstring_from_integral.agr"
    full_w = read_grace_series(width, "G0.S2")
    np_w = read_grace_series(width, "G0.S0")
    full_s = read_grace_series(sigma, "G0.S2")

    target = row_at(full_w, TARGET_D_FM)
    previous = row_at(full_w, PREVIOUS_D_FM)
    next_row = row_at(full_w, NEXT_D_FM)
    np_target = row_at(np_w, TARGET_D_FM)
    all_fit = weighted_constant_fit(full_w)
    without = [r for r in full_w if abs(r[0] - TARGET_D_FM) >= 5e-7]
    loo_fit = weighted_constant_fit(without)
    np_fit = weighted_constant_fit(np_w)

    weight_total = sum(1.0 / r[2]**2 for r in full_w)
    target_weight = 1.0 / target[2]**2
    target_pull = (target[1] - loo_fit["weighted_mean_fm"]) / math.hypot(
        target[2], loo_fit["standard_error_if_independent_fm"]
    )
    target_chi2 = ((target[1] - all_fit["weighted_mean_fm"]) / target[2])**2
    common = set(round(r[0], 6) for r in full_w) & set(round(r[0], 6) for r in np_w)
    full_np = pair_diagnostic(np_target, target)

    sig_prev = row_at(full_s, PREVIOUS_D_FM)
    sig_target = row_at(full_s, TARGET_D_FM)
    sig_next = row_at(full_s, NEXT_D_FM)

    return {
        "scope": "Author-integrated series; descriptive only, not a ToV scientific run.",
        "counts": {"full_width": len(full_w), "np_width": len(np_w), "common_distances": len(common)},
        "full_width": {
            "all_20": all_fit,
            "leave_target_out_19": loo_fit,
            "target": {"d_fm": target[0], "w_fm": target[1], "error_fm": target[2]},
            "target_vs_leave_one_out_pull_if_independent": target_pull,
            "target_chi2_contribution_to_all_fit_if_independent": target_chi2,
            "target_inverse_variance_weight_fraction": target_weight / weight_total,
            "weighted_mean_shift_when_target_added_fm": all_fit["weighted_mean_fm"] - loo_fit["weighted_mean_fm"],
            "shift_in_leave_one_out_fit_standard_errors": (all_fit["weighted_mean_fm"] - loo_fit["weighted_mean_fm"]) / loo_fit["standard_error_if_independent_fm"],
            "median_all_20_fm": statistics.median(r[1] for r in full_w),
            "median_without_target_19_fm": statistics.median(r[1] for r in without),
            "central_values_below_0_25_fm": sum(r[1] < 0.25 for r in full_w),
            "one_sigma_upper_bounds_below_0_30_fm": sum(r[1] + r[2] < 0.30 for r in full_w),
            "previous_vs_target_if_independent": pair_diagnostic(previous, target),
            "next_vs_target_if_independent": pair_diagnostic(next_row, target),
        },
        "np_width": {"all_17": np_fit, "target": {"w_fm": np_target[1], "error_fm": np_target[2]}},
        "full_vs_np_at_target": {
            "full": {"w_fm": target[1], "error_fm": target[2]},
            "np": {"w_fm": np_target[1], "error_fm": np_target[2]},
            "independent_error_diagnostic": full_np,
            "bonferroni_p_if_marginal_p_valid": min(1.0, full_np["two_sided_p_if_independent"] * len(common)),
            "warning": "Not covariance-aware; full and NP outputs may be correlated through the same analysis."
        },
        "sqrt_sigma_eff_neighbor_diagnostic": {
            "previous": {"d_fm": sig_prev[0], "value_GeV": sig_prev[1], "error_GeV": sig_prev[2]},
            "target": {"d_fm": sig_target[0], "value_GeV": sig_target[1], "error_GeV": sig_target[2]},
            "next": {"d_fm": sig_next[0], "value_GeV": sig_next[1], "error_GeV": sig_next[2]},
            "previous_vs_target_if_independent": pair_diagnostic(sig_target, sig_prev),
            "target_vs_next_if_independent": pair_diagnostic(sig_target, sig_next),
            "note": "The last marginal error is 0.000957 GeV, not approximately 0.0003 GeV."
        },
        "fixed_flux_self_similar_check": {
            "squared_width_ratio_previous_over_target": (previous[1] / target[1])**2,
            "sigma_eff_ratio_target_over_previous": (sig_target[1] / sig_prev[1])**2,
            "warning": "Only a sanity check: previous width error is 0.300997 fm, and constancy of integrated I1 is not established."
        },
        "caveats": [
            "The median of 20 is the mean of sorted positions 10 and 11 (zero-based indices 9 and 10), not position 11 alone.",
            "A gap between one-sigma intervals is not itself a z-score.",
            "Distances may share ensembles and systematics; independence is not established.",
            "The Grace files provide no cross-distance or full/NP covariance."
        ]
    }


def main() -> int:
    ancillary = Path(sys.argv[1]) if len(sys.argv) > 1 else (
        Path(__file__).resolve().parents[1] / "ancillary/arxiv-2409.20168v1"
    )
    print(json.dumps(summarize(ancillary), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
