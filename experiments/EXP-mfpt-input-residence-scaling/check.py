#!/usr/bin/env python3
"""N-scaling falsifier for the two-level source-residence asymmetry law.

Run from repository root:
    python experiments/EXP-mfpt-input-residence-scaling/check.py --profile deep

The N=4 profiles reproduce the parent EXP exactly:
    energies = [0, 3, 6, 0] and [0, 6, 3, 0]
with source at site 0 and an absorbing sink at site N-1.
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import time
from typing import Any

import numpy as np
from gamma0_exact import run_audit as run_gamma0_exact_audit

J_FIXED = 0.25
DELTA_36 = (3.0, 6.0)
DELTA_63 = (6.0, 3.0)
PROFILE_FAMILIES = ("alternating", "linear_ramp")


def build_liouvillian(energies: list[float], gamma: float, J: float, kappa: float) -> np.ndarray:
    """Transient Lindblad generator, column-major vectorization."""
    eps = np.asarray(energies, dtype=float)
    n = int(eps.size)
    if n < 2 or gamma < 0 or J <= 0 or kappa <= 0:
        raise ValueError("Require N >= 2, gamma >= 0, J > 0, kappa > 0")
    H = np.diag(eps).astype(complex)
    for i in range(n - 1):
        H[i, i + 1] = H[i + 1, i] = J
    identity = np.eye(n)
    L = -1j * (np.kron(identity, H) - np.kron(H.T, identity))
    for i in range(n):
        P = np.zeros((n, n))
        P[i, i] = 1.0
        L += gamma * (
            np.kron(P.T, P)
            - 0.5 * np.kron(identity, P)
            - 0.5 * np.kron(P.T, identity)
        )
    sink = np.zeros((n, n))
    sink[-1, -1] = 1.0
    L -= 0.5 * kappa * (np.kron(identity, sink) + np.kron(sink.T, identity))
    return L


def exact_residence(energies: list[float], gamma: float, J: float, kappa: float) -> dict[str, float]:
    """Integrated source population, total MFPT and numerical receipts."""
    n = len(energies)
    L = build_liouvillian(energies, gamma, J, kappa)
    rhs = np.zeros(n * n, dtype=complex)
    rhs[0] = 1.0
    A = -L
    xvec = np.linalg.solve(A, rhs)
    residual = float(np.linalg.norm(A @ xvec - rhs, ord=np.inf))
    backward = residual / (
        np.linalg.norm(A, ord=np.inf) * np.linalg.norm(xvec, ord=np.inf)
        + np.linalg.norm(rhs, ord=np.inf)
    )
    rho = xvec.reshape((n, n), order="F")
    hermitian = 0.5 * (rho + rho.conj().T)
    pops = np.real(np.diag(rho))
    min_eig = float(np.linalg.eigvalsh(hermitian).min())
    return {
        "tau_source": float(pops[0]),
        "mfpt_total": float(np.trace(rho).real),
        "site_populations": [float(x) for x in pops],
        "absorption_probability": float(kappa * pops[-1]),
        "linear_residual_inf": residual,
        "relative_backward_error": float(backward),
        "minimum_integrated_density_eigenvalue": min_eig,
        "relative_psd_violation": max(0.0, -min_eig) / max(float(np.linalg.norm(hermitian, 2)), 1.0),
    }


def two_level_tau_source(delta: float, gamma: float, J: float, kappa: float) -> float:
    """Exact N=2 source residence for detuning delta and sink loss kappa.

    With a = gamma + kappa/2:
        tau_source = 1/kappa + (delta**2 + a**2)/(2*a*J**2).
    The 1/kappa term is part of the integrated source population in this
    coherent two-site model; the total MFPT is one further 1/kappa larger.
    """
    a = gamma + 0.5 * kappa
    return 1.0 / kappa + (delta * delta + a * a) / (2.0 * a * J * J)


def make_energies(n: int, deltas: tuple[float, float], family: str) -> list[float]:
    """Declared N-extension; N=4 exactly matches the parent experiment."""
    if n == 2:
        return [0.0, float(deltas[0])]
    m = n - 2
    if family == "alternating":
        internal = [float(deltas[i % 2]) for i in range(m)]
    elif family == "linear_ramp":
        internal = (
            [float(deltas[0])] if m == 1
            else np.linspace(deltas[0], deltas[1], m).astype(float).tolist()
        )
    else:
        raise ValueError(f"Unknown profile family: {family}")
    return [0.0, *internal, 0.0]


def parameter_grid(profile: str) -> tuple[list[float], list[float]]:
    if profile == "fast":
        return (
            sorted(set(np.logspace(-6, 1, 9).astype(float).tolist() + [1e-2])),
            np.logspace(-2, 2, 9).astype(float).tolist(),
        )
    if profile == "deep":
        return (
            np.logspace(-8, 2, 61).astype(float).tolist(),
            np.logspace(-2, 2, 25).astype(float).tolist(),
        )
    raise ValueError("profile must be fast or deep")


def relative_error(approx: float, exact: float) -> float:
    return abs(approx / exact - 1.0) if exact != 0 else math.inf


def summarise_family(rows: list[dict[str, Any]], family: str, n: int,
                     gammas: list[float], kappas: list[float]) -> dict[str, Any]:
    selected = [r for r in rows if r["family"] == family and r["N"] == n]
    passed = [r for r in selected if r["ratio_error"] < 0.10]
    strict = [
        r for r in selected
        if r["tau_source_profile_error_36"] < 0.10
        and r["tau_source_profile_error_63"] < 0.10
    ]
    by_kappa = []
    for kappa in kappas:
        line = sorted(
            [r for r in selected if abs(r["kappa"] - kappa) <= 1e-14 * max(1.0, kappa)],
            key=lambda r: r["gamma"],
        )
        valid_tail = next(
            (row["gamma"] for i, row in enumerate(line)
             if all(x["ratio_error"] < 0.10 for x in line[i:])),
            None,
        )
        by_kappa.append({
            "kappa": float(kappa),
            "grid_fraction_ratio_below_10pct": sum(r["ratio_error"] < 0.10 for r in line) / len(line),
            "grid_fraction_both_absolute_tau_estimates_below_10pct": sum(
                r["tau_source_profile_error_36"] < 0.10
                and r["tau_source_profile_error_63"] < 0.10 for r in line
            ) / len(line),
            "first_gamma_from_which_all_higher_grid_points_pass": (
                float(valid_tail) if valid_tail is not None else None
            ),
        })
    errors = [r["ratio_error"] for r in selected]
    return {
        "family": family,
        "N": n,
        "grid_points": len(selected),
        "grid_cells_ratio_below_10pct": len(passed),
        "grid_fraction_ratio_below_10pct": len(passed) / len(selected),
        "grid_cells_both_absolute_tau_below_10pct": len(strict),
        "grid_fraction_both_absolute_tau_below_10pct": len(strict) / len(selected),
        "median_ratio_error": float(np.median(errors)),
        "max_ratio_error": float(max(errors)),
        "median_max_absolute_tau_error": float(np.median([
            max(r["tau_source_profile_error_36"], r["tau_source_profile_error_63"])
            for r in selected
        ])),
        "kappa_slices": by_kappa,
    }


def run(profile: str) -> dict[str, Any]:
    started = time.perf_counter()
    gammas, kappas = parameter_grid(profile)
    rows: list[dict[str, Any]] = []
    max_residual = max_backward = max_absorption = max_psd = max_n2_error = 0.0
    anchor: dict[str, Any] = {}
    for family in PROFILE_FAMILIES:
        for n in range(2, 9):
            for gamma in gammas:
                for kappa in kappas:
                    r36 = exact_residence(make_energies(n, DELTA_36, family), gamma, J_FIXED, kappa)
                    r63 = exact_residence(make_energies(n, DELTA_63, family), gamma, J_FIXED, kappa)
                    t2_36 = two_level_tau_source(3.0, gamma, J_FIXED, kappa)
                    t2_63 = two_level_tau_source(6.0, gamma, J_FIXED, kappa)
                    exact_ratio = r63["tau_source"] / r36["tau_source"]
                    two_ratio = t2_63 / t2_36
                    ratio_error = relative_error(two_ratio, exact_ratio)
                    rows.append({
                        "family": family, "N": n, "gamma": float(gamma), "kappa": float(kappa),
                        "tau_source_36_exact": r36["tau_source"],
                        "tau_source_63_exact": r63["tau_source"],
                        "tau_source_36_two_level": t2_36,
                        "tau_source_63_two_level": t2_63,
                        "ratio_exact_63_over_36": exact_ratio,
                        "ratio_two_level_63_over_36": two_ratio,
                        "ratio_error": ratio_error,
                        "tau_source_profile_error_36": relative_error(t2_36, r36["tau_source"]),
                        "tau_source_profile_error_63": relative_error(t2_63, r63["tau_source"]),
                        "mfpt_total_36_exact": r36["mfpt_total"],
                        "mfpt_total_63_exact": r63["mfpt_total"],
                        "absorption_probability_error_max": max(
                            abs(r36["absorption_probability"] - 1.0),
                            abs(r63["absorption_probability"] - 1.0),
                        ),
                        "linear_residual_inf_max": max(r36["linear_residual_inf"], r63["linear_residual_inf"]),
                        "relative_backward_error_max": max(
                            r36["relative_backward_error"], r63["relative_backward_error"]
                        ),
                        "min_integrated_density_eigenvalue": min(
                            r36["minimum_integrated_density_eigenvalue"],
                            r63["minimum_integrated_density_eigenvalue"],
                        ),
                    })
                    max_residual = max(max_residual, r36["linear_residual_inf"], r63["linear_residual_inf"])
                    max_backward = max(max_backward, r36["relative_backward_error"], r63["relative_backward_error"])
                    max_absorption = max(
                        max_absorption,
                        abs(r36["absorption_probability"] - 1.0),
                        abs(r63["absorption_probability"] - 1.0),
                    )
                    max_psd = max(max_psd, r36["relative_psd_violation"], r63["relative_psd_violation"])
                    if n == 2:
                        max_n2_error = max(
                            max_n2_error,
                            relative_error(t2_36, r36["tau_source"]),
                            relative_error(t2_63, r63["tau_source"]),
                        )
                    if n == 4 and abs(gamma - 0.01) < 1e-14 and abs(kappa - 1.0) < 1e-14:
                        anchor[family] = {
                            "tau_source_36": r36["tau_source"],
                            "tau_source_63": r63["tau_source"],
                            "delta_tau_source": r63["tau_source"] - r36["tau_source"],
                            "ratio_source_63_over_36": exact_ratio,
                            "mfpt_36": r36["mfpt_total"], "mfpt_63": r63["mfpt_total"],
                            "delta_mfpt": r63["mfpt_total"] - r36["mfpt_total"],
                            "site_populations_36": r36["site_populations"],
                            "site_populations_63": r63["site_populations"],
                            "site_population_differences": [b-a for a,b in zip(r36["site_populations"], r63["site_populations"])],
                            "source_fraction_of_delta_mfpt": (
                                (r63["tau_source"] - r36["tau_source"])
                                / (r63["mfpt_total"] - r36["mfpt_total"])
                            ),
                            "two_level_ratio": two_ratio,
                            "two_level_ratio_error": ratio_error,
                            "profile_energies_36": make_energies(n, DELTA_36, family),
                            "profile_energies_63": make_energies(n, DELTA_63, family),
                        }
    summaries = [
        summarise_family(rows, family, n, gammas, kappas)
        for family in PROFILE_FAMILIES for n in range(2, 9)
    ]

    # gamma=0 is a separate coherent-axis audit at kappa=1. It is not
    # mixed into the 2D positive-gamma grid because selected high-N/high-kappa
    # coherent corners require a dedicated high-precision conditioning study.
    coherent = []
    coherent_backward = coherent_absorption = 0.0
    for family in PROFILE_FAMILIES:
        for n in range(2, 9):
            v36 = exact_residence(make_energies(n, DELTA_36, family), 0.0, J_FIXED, 1.0)
            v63 = exact_residence(make_energies(n, DELTA_63, family), 0.0, J_FIXED, 1.0)
            two_ratio = (
                two_level_tau_source(6.0, 0.0, J_FIXED, 1.0)
                / two_level_tau_source(3.0, 0.0, J_FIXED, 1.0)
            )
            exact_ratio = v63["tau_source"] / v36["tau_source"]
            coherent_backward = max(coherent_backward, v36["relative_backward_error"], v63["relative_backward_error"])
            coherent_absorption = max(
                coherent_absorption,
                abs(v36["absorption_probability"] - 1.0),
                abs(v63["absorption_probability"] - 1.0),
            )
            coherent.append({
                "family": family, "N": n, "gamma": 0.0, "kappa": 1.0,
                "tau_source_36": v36["tau_source"], "tau_source_63": v63["tau_source"],
                "ratio_exact_63_over_36": exact_ratio,
                "ratio_two_level_63_over_36": two_ratio,
                "ratio_error": relative_error(two_ratio, exact_ratio),
                "max_absorption_probability_error": max(
                    abs(v36["absorption_probability"] - 1.0),
                    abs(v63["absorption_probability"] - 1.0),
                ),
                "max_relative_backward_error": max(
                    v36["relative_backward_error"], v63["relative_backward_error"]
                ),
            })

    a36, ar = anchor["alternating"], anchor["linear_ramp"]
    checks = {
        "N4_source_36_matches_parent": abs(a36["tau_source_36"] - 12544.864924971487) < 1e-6,
        "N4_source_63_matches_parent": abs(a36["tau_source_63"] - 31860.203089177336) < 1e-6,
        "N4_total_mfpt_matches_parent_36": abs(a36["mfpt_36"] - 18600.737107126028) < 1e-6,
        "N4_total_mfpt_matches_parent_63": abs(a36["mfpt_63"] - 38182.481426080536) < 1e-6,
        "N4_profile_families_identical_at_anchor": (
            a36["profile_energies_36"] == ar["profile_energies_36"]
            and a36["profile_energies_63"] == ar["profile_energies_63"]
        ),
        "N4_sitewise_population_differences_sum_to_delta_mfpt": abs(
            sum(a36["site_population_differences"]) - a36["delta_mfpt"]
        ) < 1e-7,
        "N4_source_site_accounts_for_more_than_98pct_of_delta_mfpt": (
            0.98 < a36["source_fraction_of_delta_mfpt"] < 0.99
        ),
    }
    n4zero = next(x for x in coherent if x["family"] == "alternating" and x["N"] == 4)
    gamma0_exact_audit = run_gamma0_exact_audit()
    gamma0_float_crosscheck = []
    max_gamma0_float_relative_error = 0.0
    for case in gamma0_exact_audit["exact_cases"]:
        for profile_key, energy_key, tau_key in (
            ("A", "energies_36_or_A", "tau_A"),
            ("B", "energies_63_or_B", "tau_B"),
        ):
            energies = case[energy_key]
            exact_values = [float(x) for x in case[tau_key]]
            numeric = exact_residence(energies, 0.0, J_FIXED, 1.0)["site_populations"]
            errors = [abs(x-y)/max(abs(x),1.0) for x,y in zip(exact_values,numeric)]
            worst = max(errors)
            max_gamma0_float_relative_error = max(max_gamma0_float_relative_error,worst)
            gamma0_float_crosscheck.append({
                "case": case["name"], "profile": profile_key,
                "max_relative_population_error": worst,
            })
    gamma0_crosscheck_pass = max_gamma0_float_relative_error < 1e-11
    assertions = {
        "all_linear_solve_backward_errors_below_1e-12": max_backward < 1e-12,
        "all_absorption_probabilities_equal_one": max_absorption < 1e-8,
        "integrated_density_matrices_positive_semidefinite_within_relative_1e-10": max_psd < 1e-10,
        "N2_analytic_two_level_identity": max_n2_error < 1e-10,
        "N4_gamma_zero_two_level_ratio_law_falsified": n4zero["ratio_error"] > 1.0,
        "all_gamma_zero_kappa1_N2_to_N8_solver_checks_pass": (
            coherent_backward < 1e-12 and coherent_absorption < 1e-6
        ),
        "N4_gamma_0p01_two_level_ratio_error_exceeds_50pct": a36["two_level_ratio_error"] > 0.50,
        **checks,
        "all_rows_finite": all(
            math.isfinite(r["ratio_exact_63_over_36"])
            and math.isfinite(r["ratio_two_level_63_over_36"])
            and math.isfinite(r["ratio_error"]) for r in rows
        ),
        "gamma0_exact_float_crosscheck_below_1e-11": gamma0_crosscheck_pass,
        **{f"gamma0_{key}": value for key, value in gamma0_exact_audit["assertions"].items()},
    }
    return {
        "experiment": "EXP-mfpt-input-residence-scaling", "profile": profile,
        "model": {
            "J": J_FIXED, "gamma_grid": gammas, "kappa_grid": kappas, "N_range": [2, 8],
            "gamma_zero_handling": (
                "Separate exact gamma=0 anchors at kappa=1 for every N=2..8; "
                "the 2D grid uses gamma>=1e-8 because selected coherent high-N/high-kappa "
                "corners need a dedicated conditioning/high-precision audit."
            ),
            "profiles": {"36": [3.0, 6.0], "63": [6.0, 3.0]},
            "N_extension_families": {
                "alternating": "Repeat the original internal (3,6) motif or its reversal.",
                "linear_ramp": "Linearly interpolate the N-2 internal sites from delta_1 to delta_2.",
                "N4_exact_parent": True, "N2_exact_two_level_reference": True,
            },
            "two_level_formula": (
                "tau_source^(2)=1/kappa + (Delta^2+(gamma+kappa/2)^2)"
                "/(2*J^2*(gamma+kappa/2))"
            ),
            "primary_error_metric": (
                "abs((tau_source_63^(2)/tau_source_36^(2))/"
                "(tau_source_63^(N)/tau_source_36^(N))-1)"
            ),
            "ten_percent_rule": "ratio_error < 0.10",
        },
        "anchor_gamma_0p01_kappa_1": anchor,
        "coherent_limit_gamma_zero_kappa_one": coherent,
        "gamma0_exact_rational_audit": gamma0_exact_audit,
        "gamma0_exact_float_crosscheck": {
            "max_relative_population_error": max_gamma0_float_relative_error,
            "cases": gamma0_float_crosscheck,
        },
        "summary_by_family_and_N": summaries, "grid_rows": rows,
        "diagnostics": {
            "max_linear_residual_inf": max_residual,
            "max_relative_backward_error": max_backward,
            "max_absorption_probability_error": max_absorption,
            "gamma_zero_kappa1_max_relative_backward_error": coherent_backward,
            "gamma_zero_kappa1_max_absorption_probability_error": coherent_absorption,
            "max_relative_integrated_density_psd_violation": max_psd,
            "max_N2_two_level_formula_relative_error": max_n2_error,
            "elapsed_seconds": time.perf_counter() - started,
            "python": platform.python_version(), "numpy": np.__version__,
        },
        "assertions": assertions,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), default="fast")
    args = parser.parse_args()
    result = run(args.profile)
    print(json.dumps(result, ensure_ascii=False, separators=(",", ":"), allow_nan=False))
    if not all(result["assertions"].values()):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
