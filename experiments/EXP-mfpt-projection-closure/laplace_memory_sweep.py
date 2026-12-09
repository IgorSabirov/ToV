"""Frequency-resolved Schur operator and time-resolved memory-kernel audit.

This module reuses the experiment's exact P/Q blocks. It does not make an
adiabatic, pairwise-coherence, or Markov approximation.

Definitions:
    Sigma(s) = L_PQ (s I - L_QQ)^(-1) L_QP
    L_eff(s) = L_PP + Sigma(s)
    K(t) = L_PQ exp(t L_QQ) L_QP
and, in the right half-plane,
    Sigma(s) = integral_0^infinity exp(-s t) K(t) dt.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import eigvals

from memory_kernel import (
    effective_population_operator,
    memory_kernel,
    sigma,
    split_blocks,
)


PROFILE_DETUNINGS = {"36": (3.0, 6.0), "63": (6.0, 3.0)}
TIME_LINEAR_MAX = 20.0
TIME_LINEAR_STEP = 0.05
TIME_LOG_X_MIN = -7.0
TIME_LOG_X_MAX = 2.0
TIME_LOG_X_POINTS = 181
S_LOG_U_MIN = -3.0
S_LOG_U_MAX = 9.0
S_LOG_U_POINTS = 61


def _spectral_kernel_data(liouvillian: np.ndarray):
    """Return a stable eigendecomposition representation of K(t)."""
    _, lpq, lqp, lqq = split_blocks(liouvillian)
    values, vectors = np.linalg.eig(lqq)
    condition = float(np.linalg.cond(vectors))
    if not np.isfinite(condition) or condition > 1e8:
        raise np.linalg.LinAlgError(
            f"Q-block eigenbasis is too ill-conditioned: {condition:.6g}"
        )
    inverse = np.linalg.inv(vectors)
    left = lpq @ vectors
    right = inverse @ lqp
    k0 = lpq @ lqp
    norm0 = float(np.linalg.norm(k0, 2))
    if norm0 <= 0.0:
        raise ZeroDivisionError("||K(0)||_2 must be positive.")
    return values, left, right, norm0, condition


def _kernel_from_spectrum(spectral_data, t: float) -> np.ndarray:
    values, left, right, _, _ = spectral_data
    return (left * np.exp(values * float(t))[None, :]) @ right


def _full_and_q_gaps(liouvillian: np.ndarray):
    _, _, _, lqq = split_blocks(liouvillian)
    full_gap = -float(np.max(eigvals(liouvillian).real))
    q_gap = -float(np.max(eigvals(lqq).real))
    if full_gap <= 0.0 or q_gap <= 0.0:
        raise ValueError("Both full and Q blocks must be strictly stable.")
    return full_gap, q_gap


def _matrix_csv_fields():
    fields = []
    for i in range(4):
        for j in range(4):
            fields.extend((f"Leff_{i}{j}_re", f"Leff_{i}{j}_im"))
    return fields


def _matrix_to_csv(row: dict, matrix: np.ndarray):
    for i in range(4):
        for j in range(4):
            row[f"Leff_{i}{j}_re"] = float(matrix[i, j].real)
            row[f"Leff_{i}{j}_im"] = float(matrix[i, j].imag)


def run_laplace_memory_sweep(
    build_function,
    gamma1: float,
    gamma2: float,
    *,
    envelope_gamma: float = 6.360534699e-6,
    middle_gamma: float = 1.0e-2,
) -> dict:
    """Build L_eff(s) and scan ||K(t)||_2 for two reversed detuning profiles.

    Frequency scans are made on the positive real and positive imaginary
    Laplace axes. The frequency coordinate u is dimensionless:
        s = lambda_full * u   or   s = i * lambda_full * u.
    Time scans combine a uniform early-time mesh (resolves oscillations) with
    a logarithmic population-clock mesh (resolves long tails).
    """
    gamma_cases = {
        "gamma_1": float(gamma1),
        "envelope_1pct": float(envelope_gamma),
        "middle_0p01": float(middle_gamma),
        "gamma_2": float(gamma2),
    }
    if any((not np.isfinite(g) or g < 0.0) for g in gamma_cases.values()):
        raise ValueError("All gamma scan values must be finite and nonnegative.")

    u_grid = np.concatenate((
        np.array([0.0]),
        np.logspace(S_LOG_U_MIN, S_LOG_U_MAX, S_LOG_U_POINTS),
    ))
    x_grid = np.logspace(TIME_LOG_X_MIN, TIME_LOG_X_MAX, TIME_LOG_X_POINTS)
    t_early = np.arange(
        0.0, TIME_LINEAR_MAX + TIME_LINEAR_STEP / 2.0, TIME_LINEAR_STEP
    )

    leff_rows = []
    kernel_rows = []
    case_summaries = {}
    max_direct_kernel_error = 0.0
    max_zero_frequency_error = 0.0
    max_conjugacy_error = 0.0
    max_high_frequency_error = 0.0
    max_gamma_shift_sigma_error = 0.0
    max_gamma_shift_kernel_error = 0.0
    max_laplace_integral_error = 0.0
    max_kernel_envelope_violation = 0.0
    laplace_integral_checks = {}

    for profile, detunings in PROFILE_DETUNINGS.items():
        # gamma=0 is constructed once for exact shift-identity controls.
        _, l_zero = build_function(detunings, 0.0)
        p0, pq0, qp0, qq0 = split_blocks(l_zero)
        sigma0_profile = sigma(l_zero, 0.0)
        spec0 = _spectral_kernel_data(l_zero)

        for gamma_label, gamma in gamma_cases.items():
            _, liouvillian = build_function(detunings, gamma)
            lpp, lpq, lqp, lqq = split_blocks(liouvillian)
            full_gap, q_gap = _full_and_q_gaps(liouvillian)
            tau_full = 1.0 / full_gap
            sigma_zero = sigma(liouvillian, 0.0)
            sigma_zero_norm = float(np.linalg.norm(sigma_zero, 2))
            if sigma_zero_norm <= 0.0:
                raise ZeroDivisionError("||Sigma(0)||_2 must be positive.")

            case_key = f"{profile}:{gamma_label}"
            case_summaries[case_key] = {
                "profile": profile,
                "detunings": list(detunings),
                "gamma_label": gamma_label,
                "gamma": gamma,
                "lambda_full": full_gap,
                "lambda_Q": q_gap,
                "lambda_Q_over_lambda_full": q_gap / full_gap,
                "tau_full": tau_full,
                "Sigma0_norm2": sigma_zero_norm,
            }

            # L_eff(s): full 4x4 complex matrices, not only scalar summaries.
            for axis in ("positive_real", "positive_imaginary"):
                for u in u_grid:
                    if axis == "positive_real":
                        s_value = complex(full_gap * float(u), 0.0)
                    else:
                        if u == 0.0:
                            continue
                        s_value = complex(0.0, full_gap * float(u))
                    sigma_s = sigma(liouvillian, s_value)
                    leff_s = lpp + sigma_s
                    row = {
                        "profile": profile,
                        "gamma_label": gamma_label,
                        "gamma": gamma,
                        "axis": axis,
                        "u_over_lambda_full": float(u),
                        "s_re": float(s_value.real),
                        "s_im": float(s_value.imag),
                        "lambda_full": full_gap,
                        "Sigma_norm2": float(np.linalg.norm(sigma_s, 2)),
                        "Leff_norm2": float(np.linalg.norm(leff_s, 2)),
                        "Sigma_relative_change_from_s0": float(
                            np.linalg.norm(sigma_s - sigma_zero, 2)
                            / sigma_zero_norm
                        ),
                        "resolvent_condition_number2": float(
                            np.linalg.cond(s_value * np.eye(12) - lqq)
                        ),
                    }
                    _matrix_to_csv(row, leff_s)
                    leff_rows.append(row)

                    if u == 0.0 and axis == "positive_real":
                        max_zero_frequency_error = max(
                            max_zero_frequency_error,
                            float(np.linalg.norm(leff_s - (lpp + sigma_zero), 2)),
                        )

            # Conjugacy: L_eff(conj(s)) = conj(L_eff(s)).
            for u in (1e-3, 0.1, 1.0, 100.0, 1e6):
                s_plus = 1j * full_gap * u
                ep = effective_population_operator(liouvillian, s_plus)
                em = effective_population_operator(liouvillian, s_plus.conjugate())
                err = float(
                    np.linalg.norm(em - ep.conjugate(), 2)
                    / max(np.linalg.norm(ep, 2), 1e-300)
                )
                max_conjugacy_error = max(max_conjugacy_error, err)

            # High-frequency asymptote: s Sigma(s) -> K(0).
            k0 = lpq @ lqp
            s_high = complex(full_gap * 1e9, 0.0)
            high_error = float(
                np.linalg.norm(s_high * sigma(liouvillian, s_high) - k0, 2)
                / max(np.linalg.norm(k0, 2), 1e-300)
            )
            max_high_frequency_error = max(max_high_frequency_error, high_error)

            # Exact gamma-shift identities, tested on both the resolvent and kernel.
            for s_base in (0.0, 0.03 + 0.17j, 0.4 + 1.1j):
                left_sigma = sigma(liouvillian, s_base)
                right_sigma = sigma(l_zero, s_base + gamma)
                err = float(
                    np.linalg.norm(left_sigma - right_sigma, 2)
                    / max(np.linalg.norm(right_sigma, 2), 1e-300)
                )
                max_gamma_shift_sigma_error = max(
                    max_gamma_shift_sigma_error, err
                )
            for t in (0.0, 0.1, 1.0, 5.0, 20.0, 100.0):
                left_k = memory_kernel(liouvillian, t)
                right_k = np.exp(-gamma * t) * memory_kernel(l_zero, t)
                err = float(
                    np.linalg.norm(left_k - right_k, 2)
                    / max(np.linalg.norm(right_k, 2), 1e-300)
                )
                max_gamma_shift_kernel_error = max(
                    max_gamma_shift_kernel_error, err
                )

            # Time-domain K(t) scan. Spectral representation makes the dense
            # scan fast; a direct expm comparison is retained as a separate check.
            spectral_data = _spectral_kernel_data(liouvillian)
            values, left, right, norm_k0, q_condition = spectral_data
            residues = [
                (values[j], left[:, j:j + 1] @ right[j:j + 1, :])
                for j in range(len(values))
            ]
            t_grid = np.unique(np.concatenate((
                t_early,
                tau_full * x_grid,
                tau_full * np.array([0.1, 1.0, 3.0]),
            )))
            sampled_ratios = {}
            for t in t_grid:
                kt = _kernel_from_spectrum(spectral_data, float(t))
                norm_kt = float(np.linalg.norm(kt, 2))
                ratio = norm_kt / norm_k0
                envelope_norm = float(sum(
                    np.linalg.norm(residue, 2) * np.exp(value.real * float(t))
                    for value, residue in residues
                ))
                envelope_ratio = envelope_norm / norm_k0
                max_kernel_envelope_violation = max(
                    max_kernel_envelope_violation,
                    ratio - envelope_ratio,
                )
                x = float(t / tau_full)
                row = {
                    "profile": profile,
                    "gamma_label": gamma_label,
                    "gamma": gamma,
                    "t": float(t),
                    "t_over_tau_full": x,
                    "lambda_full": full_gap,
                    "lambda_Q": q_gap,
                    "K_norm2": norm_kt,
                    "K0_norm2": norm_k0,
                    "K_norm_ratio_to_K0": ratio,
                    "K_envelope_norm2": envelope_norm,
                    "K_envelope_ratio_to_K0": envelope_ratio,
                    "K_below_phase_independent_envelope": bool(
                        ratio <= envelope_ratio * (1.0 + 1e-9) + 1e-14
                    ),
                    "Q_eigenbasis_condition_number2": q_condition,
                }
                kernel_rows.append(row)
                for target in (0.1, 1.0, 3.0):
                    if abs(x - target) < 1e-9:
                        sampled_ratios[f"x={target:g}"] = ratio

            # Cross-check spectral K(t) against the direct matrix exponential.
            for t in (0.0, 0.01, 0.2, 1.0, 10.0, 100.0, tau_full):
                direct = memory_kernel(liouvillian, t)
                spectral = _kernel_from_spectrum(spectral_data, t)
                # Normalize by ||K(0)|| rather than ||K(t)||: at very late
                # times both matrices are exponentially tiny, so a relative
                # error against ||K(t)|| is dominated by underflow-level noise.
                err = float(
                    np.linalg.norm(direct - spectral, 2)
                    / max(norm_k0, 1e-300)
                )
                max_direct_kernel_error = max(max_direct_kernel_error, err)

            case_summaries[case_key].update({
                "K0_norm2": norm_k0,
                "Q_eigenbasis_condition_number2": q_condition,
                "time_scan_points": int(len(t_grid)),
                "K_ratio_at_0p1_tau_full": sampled_ratios.get("x=0.1"),
                "K_ratio_at_1_tau_full": sampled_ratios.get("x=1"),
                "K_ratio_at_3_tau_full": sampled_ratios.get("x=3"),
                "K_ratio_min_on_scan": float(min(
                    row["K_norm_ratio_to_K0"]
                    for row in kernel_rows
                    if row["profile"] == profile
                    and row["gamma_label"] == gamma_label
                )),
            })

            # Independently verify the Laplace-transform identity on a moderate
            # dephasing case, where the adaptive improper integral is well-conditioned.
            if gamma_label == "middle_0p01":
                checks = {}
                for s_value in (0.05, 0.2, 1.0):
                    integral, reported_error = quad_vec(
                        lambda t: np.exp(-s_value * t)
                        * memory_kernel(liouvillian, float(t)),
                        0.0,
                        np.inf,
                        epsabs=1e-11,
                        epsrel=1e-9,
                        limit=500,
                    )
                    direct_sigma = sigma(liouvillian, s_value)
                    relative_error = float(
                        np.linalg.norm(integral - direct_sigma, 2)
                        / max(np.linalg.norm(direct_sigma, 2), 1e-300)
                    )
                    checks[str(s_value)] = {
                        "relative_matrix_error": relative_error,
                        "quad_vec_error_estimate": float(reported_error),
                    }
                    max_laplace_integral_error = max(
                        max_laplace_integral_error, relative_error
                    )
                laplace_integral_checks[profile] = checks

    # Independent structural assertion: L_PP, L_PQ, L_QP are gamma-invariant,
    # while L_QQ(gamma) = L_QQ(0) - gamma I.
    structural_residuals = {}
    for profile, detunings in PROFILE_DETUNINGS.items():
        _, l_zero = build_function(detunings, 0.0)
        p0, pq0, qp0, qq0 = split_blocks(l_zero)
        profile_residual = 0.0
        for gamma in gamma_cases.values():
            _, l_gamma = build_function(detunings, gamma)
            p, pq, qp, qq = split_blocks(l_gamma)
            profile_residual = max(
                profile_residual,
                float(np.linalg.norm(p - p0, 2)),
                float(np.linalg.norm(pq - pq0, 2)),
                float(np.linalg.norm(qp - qp0, 2)),
                float(np.linalg.norm(qq - (qq0 - gamma * np.eye(12)), 2)),
            )
        structural_residuals[profile] = profile_residual

    assertions = {
        "L_eff_zero_frequency_matches_exact_static_Schur": bool(
            max_zero_frequency_error < 1e-12
        ),
        "L_eff_conjugate_frequency_symmetry": bool(
            max_conjugacy_error < 1e-10
        ),
        "high_frequency_s_Sigma_approaches_K0": bool(
            max_high_frequency_error < 1e-2
        ),
        "gamma_shift_identity_for_Sigma": bool(
            max_gamma_shift_sigma_error < 1e-10
        ),
        "gamma_shift_identity_for_K": bool(
            max_gamma_shift_kernel_error < 1e-10
        ),
        "direct_expm_matches_spectral_K_scan": bool(
            max_direct_kernel_error < 1e-9
        ),
        "Laplace_transform_of_K_matches_Sigma": bool(
            max_laplace_integral_error < 1e-8
        ),
        "phase_independent_modal_envelope_bounds_every_sampled_K_norm": bool(
            max_kernel_envelope_violation <= 1e-12
        ),
        "gamma_block_structure_is_exact": bool(
            max(structural_residuals.values()) < 1e-12
        ),
    }

    return {
        "schema_version": 1,
        "audit": "frequency_resolved_L_eff_and_time_resolved_K_v1",
        "model": {
            "sites": 4,
            "population_dimension": 4,
            "coherence_dimension": 12,
            "J": 0.25,
            "kappa": 1.0,
            "profiles": {
                key: list(value) for key, value in PROFILE_DETUNINGS.items()
            },
            "projection": "P=diagonal populations; Q=off-diagonal coherences",
            "vectorization": "column-major (Fortran)",
        },
        "definitions": {
            "Sigma_s": "L_PQ @ solve(s*I_Q - L_QQ, L_QP)",
            "L_eff_s": "L_PP + Sigma(s)",
            "K_t": "L_PQ @ expm(t*L_QQ) @ L_QP",
            "laplace_identity": "Sigma(s) = integral_0^infinity exp(-s*t) K(t) dt for Re(s) >= 0",
            "operator_norm": "matrix spectral 2-norm",
            "frequency_coordinate": "u=s/lambda_full on positive real and positive imaginary axes",
            "time_coordinate": "x=t/tau_full, with tau_full=1/lambda_full",
        },
        "gamma_cases": gamma_cases,
        "frequency_scan": {
            "u_grid": [0.0] + [
                float(x) for x in np.logspace(
                    S_LOG_U_MIN, S_LOG_U_MAX, S_LOG_U_POINTS
                )
            ],
            "positive_real_rows": int(sum(
                1 for row in leff_rows if row["axis"] == "positive_real"
            )),
            "positive_imaginary_rows": int(sum(
                1 for row in leff_rows if row["axis"] == "positive_imaginary"
            )),
            "matrix_entries_are_in_L_EFF_LAPLACE_SWEEP_csv": True,
        },
        "time_scan": {
            "linear_early_time_grid": {
                "start": 0.0,
                "stop": TIME_LINEAR_MAX,
                "step": TIME_LINEAR_STEP,
            },
            "population_clock_log_grid": {
                "x_min": float(10**TIME_LOG_X_MIN),
                "x_max": float(10**TIME_LOG_X_MAX),
                "points": TIME_LOG_X_POINTS,
            },
            "normalization": "||K(t)||_2 / ||K(0)||_2",
            "absolute_norm_is_also_recorded": True,
            "phase_independent_modal_triangle_envelope_is_recorded": True,
            "logarithmic_clock_samples_do_not_claim_to_resolve_all_fast_phase_oscillations": True,
            "matrix_rows": len(kernel_rows),
        },
        "laplace_integral_crosscheck": laplace_integral_checks,
        "case_summaries": case_summaries,
        "max_errors": {
            "L_eff_zero_frequency": max_zero_frequency_error,
            "L_eff_conjugacy": max_conjugacy_error,
            "high_frequency_s_Sigma_minus_K0_relative": max_high_frequency_error,
            "gamma_shift_Sigma_relative": max_gamma_shift_sigma_error,
            "gamma_shift_K_relative": max_gamma_shift_kernel_error,
            "direct_expm_vs_spectral_K_relative": max_direct_kernel_error,
            "Laplace_integral_vs_resolvent_relative": max_laplace_integral_error,
            "maximum_sampled_K_minus_envelope_ratio": max_kernel_envelope_violation,
            "gamma_block_structure": max(structural_residuals.values()),
        },
        "structural_residuals_by_profile": structural_residuals,
        "assertions": assertions,
        "_leff_rows": leff_rows,
        "_kernel_rows": kernel_rows,
    }


def public_laplace_memory_summary(result: dict) -> dict:
    """Return a compact summary plus selected full-matrix/time-domain anchors."""
    summary = {
        key: value for key, value in result.items()
        if not key.startswith("_")
    }

    # The checked-in JSON carries representative full 4x4 complex L_eff
    # matrices. The accompanying CSVs carry every point of the dense scans.
    frequency_anchors = []
    selected = (
        ("positive_real", 0.0),
        ("positive_real", 1.0),
        ("positive_imaginary", 1.0),
    )
    for row in result["_leff_rows"]:
        if row["gamma_label"] in ("gamma_1", "gamma_2") and any(
            row["axis"] == axis
            and abs(row["u_over_lambda_full"] - u)
                <= 1e-10 * max(1.0, abs(u))
            for axis, u in selected
        ):
            matrix_real = [
                [row[f"Leff_{i}{j}_re"] for j in range(4)]
                for i in range(4)
            ]
            matrix_imag = [
                [row[f"Leff_{i}{j}_im"] for j in range(4)]
                for i in range(4)
            ]
            frequency_anchors.append({
                "profile": row["profile"],
                "gamma_label": row["gamma_label"],
                "gamma": row["gamma"],
                "axis": row["axis"],
                "u_over_lambda_full": row["u_over_lambda_full"],
                "s_re": row["s_re"],
                "s_im": row["s_im"],
                "Leff_real_4x4": matrix_real,
                "Leff_imag_4x4": matrix_imag,
                "Sigma_relative_change_from_s0": row[
                    "Sigma_relative_change_from_s0"
                ],
            })
    summary["frequency_scan"]["anchor_matrices"] = frequency_anchors

    # These points include the diagnostic clock positions and retain the
    # dimensional time together with ||K(t)||_2 and its K(0)-normalized value.
    time_anchors = []
    for row in result["_kernel_rows"]:
        x = row["t_over_tau_full"]
        if any(abs(x - target) <= 1e-9 for target in (0.0, 0.1, 1.0, 3.0)):
            time_anchors.append({
                key: row[key] for key in (
                    "profile", "gamma_label", "gamma", "t", "t_over_tau_full",
                    "K_norm2", "K0_norm2", "K_norm_ratio_to_K0",
                    "K_envelope_norm2", "K_envelope_ratio_to_K0",
                )
            })
    summary["time_scan"]["anchor_norms"] = time_anchors
    return summary


def write_laplace_memory_sweep(out_dir: Path, result: dict):
    """Write machine-readable frequency matrices and time-domain norms."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    leff_rows = result["_leff_rows"]
    kernel_rows = result["_kernel_rows"]

    leff_fields = [
        "profile", "gamma_label", "gamma", "axis", "u_over_lambda_full",
        "s_re", "s_im", "lambda_full", "Sigma_norm2", "Leff_norm2",
        "Sigma_relative_change_from_s0", "resolvent_condition_number2",
        *_matrix_csv_fields(),
    ]
    with (out_dir / "L_EFF_LAPLACE_SWEEP.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=leff_fields)
        writer.writeheader()
        writer.writerows(leff_rows)

    kernel_fields = [
        "profile", "gamma_label", "gamma", "t", "t_over_tau_full",
        "lambda_full", "lambda_Q", "K_norm2", "K0_norm2",
        "K_norm_ratio_to_K0", "K_envelope_norm2", "K_envelope_ratio_to_K0",
        "K_below_phase_independent_envelope",
        "Q_eigenbasis_condition_number2",
    ]
    with (out_dir / "KERNEL_TIME_SWEEP.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=kernel_fields)
        writer.writeheader()
        writer.writerows(kernel_rows)

    summary = public_laplace_memory_summary(result)
    (out_dir / "LAPLACE_MEMORY_SWEEP_RESULTS.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def main():
    """Standalone reproducibility entry point; use check.py's registered builder."""
    import argparse
    import sys

    here = Path(__file__).resolve().parent
    sys.path.insert(0, str(here))
    from check import build

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output-dir", type=Path, default=here,
        help="directory for L_EFF_LAPLACE_SWEEP.csv, KERNEL_TIME_SWEEP.csv and JSON",
    )
    parser.add_argument(
        "--reference-json", type=Path,
        default=here / "REFERENCE_RESULTS.json",
    )
    args = parser.parse_args()
    reference = json.loads(args.reference_json.read_text(encoding="utf-8"))
    gamma1 = float(reference["roots"]["gamma_1"])
    gamma2 = float(reference["roots"]["gamma_2"])
    result = run_laplace_memory_sweep(build, gamma1, gamma2)
    write_laplace_memory_sweep(args.output_dir, result)
    print(json.dumps({
        "output_dir": str(args.output_dir),
        "assertions": result["assertions"],
        "max_errors": result["max_errors"],
        "frequency_rows": len(result["_leff_rows"]),
        "time_rows": len(result["_kernel_rows"]),
    }, ensure_ascii=False, indent=2, sort_keys=True))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)


if __name__ == "__main__":
    main()
