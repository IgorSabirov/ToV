"""Exact endpoint Schur transfer as a pole--matrix-residue realization.

For a P/Q split of a transient Liouvillian,
    L_eff(s) = L_PP + L_PQ (s I - L_QQ)^(-1) L_QP
and
    K(t) = L_PQ exp(t L_QQ) L_QP.

For a diagonalizable Q block this module constructs the exact MIMO partial
fraction expansion L_eff(s)=L_PP+sum_lambda R_lambda/(s-lambda), then
factorizes each residue to obtain a minimal realization of that rational
2x2 transfer matrix. Repeated semisimple eigenvalues are grouped. Numerically
unresolved pole clusters and defective/Jordan cases are rejected explicitly:
they require higher-order Laurent residues and are never silently treated as
simple poles.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.linalg import eig, expm

from two_level_limit_scan import split_endpoint_blocks


class PoleResidueError(ValueError):
    """The Q spectrum cannot safely be represented by simple-pole residues."""


@dataclass(frozen=True)
class PoleResidueRealization:
    feedthrough: np.ndarray
    poles: np.ndarray
    residues: np.ndarray
    realization_A: np.ndarray
    realization_B: np.ndarray
    realization_C: np.ndarray
    source_dimension: int
    eigenvector_condition: float
    eigenpair_residual: float
    minimum_pole_separation: float
    residue_ranks: tuple[int, ...]
    residue_norms: tuple[float, ...]
    clustered_multiplicities: tuple[int, ...]


def build_pole_residue_realization(
    A: np.ndarray,
    B: np.ndarray,
    C: np.ndarray,
    D: np.ndarray,
    *,
    condition_limit: float = 1e8,
    separation_rtol: float = 1e-11,
    rank_rtol: float = 1e-12,
) -> PoleResidueRealization:
    """Build a pole/residue expansion and its minimal MIMO realization.

    A is nQ x nQ, B is nQ x nP, C is nP x nQ and D is nP x nP.
    Each distinct semisimple pole lambda contributes R_lambda/(s-lambda).
    Exact repeated eigenvalues are grouped by summing their basis-independent
    rank-one modal contributions. A near-collision is rejected rather than
    replaced by a numerically unsafe arbitrary grouping.
    """
    A = np.asarray(A, dtype=complex)
    B = np.asarray(B, dtype=complex)
    C = np.asarray(C, dtype=complex)
    D = np.asarray(D, dtype=complex)
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.shape[0] == 0:
        raise ValueError("A must be a nonempty square matrix")
    n = A.shape[0]
    if B.ndim != 2 or B.shape[0] != n:
        raise ValueError("B must have shape (nQ,nP)")
    if C.ndim != 2 or C.shape[1] != n:
        raise ValueError("C must have shape (nP,nQ)")
    if D.shape != (C.shape[0], B.shape[1]):
        raise ValueError("D must have shape (nP,nP)")
    if not all(np.all(np.isfinite(x)) for x in (A, B, C, D)):
        raise ValueError("All input blocks must be finite")
    if condition_limit <= 1 or separation_rtol <= 0 or rank_rtol <= 0:
        raise ValueError("Numerical tolerances must be positive")

    values, right_vectors = eig(A)
    condition = float(np.linalg.cond(right_vectors))
    eig_residual = float(
        np.linalg.norm(A @ right_vectors - right_vectors * values[None, :], 2)
        / max(np.linalg.norm(A, 2) * np.linalg.norm(right_vectors, 2), 1e-300)
    )
    if eig_residual > 1e-10:
        raise PoleResidueError(
            f"Q eigenpair residual is too large: {eig_residual:.6g}"
        )

    # Build basis-independent residue matrices for exactly repeated
    # semisimple eigenvalues. Near-but-not-equal poles remain distinct.
    grouped: dict[complex, list[int]] = {}
    for index, value in enumerate(values):
        grouped.setdefault(complex(value), []).append(index)

    # Repeated algebraic poles can be semisimple (N=2 control) or defective.
    # Detect the latter by geometric multiplicity, without a Jordan basis.
    identity = np.eye(n, dtype=complex)
    for pole, indices in grouped.items():
        if len(indices) > 1:
            singular_values = np.linalg.svd(A - pole * identity, compute_uv=False)
            rank_tol = 1e-10 * max(1.0, float(np.linalg.norm(A - pole * identity, 2)))
            geometric_multiplicity = int(np.count_nonzero(singular_values <= rank_tol))
            if geometric_multiplicity < len(indices):
                raise PoleResidueError(
                    "Defective Q pole: pole-collision gap=0, "
                    f"algebraic multiplicity={len(indices)}, "
                    f"geometric multiplicity={geometric_multiplicity}, "
                    f"eigenbasis condition={condition:.6g}; use generalized Laurent residues."
                )
    distinct_poles = np.asarray(list(grouped.keys()), dtype=complex)
    if len(distinct_poles) > 1:
        gaps = np.abs(
            distinct_poles[:, None] - distinct_poles[None, :]
        )
        gaps[np.diag_indices_from(gaps)] = np.inf
        min_separation = float(np.min(gaps))
    else:
        min_separation = float("inf")
    scale = max(1.0, float(np.linalg.norm(A, 2)))
    separation_tolerance = separation_rtol * scale
    if min_separation <= separation_tolerance:
        raise PoleResidueError(
            "Distinct Q poles are too close to separate robustly: "
            f"gap={min_separation:.6g}, threshold={separation_tolerance:.6g}. "
            f"eigenbasis condition={condition:.6g}; use a generalized-pole/Jordan-residue representation."
        )
    if not np.isfinite(condition) or condition > condition_limit:
        raise PoleResidueError(f"Q eigenbasis is not resolved: condition={condition:.6g}")
    inverse_vectors = np.linalg.solve(right_vectors, np.eye(n, dtype=complex))

    pole_records: list[tuple[complex, np.ndarray, int]] = []
    for pole, indices in grouped.items():
        residue = np.zeros((C.shape[0], B.shape[1]), dtype=complex)
        for index in indices:
            residue += (
                C @ right_vectors[:, index:index + 1]
            ) @ (
                inverse_vectors[index:index + 1, :] @ B
            )
        pole_records.append((pole, residue, len(indices)))
    pole_records.sort(key=lambda item: (item[0].real, item[0].imag))

    poles = np.asarray([item[0] for item in pole_records], dtype=complex)
    residues = np.asarray([item[1] for item in pole_records], dtype=complex)
    multiplicities = tuple(int(item[2]) for item in pole_records)

    a_blocks: list[np.ndarray] = []
    b_blocks: list[np.ndarray] = []
    c_blocks: list[np.ndarray] = []
    ranks: list[int] = []
    residue_norms: list[float] = []
    for pole, residue in zip(poles, residues):
        U, singular_values, Vh = np.linalg.svd(residue, full_matrices=False)
        residue_norms.append(float(np.linalg.norm(residue, 2)))
        if not len(singular_values) or singular_values[0] == 0.0:
            rank = 0
        else:
            rank = int(np.count_nonzero(
                singular_values > rank_rtol * singular_values[0]
            ))
        ranks.append(rank)
        if rank == 0:
            continue
        root = np.sqrt(singular_values[:rank])
        c_block = U[:, :rank] * root[None, :]
        b_block = root[:, None] * Vh[:rank, :]
        a_blocks.append(np.eye(rank, dtype=complex) * pole)
        b_blocks.append(b_block)
        c_blocks.append(c_block)

    reduced_order = int(sum(ranks))
    if reduced_order:
        A_red = np.zeros((reduced_order, reduced_order), dtype=complex)
        offset = 0
        for block in a_blocks:
            size = block.shape[0]
            A_red[offset:offset + size, offset:offset + size] = block
            offset += size
        B_red = np.vstack(b_blocks)
        C_red = np.hstack(c_blocks)
    else:
        A_red = np.zeros((0, 0), dtype=complex)
        B_red = np.zeros((0, B.shape[1]), dtype=complex)
        C_red = np.zeros((C.shape[0], 0), dtype=complex)

    return PoleResidueRealization(
        feedthrough=D.copy(),
        poles=poles,
        residues=residues,
        realization_A=A_red,
        realization_B=B_red,
        realization_C=C_red,
        source_dimension=n,
        eigenvector_condition=condition,
        eigenpair_residual=eig_residual,
        minimum_pole_separation=min_separation,
        residue_ranks=tuple(ranks),
        residue_norms=tuple(residue_norms),
        clustered_multiplicities=multiplicities,
    )


def endpoint_pole_residue_realization(
    liouvillian: np.ndarray, n: int, **kwargs: Any
) -> PoleResidueRealization:
    """Build the exact endpoint-population pole/residue realization."""
    Lpp, Lpq, Lqp, Lqq = split_endpoint_blocks(liouvillian, n)
    return build_pole_residue_realization(Lqq, Lqp, Lpq, Lpp, **kwargs)


def effective_operator_from_residues(
    model: PoleResidueRealization, s: complex
) -> np.ndarray:
    """Evaluate L_PP + sum_lambda R_lambda/(s-lambda)."""
    s = complex(s)
    denominator = s - model.poles
    if np.any(denominator == 0):
        raise ZeroDivisionError("s coincides with a Liouville pole")
    if len(model.poles) == 0:
        return model.feedthrough.copy()
    return model.feedthrough + np.sum(
        model.residues / denominator[:, None, None], axis=0
    )


def memory_kernel_from_residues(
    model: PoleResidueRealization, t: float
) -> np.ndarray:
    """Evaluate K(t)=sum_lambda exp(lambda*t) R_lambda."""
    t = float(t)
    if t < 0 or not np.isfinite(t):
        raise ValueError("t must be finite and nonnegative")
    if len(model.poles) == 0:
        return np.zeros_like(model.feedthrough)
    return np.sum(
        model.residues * np.exp(model.poles * t)[:, None, None], axis=0
    )


def effective_operator_from_minimal_realization(
    model: PoleResidueRealization, s: complex
) -> np.ndarray:
    """Evaluate the residue-factorized minimal state-space realization."""
    if model.realization_A.shape[0] == 0:
        return model.feedthrough.copy()
    eye = np.eye(model.realization_A.shape[0], dtype=complex)
    return model.feedthrough + model.realization_C @ np.linalg.solve(
        complex(s) * eye - model.realization_A,
        model.realization_B,
    )


def direct_endpoint_effective_operator(
    liouvillian: np.ndarray, n: int, s: complex
) -> np.ndarray:
    """Independent direct Schur solve using a general complex linear solver."""
    Lpp, Lpq, Lqp, Lqq = split_endpoint_blocks(liouvillian, n)
    matrix = complex(s) * np.eye(Lqq.shape[0], dtype=complex) - Lqq
    return Lpp + Lpq @ np.linalg.solve(matrix, Lqp)


def direct_endpoint_memory_kernel(
    liouvillian: np.ndarray, n: int, t: float
) -> np.ndarray:
    """Independent time-domain kernel from a dense matrix exponential."""
    if t < 0 or not np.isfinite(t):
        raise ValueError("t must be finite and nonnegative")
    _, Lpq, Lqp, Lqq = split_endpoint_blocks(liouvillian, n)
    return Lpq @ expm(Lqq * float(t)) @ Lqp


def _relative_matrix_error(left: np.ndarray, right: np.ndarray) -> float:
    return float(
        np.linalg.norm(left - right, 2)
        / max(np.linalg.norm(left, 2), np.linalg.norm(right, 2), 1e-14)
    )


def _audit_case(n: int, delta: float, gamma: float, J: float) -> dict[str, Any]:
    from two_level_limit_scan import build_chain_liouvillian

    _, L = build_chain_liouvillian(n, delta, gamma, gamma / 2.0, J)
    model = endpoint_pole_residue_realization(L, n)
    _, Lpq, Lqp, Lqq = split_endpoint_blocks(L, n)
    qdim = Lqq.shape[0]
    scale = max(1.0, float(np.linalg.norm(Lqq, 2)))

    s_values = (
        0.0 + 0.0j,
        J * (0.37 + 0.19j),
        J * (-0.61 + 0.43j),
        3.0j * J,
        J * (5.0 + 1.1j),
    )
    dominant = model.poles[int(np.argmax(model.poles.real))]
    s_values = s_values + (dominant + 0.013 * scale * (1.0 + 0.37j),)
    transfer_errors = []
    factor_errors = []
    for s in s_values:
        direct = direct_endpoint_effective_operator(L, n, s)
        modal = effective_operator_from_residues(model, s)
        factored = effective_operator_from_minimal_realization(model, s)
        transfer_errors.append(_relative_matrix_error(direct, modal))
        factor_errors.append(_relative_matrix_error(direct, factored))

    kernel_errors = []
    for t in (0.0, 0.1 / J, 1.0 / J, 3.0 / J):
        direct = direct_endpoint_memory_kernel(L, n, t)
        modal = memory_kernel_from_residues(model, t)
        kernel_errors.append(_relative_matrix_error(direct, modal))

    # The first four kernel derivatives at t=0 are the Markov parameters
    # C A^m B and must equal the corresponding pole moments.
    moment_errors = []
    for order in range(4):
        direct = Lpq @ np.linalg.matrix_power(Lqq, order) @ Lqp
        modal = np.sum(
            model.residues * (model.poles ** order)[:, None, None], axis=0
        )
        moment_errors.append(_relative_matrix_error(direct, modal))

    # Hermiticity preservation makes the endpoint population operator real
    # for real s, even though the internal Liouvillian blocks are complex.
    real_axis_imaginary = []
    for s in (0.0, 0.23 * J, 1.17 * J):
        value = effective_operator_from_residues(model, s)
        real_axis_imaginary.append(
            float(np.linalg.norm(value.imag, 2) / max(np.linalg.norm(value.real, 2), 1e-14))
        )

    # Check conjugate pole/residue pairing on a scale set by the largest
    # residue. This remains meaningful for very weakly visible poles.
    global_residue_scale = max(max(model.residue_norms, default=0.0), 1e-300)
    conjugate_error = 0.0
    conjugate_pole_error = 0.0
    for index, pole in enumerate(model.poles):
        partner = int(np.argmin(np.abs(model.poles - pole.conjugate())))
        conjugate_pole_error = max(
            conjugate_pole_error,
            float(abs(model.poles[partner] - pole.conjugate()) / scale),
        )
        conjugate_error = max(
            conjugate_error,
            float(
                np.linalg.norm(model.residues[partner] - model.residues[index].conj(), 2)
                / global_residue_scale
            ),
        )

    residue_sum = np.sum(model.residues, axis=0) if len(model.poles) else np.zeros_like(Lpq @ Lqp)
    residue_sum_error = _relative_matrix_error(residue_sum, Lpq @ Lqp)

    ranks = list(model.residue_ranks)
    visible_threshold = 1e-14 * global_residue_scale
    visible_count = sum(value > visible_threshold for value in model.residue_norms)
    mcmillan_degree = int(sum(ranks))
    return {
        "N": n,
        "Delta_over_J": float(delta / J),
        "gamma_over_J": float(gamma / J),
        "kappa_over_J": float(gamma / (2.0 * J)),
        "Q_dimension": qdim,
        "distinct_pole_count": int(len(model.poles)),
        "input_output_visible_pole_count": int(visible_count),
        "McMillan_degree": mcmillan_degree,
        "minimal_realization_order": int(model.realization_A.shape[0]),
        "all_pole_real_parts_negative": bool(np.max(model.poles.real) < 0.0),
        "eigenvector_condition": model.eigenvector_condition,
        "eigenpair_residual": model.eigenpair_residual,
        "minimum_pole_separation_over_scale": (
            float(model.minimum_pole_separation / scale)
            if np.isfinite(model.minimum_pole_separation) else None
        ),
        "minimum_residue_norm_over_maximum": (
            float(min(model.residue_norms) / global_residue_scale)
            if model.residue_norms else 0.0
        ),
        "maximum_residue_rank": max(ranks, default=0),
        "all_simple_pole_residues_rank_one": all(
            rank == 1 for rank, multiplicity in zip(ranks, model.clustered_multiplicities)
            if multiplicity == 1
        ),
        "residue_ranks_within_pole_multiplicity": all(
            rank <= multiplicity for rank, multiplicity in zip(ranks, model.clustered_multiplicities)
        ),
        "N2_double_pole_rank_one_control": bool(
            n != 2 or (
                len(model.poles) == 1
                and model.clustered_multiplicities == (2,)
                and model.residue_ranks == (1,)
                and model.realization_A.shape[0] == 1
                and qdim == 2
            )
        ),
        "clustered_multiplicities": list(model.clustered_multiplicities),
        "maximum_transfer_relative_error": max(transfer_errors, default=0.0),
        "maximum_minimal_realization_relative_error": max(factor_errors, default=0.0),
        "maximum_kernel_relative_error": max(kernel_errors, default=0.0),
        "maximum_moment_relative_error": max(moment_errors, default=0.0),
        "maximum_real_axis_imaginary_ratio": max(real_axis_imaginary, default=0.0),
        "maximum_conjugate_pole_error_over_scale": conjugate_pole_error,
        "maximum_conjugate_residue_error_over_global_scale": conjugate_error,
        "residue_sum_K0_relative_error": residue_sum_error,
    }


def run_endpoint_pole_residue_audit(profile: str = "deep") -> dict[str, Any]:
    """Audit exact pole/residue closure and minimality for the endpoint map."""
    if profile not in ("fast", "deep"):
        raise ValueError("profile must be 'fast' or 'deep'")
    if profile == "deep":
        ns = tuple(range(2, 9))
        deltas = (2.0, 6.0, 10.0)
        gammas = (0.01, 0.2, 1.0)
    else:
        ns = (2, 3, 4, 8)
        deltas = (6.0,)
        gammas = (0.01, 0.2)

    rows = []
    for n in ns:
        for delta in ((6.0,) if n == 2 else deltas):
            for gamma in gammas:
                rows.append(_audit_case(n, delta, gamma, 1.0))

    max_transfer = max(row["maximum_transfer_relative_error"] for row in rows)
    max_factor = max(row["maximum_minimal_realization_relative_error"] for row in rows)
    max_kernel = max(row["maximum_kernel_relative_error"] for row in rows)
    max_moment = max(row["maximum_moment_relative_error"] for row in rows)
    max_real_imag = max(row["maximum_real_axis_imaginary_ratio"] for row in rows)
    max_conjugate = max(row["maximum_conjugate_residue_error_over_global_scale"] for row in rows)
    max_residue_sum = max(row["residue_sum_K0_relative_error"] for row in rows)
    min_visible_ratio = min(row["minimum_residue_norm_over_maximum"] for row in rows)
    max_condition = max(row["eigenvector_condition"] for row in rows)
    max_eigenpair_residual = max(row["eigenpair_residual"] for row in rows)

    assertions = {
        "covers_N2_through_N8": set(ns) == set(range(2, 9)) if profile == "deep" else set(ns).issuperset({2, 3, 4, 8}),
        "all_Q_generators_have_stable_poles": all(row["all_pole_real_parts_negative"] for row in rows),
        "all_poles_are_input_output_visible_above_numerical_floor": all(
            row["input_output_visible_pole_count"] == row["distinct_pole_count"]
            and row["minimum_residue_norm_over_maximum"] > 1e-14
            for row in rows
        ),
        "all_generic_pole_residues_are_rank_one": all(row["all_simple_pole_residues_rank_one"] for row in rows),
        "grouped_residue_ranks_respect_multiplicity": all(row["residue_ranks_within_pole_multiplicity"] for row in rows),
        "minimal_realization_order_equals_McMillan_degree": all(
            row["minimal_realization_order"] == row["McMillan_degree"]
            for row in rows
        ),
        "generic_N_ge_3_has_no_order_reduction": all(
            row["McMillan_degree"] == row["Q_dimension"] for row in rows if row["N"] >= 3
        ),
        "N2_double_pole_has_one_dark_internal_direction": all(
            row["N2_double_pole_rank_one_control"] for row in rows if row["N"] == 2
        ),
        "complex_frequency_transfer_matches_direct_schur_solve": max_transfer < 1e-9,
        "factorized_minimal_realization_matches_direct_schur_solve": max_factor < 1e-9,
        "time_kernel_matches_direct_matrix_exponential": max_kernel < 1e-9,
        "first_four_kernel_moments_match": max_moment < 1e-9,
        "real_frequency_endpoint_operator_is_real": max_real_imag < 1e-10,
        "conjugate_pole_residue_pairing_holds": max_conjugate < 1e-8,
        "sum_of_residues_equals_K0": max_residue_sum < 1e-9,
        "eigenbases_are_well_conditioned": max_condition < 1e6,
        "eigenpair_residuals_are_small": max_eigenpair_residual < 1e-10,
    }
    return {
        "record": "MFPT_ENDPOINT_POLE_MATRIX_RESIDUE_REALIZATION",
        "profile": profile,
        "definition": {
            "exact_endpoint_operator": "L_eff(s)=L_PP+L_PQ(sI-L_QQ)^(-1)L_QP",
            "partial_fraction_form": "L_eff(s)=L_PP+sum_lambda R_lambda/(s-lambda)",
            "residue": "R_lambda=L_PQ r_lambda l_lambda^dagger L_QP/(l_lambda^dagger r_lambda) for a simple pole; exact repeated semisimple poles are grouped by their spectral projector",
            "time_kernel": "K(t)=sum_lambda exp(lambda*t) R_lambda",
            "minimal_realization": "McMillan degree=sum_lambda rank(R_lambda); each residue is SVD-factorized into a pole block with matching input/output factors",
            "scope": "diagonalizable Q blocks with numerically separated poles; Jordan/near-collision cases explicitly rejected and require higher-order Laurent residues",
        },
        "scan": {
            "N_values": list(ns),
            "Delta_over_J_values": list(deltas),
            "gamma_over_J_values": list(gammas),
            "sink_rule": "kappa=gamma/2",
            "endpoint_dimension": 2,
            "Q_dimension": "N^2-2",
            "complex_frequency_samples": [
                "0",
                "0.37+0.19i",
                "-0.61+0.43i",
                "3i",
                "5+1.1i",
                "dominant_pole+0.013*scale*(1+0.37i)",
            ],
            "kernel_times_over_1_over_J": [0.0, 0.1, 1.0, 3.0],
            "cases": len(rows),
        },
        "summary": {
            "case_count": len(rows),
            "total_Q_dimension": int(sum(row["Q_dimension"] for row in rows)),
            "total_visible_pole_count": int(sum(row["input_output_visible_pole_count"] for row in rows)),
            "total_McMillan_degree": int(sum(row["McMillan_degree"] for row in rows)),
            "minimum_visible_residue_ratio": min_visible_ratio,
            "maximum_eigenvector_condition": max_condition,
            "maximum_eigenpair_residual": max_eigenpair_residual,
            "maximum_transfer_relative_error": max_transfer,
            "maximum_minimal_realization_relative_error": max_factor,
            "maximum_kernel_relative_error": max_kernel,
            "maximum_moment_relative_error": max_moment,
            "maximum_real_axis_imaginary_ratio": max_real_imag,
            "maximum_conjugate_residue_error_over_global_scale": max_conjugate,
            "maximum_residue_sum_K0_relative_error": max_residue_sum,
        },
        "case_rows": rows,
        "assertions": assertions,
    }


if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=("fast", "deep"), default="deep")
    args = parser.parse_args()
    audit = run_endpoint_pole_residue_audit(args.profile)
    print(json.dumps(audit, ensure_ascii=False, indent=2, sort_keys=True))
    raise SystemExit(0 if all(audit["assertions"].values()) else 1)
