"""Exact population/coherence Schur operator and time-domain memory kernel.

The transient Liouvillian is partitioned into population (P) and coherence (Q)
sectors. No adiabatic or pairwise-coherence approximation is used here.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import eigvals, expm

POP = np.array([0, 5, 10, 15], dtype=int)
COH = np.array([i for i in range(16) if i not in set(POP)], dtype=int)


def split_blocks(liouvillian: np.ndarray):
    """Return L_PP, L_PQ, L_QP, L_QQ in the fixed column-vectorization basis."""
    L = np.asarray(liouvillian, dtype=complex)
    if L.shape != (16, 16):
        raise ValueError("Expected the 16x16 four-site transient Liouvillian.")
    return (
        L[np.ix_(POP, POP)],
        L[np.ix_(POP, COH)],
        L[np.ix_(COH, POP)],
        L[np.ix_(COH, COH)],
    )


def sigma(liouvillian: np.ndarray, s: complex) -> np.ndarray:
    """Exact frequency-dependent self-energy Sigma(s)."""
    _, Lpq, Lqp, Lqq = split_blocks(liouvillian)
    A = complex(s) * np.eye(len(COH), dtype=complex) - Lqq
    return Lpq @ np.linalg.solve(A, Lqp)


def effective_population_operator(liouvillian: np.ndarray, s: complex) -> np.ndarray:
    """Exact Laplace-domain population operator L_eff(s)=L_PP+Sigma(s)."""
    Lpp, _, _, _ = split_blocks(liouvillian)
    return Lpp + sigma(liouvillian, s)


def memory_kernel(liouvillian: np.ndarray, t: float) -> np.ndarray:
    """Exact 4x4 Mori-Zwanzig memory kernel K(t)."""
    if t < 0:
        raise ValueError("Memory-kernel time must be nonnegative.")
    _, Lpq, Lqp, Lqq = split_blocks(liouvillian)
    return Lpq @ expm(Lqq * float(t)) @ Lqp


def memory_kernel_diagnostics(liouvillian: np.ndarray) -> dict:
    """Norm-based memory diagnostics relative to the full-system decay clock.

    lambda_full = -max Re eig(L) defines tau_full=1/lambda_full.
    The reported tail ratios are ||K(x*tau_full)||_2 / ||K(0)||_2.
    epsilon_sigma measures the change of Sigma at the same slow Laplace scale.
    """
    L = np.asarray(liouvillian, dtype=complex)
    _, Lpq, Lqp, Lqq = split_blocks(L)

    lambda_full = -float(np.max(eigvals(L).real))
    lambda_coherence = -float(np.max(eigvals(Lqq).real))
    if lambda_full <= 0 or lambda_coherence <= 0:
        raise ValueError("Full and coherence blocks must be strictly stable.")

    sigma0 = Lpq @ np.linalg.solve(-Lqq, Lqp)
    sigma_slow = Lpq @ np.linalg.solve(
        lambda_full * np.eye(len(COH), dtype=complex) - Lqq, Lqp
    )
    sigma0_norm = float(np.linalg.norm(sigma0, 2))
    if sigma0_norm == 0.0:
        raise ZeroDivisionError("Sigma(0) has zero norm; relative response undefined.")
    epsilon_sigma = float(np.linalg.norm(sigma_slow - sigma0, 2) / sigma0_norm)

    K0 = Lpq @ Lqp
    K0_norm = float(np.linalg.norm(K0, 2))
    if K0_norm == 0.0:
        raise ZeroDivisionError("K(0) has zero norm; relative kernel tail undefined.")

    tau_full = 1.0 / lambda_full
    tail = {}
    for multiple in (0.1, 1.0, 3.0):
        Kt = Lpq @ expm(Lqq * (multiple * tau_full)) @ Lqp
        tail[f"{multiple:g}"] = float(np.linalg.norm(Kt, 2) / K0_norm)

    return {
        "lambda_full": float(lambda_full),
        "lambda_coherence": float(lambda_coherence),
        "lambda_coherence_over_full": float(lambda_coherence / lambda_full),
        "epsilon_sigma_at_full_gap": epsilon_sigma,
        "sigma0_norm2": sigma0_norm,
        "K0_norm2": K0_norm,
        "kernel_norm_ratio_at_0p1_tau_full": tail["0.1"],
        "kernel_norm_ratio_at_1_tau_full": tail["1"],
        "kernel_norm_ratio_at_3_tau_full": tail["3"],
    }
