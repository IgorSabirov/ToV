"""Formal persistent MFPT threshold for the static two-level Feshbach surrogate.

Full model: N-site single-excitation chain with onsite (0, Delta, ..., Delta, 0),
uniform nearest-neighbour J, local site-basis pure dephasing gamma and terminal
sink kappa. The comparator is the E=0 Hilbert-space Feshbach Hamiltonian on the
two endpoints, with endpoint dephasing and sink added after reduction.

The threshold is the final persistent 10%-accuracy tail of the MFPT ratio.
A high-gamma asymptotic no-go test is exact for fixed positive kappa.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq

from two_level_limit_scan import build_chain_liouvillian


DEFAULT_EPSILON = 0.10


def chebyshev_u(n: int, x: float) -> float:
    """Chebyshev polynomial U_n(x), evaluated by its three-term recurrence."""
    if n < 0:
        raise ValueError("n must be nonnegative")
    if n == 0:
        return 1.0
    u0, u1 = 1.0, 2.0 * float(x)
    for _ in range(2, n + 1):
        u0, u1 = u1, 2.0 * float(x) * u1 - u0
    return float(u1)


def mediator_determinant(n_mediators: int, delta: float, J: float) -> float:
    """D_m=det(Delta I_m + J A_m)=J^m U_m(Delta/(2J))."""
    if n_mediators < 0:
        raise ValueError("n_mediators must be nonnegative")
    return float(J ** n_mediators * chebyshev_u(n_mediators, delta / (2.0 * J)))


def feshbach_endpoint_coupling(n: int, delta: float, J: float) -> float:
    """Return |J_F| for the static E=0 endpoint Feshbach Hamiltonian.

    The formula is J_F=J^(m+1)/|D_m|=J/|U_m|, m=N-2. A zero D_m means
    that E=0 lies in the mediator spectrum and the static elimination is singular.
    """
    if n < 2 or J <= 0 or not np.isfinite(delta) or not np.isfinite(J):
        raise ValueError("Require N>=2, finite Delta and J>0")
    if n == 2:
        return float(J)
    u_value = chebyshev_u(n - 2, delta / (2.0 * J))
    if abs(u_value) <= 1e-14 * max(1.0, abs(delta / J) ** (n - 2)):
        raise ZeroDivisionError("E=0 Feshbach elimination is singular: U_(N-2)=0")
    return float(J / abs(u_value))


def mfpt_from_liouvillian(L: np.ndarray, n: int) -> float:
    """Exact transient MFPT from |0><0| using column-major vectorization."""
    b = np.zeros(n * n, dtype=complex)
    b[0] = 1.0
    x = solve(-np.asarray(L, dtype=complex), b, assume_a="gen")
    rho_int = x.reshape((n, n), order="F")
    value = float(np.trace(rho_int).real)
    if not np.isfinite(value) or value <= 0:
        raise ArithmeticError(f"Invalid MFPT: {value}")
    return value


def mfpt_full(n: int, delta: float, J: float, gamma: float, kappa: float) -> float:
    if gamma <= 0 or kappa <= 0:
        raise ValueError("gamma and kappa must be positive")
    _, L = build_chain_liouvillian(n, delta, gamma, kappa, J)
    return mfpt_from_liouvillian(L, n)


def mfpt_two_level_feshbach(n: int, delta: float, J: float,
                            gamma: float, kappa: float) -> float:
    """Exact two-site Lindblad MFPT after static E=0 Hilbert Feshbach reduction.

    Reflection symmetry makes the two endpoint diagonal entries of H_F equal.
    Their common shift is dynamically irrelevant. The two-site coherence width
    is gamma+kappa/2, hence T_2F=(gamma+kappa/2)/(2 J_F^2)+2/kappa.
    """
    if gamma <= 0 or kappa <= 0:
        raise ValueError("gamma and kappa must be positive")
    jf = feshbach_endpoint_coupling(n, delta, J)
    return float((gamma + kappa / 2.0) / (2.0 * jf * jf) + 2.0 / kappa)


def mfpt_ratio(n: int, delta: float, J: float, gamma: float, kappa: float) -> float:
    return mfpt_full(n, delta, J, gamma, kappa) / mfpt_two_level_feshbach(
        n, delta, J, gamma, kappa
    )


def high_dephasing_ratio(n: int, delta: float, J: float) -> float:
    """Exact gamma->infinity limit of T_N/T_2F for fixed finite kappa>0.

    T_N ~ N(N-1) gamma/(4 J^2), T_2F ~ gamma/(2 J_F^2), so
    R_inf=N(N-1) J_F^2/(2 J^2)=N(N-1)/(2 U_(N-2)^2).
    """
    if n < 2 or J <= 0:
        raise ValueError("Require N>=2 and J>0")
    u_value = chebyshev_u(n - 2, delta / (2.0 * J))
    if abs(u_value) <= 1e-14 * max(1.0, abs(delta / J) ** (n - 2)):
        raise ZeroDivisionError("E=0 Feshbach elimination is singular: U_(N-2)=0")
    return float(n * (n - 1) / (2.0 * u_value * u_value))


def _crossings(n: int, delta: float, J: float, kappa: float,
               gamma_grid: np.ndarray, ratio_grid: np.ndarray,
               level: float) -> list[dict[str, float]]:
    residual = ratio_grid - level
    roots: list[dict[str, float]] = []
    for i in range(len(gamma_grid) - 1):
        if residual[i] == 0.0:
            root = float(gamma_grid[i])
        elif residual[i] * residual[i + 1] < 0.0:
            lo, hi = math.log10(float(gamma_grid[i])), math.log10(float(gamma_grid[i + 1]))
            root = float(10.0 ** brentq(
                lambda x: mfpt_ratio(n, delta, J, 10.0 ** x, kappa) - level,
                lo, hi, xtol=1e-12, rtol=1e-13,
            ))
        else:
            continue
        roots.append({"gamma": root, "level": float(level)})
    return roots


def persistent_gamma_threshold(
    n: int,
    delta: float,
    J: float,
    kappa: float,
    *,
    epsilon: float = DEFAULT_EPSILON,
    gamma_min: float | None = None,
    gamma_max: float | None = None,
    grid_points: int = 1201,
) -> dict[str, Any]:
    """Estimate the final persistent MFPT-accuracy threshold.

    Mathematical definition:
      gamma_thr = inf{g>=0: |T_N(gamma)/T_2F(gamma)-1| <= epsilon
                             for every gamma>=g}.
    If the high-dephasing limit is outside the tolerance band, gamma_thr=+inf.

    For a finite value, boundary crossings in the scanned log interval are
    refined by Brent. The result is a numerical root estimate, not a rigorous
    continuum certificate around unsearched tangencies. Exact asymptotic
    exclusion, when applicable, does not depend on the finite scan.
    """
    if n < 2 or J <= 0 or kappa <= 0 or epsilon <= 0 or epsilon >= 1:
        raise ValueError("Require N>=2, J,kappa>0 and 0<epsilon<1")
    r_inf = high_dephasing_ratio(n, delta, J)
    lower, upper = 1.0 - epsilon, 1.0 + epsilon
    if n == 2:
        return {
            "N": 2, "Delta": float(delta), "J": float(J), "kappa": float(kappa),
            "epsilon": float(epsilon), "ratio_definition": "T_full_N / T_static_E0_Feshbach_2",
            "high_dephasing_ratio": 1.0, "high_dephasing_band": [lower, upper],
            "high_dephasing_condition": True, "status": "EXACT_TWO_LEVEL_IDENTICAL",
            "gamma_thr": 0.0, "reason": "N=2 has no eliminated mediator sector; full and comparator generators are identical.",
            "crossings": [],
        }
    result_base = {
        "N": int(n), "Delta": float(delta), "J": float(J), "kappa": float(kappa),
        "epsilon": float(epsilon), "ratio_definition": "T_full_N / T_static_E0_Feshbach_2",
        "high_dephasing_ratio": r_inf,
        "high_dephasing_band": [lower, upper],
        "high_dephasing_condition": bool(lower < r_inf < upper),
    }
    on_lower_boundary = math.isclose(r_inf, lower, rel_tol=0.0, abs_tol=1e-12)
    on_upper_boundary = math.isclose(r_inf, upper, rel_tol=0.0, abs_tol=1e-12)
    if (r_inf < lower and not on_lower_boundary) or (r_inf > upper and not on_upper_boundary):
        return {
            **result_base,
            "status": "NO_FINITE_PERSISTENT_THRESHOLD_ASYMPTOTIC_MISMATCH",
            "gamma_thr": math.inf,
            "reason": "The exact gamma->infinity MFPT ratio is outside the declared accuracy band.",
            "crossings": [],
        }
    boundary_asymptotic = None
    if math.isclose(r_inf, lower, rel_tol=0.0, abs_tol=1e-12) or math.isclose(
        r_inf, upper, rel_tol=0.0, abs_tol=1e-12
    ):
        from asymptotic_boundary_frequency_audit import (
            boundary_tail_side,
            ratio_high_gamma_coefficients,
        )

        boundary_target = lower if math.isclose(
            r_inf, lower, rel_tol=0.0, abs_tol=1e-12
        ) else upper
        coeff = ratio_high_gamma_coefficients(n, delta, J, kappa)
        tail_side = boundary_tail_side(
            boundary_target, coeff["c1_over_J"], coeff["c2_over_J2"]
        )
        boundary_asymptotic = {
            "target": boundary_target,
            "c1_over_J": coeff["c1_over_J"],
            "c2_over_J2": coeff["c2_over_J2"],
            "tail_side": tail_side,
        }
        if tail_side.startswith("OUTSIDE"):
            return {
                **result_base,
                "high_dephasing_tail_exists": False,
                "boundary_asymptotic": boundary_asymptotic,
                "status": "NO_FINITE_PERSISTENT_THRESHOLD_BOUNDARY_ASYMPTOTIC_MISMATCH",
                "gamma_thr": math.inf,
                "reason": (
                    "The leading limit lies on a tolerance boundary, but the "
                    "first nonzero correction approaches from outside."
                ),
                "crossings": [],
            }
        if tail_side.startswith("UNRESOLVED"):
            return {
                **result_base,
                "high_dephasing_tail_exists": None,
                "boundary_asymptotic": boundary_asymptotic,
                "status": "BOUNDARY_ASYMPTOTIC_UNRESOLVED_HIGHER_ORDER_REQUIRED",
                "gamma_thr": math.nan,
                "reason": "Both c1 and c2 vanish; higher asymptotic order is required.",
                "crossings": [],
            }
        boundary_status = "BOUNDARY_ASYMPTOTIC_APPROACH_FROM_INSIDE"
        result_base = {
            **result_base,
            "high_dephasing_tail_exists": True,
            "boundary_asymptotic": boundary_asymptotic,
        }
    else:
        boundary_status = "NUMERICAL_PERSISTENT_TAIL_ESTIMATE"
        result_base = {
            **result_base,
            "high_dephasing_tail_exists": True,
            "boundary_asymptotic": None,
        }

    scale = max(abs(delta), J, kappa)
    lo = float(gamma_min if gamma_min is not None else scale * 1e-8)
    hi = float(gamma_max if gamma_max is not None else scale * 1e5)
    if lo <= 0 or hi <= lo or grid_points < 101:
        raise ValueError("Require 0<gamma_min<gamma_max and at least 101 grid points")

    # Expand upper boundary until the sampled endpoint is inside the band and
    # sufficiently close to the analytically known high-gamma limit.
    expansions = 0
    while expansions < 8:
        r_hi = mfpt_ratio(n, delta, J, hi, kappa)
        margin = min(r_inf - lower, upper - r_inf)
        if lower <= r_hi <= upper and abs(r_hi - r_inf) < max(1e-7, margin * 0.02):
            break
        hi *= 10.0
        expansions += 1
    else:
        return {
            **result_base,
            "status": "UPPER_SCAN_NOT_ASYMPTOTICALLY_RESOLVED",
            "gamma_thr": math.nan,
            "gamma_scan": [lo, hi / 10.0],
            "last_ratio": float(r_hi),
            "crossings": [],
        }

    gamma_grid = np.logspace(math.log10(lo), math.log10(hi), grid_points)
    ratio_grid = np.array([mfpt_ratio(n, delta, J, float(g), kappa) for g in gamma_grid])
    crossings = _crossings(n, delta, J, kappa, gamma_grid, ratio_grid, lower)
    crossings += _crossings(n, delta, J, kappa, gamma_grid, ratio_grid, upper)
    crossings.sort(key=lambda x: x["gamma"])

    good = (ratio_grid >= lower) & (ratio_grid <= upper)
    if not bool(good[-1]):
        raise AssertionError("Expanded scan endpoint should lie inside the asymptotic band")
    if crossings:
        threshold = float(crossings[-1]["gamma"])
        probe = min(hi, threshold * (1.0 + 1e-5) + 1e-12 * scale)
        probe_ratio = mfpt_ratio(n, delta, J, probe, kappa)
        if not lower <= probe_ratio <= upper:
            raise AssertionError("Largest refined boundary root is not the final entry into the band")
    elif bool(np.all(good)):
        threshold = 0.0
    else:
        raise AssertionError("No crossing found although the low-gamma scan begins outside the band")

    tail_start = int(np.searchsorted(gamma_grid, threshold, side="left"))
    return {
        **result_base,
        "status": boundary_status,
        "gamma_thr": threshold,
        "gamma_scan": [lo, hi],
        "scan_points": int(grid_points),
        "upper_scan_expansions": expansions,
        "last_ratio": float(ratio_grid[-1]),
        "last_ratio_minus_asymptote": float(ratio_grid[-1] - r_inf),
        "crossings": crossings,
        "grid_tail_inside_band": bool(np.all(good[tail_start:])),
    }


def threshold_asymptotic_audit() -> dict[str, Any]:
    """Compact no-go/tuned-reference table for N=2..8."""
    cases = []
    for n in range(2, 9):
        r_inf = high_dephasing_ratio(n, 6.0, 1.0)
        cases.append({
            "N": n, "Delta_over_J": 6.0,
            "high_dephasing_ratio": r_inf,
            "within_10pct_tail_band": bool(0.9 < r_inf < 1.1),
        })
    return {
        "record": "MFPT_TWO_LEVEL_PERSISTENT_THRESHOLD_FORMAL",
        "epsilon": 0.10,
        "high_dephasing_no_go_cases_Delta_over_J_6": cases,
        "asymptotic_tuned_controls": [
            {"N": 3, "Delta_over_J": math.sqrt(3.0)},
            {"N": 4, "Delta_over_J": math.sqrt(1.0 + math.sqrt(6.0))},
        ],
        "definition": "inf{g>=0: for every gamma>=g, abs(T_N/T_2F-1)<=epsilon}",
        "caveat": "At exact R_inf=1±epsilon boundaries, c1/gamma decides the one-sided approach; if c1=0, c2/gamma^2 decides. If both vanish, higher order is required.",
    }
