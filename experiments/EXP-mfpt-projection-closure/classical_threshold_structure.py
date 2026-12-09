#!/usr/bin/env python3
"""Controlled-profile and singular-limit audit for the four-site MFPT experiment.

The quantum and classical solvers are injected by check.py.  This module does
not duplicate the Lindblad generator.  It tests positional detuning effects,
the validity of pairwise sink broadening, and weak-/strong-sink limits.
"""
from __future__ import annotations

import csv
import io
import json
import math
from pathlib import Path
from typing import Any, Callable

import numpy as np
from scipy.optimize import brentq, minimize_scalar

J0 = 0.25
KAPPA0 = 1.0
GAMMA_MIN = 1e-10
GAMMA_MAX = 1e5
GRID_POINTS = 1001
TOL = 0.10


def detuning_vector(dets: tuple[float, float]) -> tuple[float, float, float]:
    d1, d2 = map(float, dets)
    return (d1, d2 - d1, -d2)


def weighted_detuning(dets: tuple[float, float]) -> float:
    return float(sum((i + 1) * d * d for i, d in enumerate(detuning_vector(dets))))


def _roots(grid: np.ndarray, values: np.ndarray, level: float,
           value_at_log: Callable[[float], float]) -> list[float]:
    ix = np.flatnonzero((values[:-1] - level) * (values[1:] - level) < 0)
    out = []
    for i in ix:
        lo, hi = math.log10(float(grid[i])), math.log10(float(grid[i + 1]))
        z = brentq(lambda x: value_at_log(x) - level, lo, hi,
                   xtol=1e-13, rtol=1e-14)
        out.append(float(10.0 ** z))
    return out


def _threshold(value: Callable[[float], float], points: int = GRID_POINTS) -> dict[str, Any]:
    grid = np.logspace(math.log10(GAMMA_MIN), math.log10(GAMMA_MAX), points)
    values = np.asarray([value(float(g)) for g in grid], dtype=float)
    good = np.abs(values - 1.0) < TOL
    tail = np.logical_and.accumulate(good[::-1])[::-1]
    candidates = np.flatnonzero(tail)
    if not len(candidates):
        raise ArithmeticError("No persistent 10% tail on the declared gamma interval")
    i = int(candidates[0])
    r09 = _roots(grid, values, 0.9, lambda z: value(10.0 ** z))
    r11 = _roots(grid, values, 1.1, lambda z: value(10.0 ** z))
    if i == 0:
        root, boundary = float(grid[0]), "lower_scan_boundary"
    elif values[i - 1] < 0.9 <= values[i]:
        root = min(r09, key=lambda x: abs(math.log(x / grid[i])))
        boundary = "ratio_equals_0.9"
    elif values[i - 1] > 1.1 >= values[i]:
        root = min(r11, key=lambda x: abs(math.log(x / grid[i])))
        boundary = "ratio_equals_1.1"
    else:
        raise ArithmeticError("Persistent-tail entry is not bracketed by a 0.9/1.1 root")
    return {
        "threshold": float(root), "boundary": boundary,
        "ratio_at_threshold": float(value(root)),
        "grid_tail_pass": bool(np.all(good[i:])),
        "max_error_after_tail": float(np.max(np.abs(values[i:] - 1.0))),
        "crossings_0p9": r09, "crossings_1p1": r11,
    }


def _first_root(value: Callable[[float], float], level: float,
                points: int = GRID_POINTS) -> float:
    grid = np.logspace(math.log10(GAMMA_MIN), math.log10(GAMMA_MAX), points)
    vals = np.asarray([value(float(g)) for g in grid])
    roots = _roots(grid, vals, level, lambda z: value(10.0 ** z))
    if not roots:
        raise ArithmeticError(f"No crossing at level {level}")
    return roots[0]


def terminal_rate_gamma0(d3: float, kappa: float) -> dict[str, float]:
    """Unique positive root of k3_sink/k3_bare=1.1.

    For a=kappa/2, the equation is
    .1*g^3 + 1.2*a*g^2 + (1.1*a^2 + .1*d3^2)*g - a*d3^2 = 0.
    """
    d3, a = abs(float(d3)), float(kappa) / 2.0
    if d3 <= 0 or kappa <= 0:
        raise ValueError("Require |d3|>0 and kappa>0")
    coef = [0.1, 1.2*a, 1.1*a*a + 0.1*d3*d3, -a*d3*d3]
    roots = np.roots(coef)
    pos = [float(x.real) for x in roots if abs(float(x.imag)) < 1e-9 and x.real > 0]
    if len(pos) != 1:
        raise ArithmeticError(f"Expected one positive cubic root, got {roots}")
    return {"gamma0": pos[0], "cubic_residual": abs(float(np.polyval(coef, pos[0]))),
            "gamma0_over_kappa": pos[0] / kappa}


def _secular_data(dets: tuple[float, float], n: int, J: float,
                  source: int, sink: int) -> dict[str, Any]:
    onsite = [0.0, *map(float, dets)]
    if len(onsite) == n - 1:
        onsite.append(0.0)
    if len(onsite) != n:
        raise ValueError("Expected n-2 internal onsite energies")
    H = np.diag(onsite)
    for i in range(n - 1):
        H[i, i + 1] = H[i + 1, i] = J
    evals, U = np.linalg.eigh(H)
    prob = np.abs(U) ** 2
    C = prob.T @ prob
    return {"evals": evals, "D": C - np.eye(n),
            "p": prob[source, :], "q": prob[sink, :]}


def _secular_mfpt(data: dict[str, Any], c: float, sink_factor: float = 1.0) -> float:
    G = c * data["D"] - np.diag(sink_factor * data["q"])
    return float(np.sum(np.linalg.solve(-G, data["p"])))


def _small_kappa_limit(dets: tuple[float, float], J: float,
                       qsolve: Callable[..., float],
                       bare: Callable[..., float]) -> dict[str, Any]:
    data = _secular_data(dets, 4, J, 0, 3)
    W = weighted_detuning(dets)
    classical = lambda c: W / (2 * J * J * c) + 4.0
    ratio = lambda c: _secular_mfpt(data, c) / classical(c)
    grid = np.logspace(-4, 9, 1400)
    vals = np.asarray([ratio(float(c)) - 0.9 for c in grid])
    ix = np.flatnonzero(vals[:-1] * vals[1:] < 0)
    if not len(ix):
        raise ArithmeticError("No small-kappa secular threshold")
    cstar = float(brentq(lambda z: ratio(10.0**z) - 0.9,
                         math.log10(grid[ix[-1]]), math.log10(grid[ix[-1]+1]),
                         xtol=1e-13, rtol=1e-14))
    cstar = 10.0**cstar
    delta = detuning_vector(dets)
    Wsrc = delta[0]**2 + 2*delta[1]**2
    sink_limit = lambda c: (Wsrc/(2*J*J*c) +
                            3*delta[2]**2/(2*J*J*(c+0.5)) + 4.0)
    bare_limit = lambda c: W/(2*J*J*c) + 4.0
    cpred = _first_scalar_root(lambda c: sink_limit(c)/bare_limit(c), 0.9)
    finite_checks = []
    for kval in (1e-8, 1e-9, 1e-11):
        gfull = brentq(
            lambda g: qsolve(dets, g, J, kval)/bare(dets, g, J, kval)-0.9,
            0.5*cstar*kval, 2*cstar*kval, xtol=1e-14, rtol=1e-14
        )
        finite_checks.append({
            "kappa": float(kval),
            "gamma_over_kappa_full": float(gfull/kval),
            "relative_difference_from_secular_c_star": float(gfull/(kval*cstar)-1),
        })
    kval = 1e-8
    persistent = _threshold(lambda g: qsolve(dets, g, J, kval)/bare(dets, g, J, kval))
    gamma0 = terminal_rate_gamma0(abs(delta[2]), kval)["gamma0"]
    diagnostics = _secular_mode_diagnostics(
        data, cstar, _secular_mfpt(data, cstar),
        2.25*W/(2*J*J)
    )
    return {"dets": list(map(float,dets)), "weighted_W": W,
            "secular_c_star_quantum": cstar,
            "secular_c_pred_sink_vs_bare": cpred,
            "small_kappa_gamma0_over_kappa_limit": 5.0,
            "secular_mode_diagnostics": diagnostics,
            "small_kappa_finite_check": {
                "kappa": kval,
                "gamma_over_kappa_full": finite_checks[0]["gamma_over_kappa_full"],
                "relative_difference_from_secular_c_star":
                    finite_checks[0]["relative_difference_from_secular_c_star"],
                "persistent_tail_threshold": persistent["threshold"],
                "persistent_tail_boundary": persistent["boundary"],
                "persistent_tail_relative_difference_from_secular_c_star":
                    persistent["threshold"]/(kval*cstar)-1,
                "gamma0_over_kappa": gamma0/kval},
            "small_kappa_finite_checks": finite_checks}


def _first_scalar_root(fn: Callable[[float], float], level: float) -> float:
    grid = np.logspace(-5, 9, 1400)
    vals = np.asarray([fn(float(c))-level for c in grid])
    ix = np.flatnonzero(vals[:-1]*vals[1:] < 0)
    if not len(ix):
        raise ArithmeticError("No positive scalar root")
    i = int(ix[-1])
    return float(brentq(lambda z: fn(z)-level, grid[i], grid[i+1],
                         xtol=1e-13, rtol=1e-14))


def _large_kappa_limit(dets: tuple[float, float], J: float,
                       qsolve: Callable[..., float],
                       bare: Callable[..., float]) -> dict[str, Any]:
    data = _secular_data(dets, 3, J, 0, 2)
    W = weighted_detuning(dets)
    cq = lambda c: _secular_mfpt(data, c, sink_factor=4*J*J)
    cstar = _first_scalar_root(lambda c: cq(c)/(W/(2*J*J*c)), 0.9)
    finite_checks = []
    for kval in (1024.0, 2048.0, 4096.0):
        gfull = brentq(
            lambda g: qsolve(dets, g, J, kval)/bare(dets, g, J, kval)-0.9,
            0.5*cstar/kval, 2*cstar/kval, xtol=1e-14, rtol=1e-14
        )
        finite_checks.append({
            "kappa": float(kval),
            "kappa_gamma_full": float(kval*gfull),
            "relative_difference_from_secular_c_inf": float(kval*gfull/cstar-1),
        })
    delta = detuning_vector(dets)
    wsrc = delta[0]**2 + 2*delta[1]**2
    cpred = 1.8*delta[2]**2 - wsrc/15.0
    diagnostics = _secular_mode_diagnostics(
        data, cstar, cq(cstar), 0.6*W
    )
    return {"dets": list(map(float,dets)), "weighted_W": W,
            "secular_c_inf_quantum": cstar,
            "classical_sink_broadening_c_inf_prediction": cpred,
            "terminal_rate_gamma0_kappa_gamma0_coefficient": 20*delta[2]**2/11,
            "secular_mode_diagnostics": diagnostics,
            "large_kappa_finite_check": finite_checks[0],
            "large_kappa_finite_checks": finite_checks}


def _secular_mode_diagnostics(data: dict[str, Any], cstar: float,
                               mfpt_at_root: float,
                               uniform_mixing_c: float) -> dict[str, float]:
    """Mode-overlap diagnostics for a population secular generator."""
    q = np.asarray(data["q"], dtype=float)
    p = np.asarray(data["p"], dtype=float)
    dark = int(np.argmin(q))
    decay_eigenvalues = np.linalg.eigvalsh(-np.asarray(data["D"], dtype=float))
    positive = decay_eigenvalues[decay_eigenvalues > 1e-10]
    if not len(positive):
        raise ArithmeticError("Secular mixing generator has no positive relaxation gap")
    return {
        "minimum_sink_overlap": float(q[dark]),
        "source_overlap_of_min_sink_mode": float(p[dark]),
        "secular_relaxation_gap": float(np.min(positive)),
        "mfpt_at_c_star": float(mfpt_at_root),
        "uniform_mixing_c_prediction": float(uniform_mixing_c),
        "uniform_mixing_relative_error": float(uniform_mixing_c/cstar-1.0),
    }


def _profile_36_exact_three_site_zeno_S(c: float) -> float:
    """Exact rational secular MFPT for J=1/4 and onsite profile (0,3,6)."""
    c = float(c)
    return float(
        12.0*(36992.0*c*c + 670488.0*c + 28033.0)
        / ((8.0*c + 1.0)*(4624.0*c + 1.0))
    )


def _profile_36_exact_three_site_zeno_polynomial(c: float) -> float:
    """Numerator of S(c)*c/1080 - 0.9 for the profile (3,6)."""
    c = float(c)
    return float(((36992.0*c - 2325864.0)*c - 347159.0)*c - 81.0)


def run_classical_threshold_structure_audit(
    qsolve: Callable[..., float],
    bare: Callable[..., float],
    sink: Callable[..., float],
) -> dict[str, Any]:
    """Run controlled profiles, kappa sweep and two secular-limit derivations."""
    cache: dict[tuple, float] = {}
    def ratio(kind: str, dets: tuple[float,float], gamma: float, J: float, k: float) -> float:
        key=(kind, tuple(map(float,dets)), float(gamma), float(J), float(k))
        if key not in cache:
            if kind=="q": cache[key]=float(qsolve(dets,gamma,J,k))
            elif kind=="bare": cache[key]=float(bare(dets,gamma,J,k))
            else: cache[key]=float(sink(dets,gamma,J,k))
        return cache[key]

    def threshold_ratio(kind_num, kind_den, dets, J, k):
        return _threshold(lambda g: ratio(kind_num,dets,g,J,k)/ratio(kind_den,dets,g,J,k))

    fixed = []
    for d2, values in ((6.0,(1,2,3,4,5,5.5)),(3.0,(1,2,3,4,6))):
        for d1 in values:
            ds=(float(d1),float(d2)); th=threshold_ratio("q","bare",ds,J0,KAPPA0)
            delta=detuning_vector(ds)
            fixed.append({"d1":float(d1),"d2":float(d2),"bond_detunings":list(delta),
                          "abs_delta3":abs(delta[2]),"weighted_W":weighted_detuning(ds),
                          "gamma_thr":th["threshold"],"threshold_boundary":th["boundary"],
                          "grid_tail_pass":th["grid_tail_pass"]})

    fixed_by_profile = {
        (round(row["d1"], 10), round(row["d2"], 10)): row for row in fixed
    }
    matched_source_side_swaps = []
    for first, second in (
        ((1.0, 6.0), (5.0, 6.0)),
        ((2.0, 6.0), (4.0, 6.0)),
        ((1.0, 3.0), (2.0, 3.0)),
    ):
        left, right = fixed_by_profile[first], fixed_by_profile[second]
        dl, dr = left["bond_detunings"], right["bond_detunings"]
        same_abs_set = np.allclose(
            sorted(abs(x) for x in dl), sorted(abs(x) for x in dr),
            rtol=0.0, atol=1e-12
        )
        threshold_ratio_value = max(left["gamma_thr"], right["gamma_thr"]) / min(
            left["gamma_thr"], right["gamma_thr"]
        )
        matched_source_side_swaps.append({
            "profiles": [list(first), list(second)],
            "same_terminal_abs_detuning": abs(abs(dl[2])-abs(dr[2])) < 1e-12,
            "same_sorted_absolute_bond_detunings": bool(same_abs_set),
            "thresholds": [left["gamma_thr"], right["gamma_thr"]],
            "threshold_ratio_max_over_min": float(threshold_ratio_value),
        })

    perm=[]
    for label,ds0 in (("6_on_bond_0",(6,3)),("6_on_bond_1",(3,-3)),("6_on_bond_2",(3,6))):
        ds=tuple(map(float,ds0))
        delta=detuning_vector(ds); th=threshold_ratio("q","bare",ds,J0,KAPPA0)
        perm.append({"label":label,"d1":ds[0],"d2":ds[1],"bond_detunings":list(delta),
                     "sorted_abs_bond_detunings":sorted(abs(x) for x in delta),
                     "weighted_W":weighted_detuning(ds),"gamma_thr":th["threshold"],
                     "grid_tail_pass":th["grid_tail_pass"]})

    symmetric=[]
    for D in (2,3,4,5,6,8):
        ds=(D/2,D); th=threshold_ratio("q","bare",ds,J0,KAPPA0)
        symmetric.append({"abs_delta3":float(D),"d1":D/2,"d2":float(D),
                          "bond_detunings":list(detuning_vector(ds)),
                          "weighted_W":weighted_detuning(ds),"gamma_thr":th["threshold"]})

    kappas=(1e-4,1e-3,1e-2,.05,.25,.5,1,2,4,8,16,32,64,128,256,512,1024)
    krows=[]
    ds=(3.0,6.0)
    for k0 in kappas:
        k=float(k0)
        q_bare=threshold_ratio("q","bare",ds,J0,k)
        sink_bare=threshold_ratio("sink","bare",ds,J0,k)
        gamma_pred=_first_root(lambda g: ratio("sink",ds,g,J0,k)/ratio("bare",ds,g,J0,k),.9)
        gthr=q_bare["threshold"]
        q_over_sink=ratio("q",ds,gthr,J0,k)/ratio("sink",ds,gthr,J0,k)
        sink_over_bare=ratio("sink",ds,gthr,J0,k)/ratio("bare",ds,gthr,J0,k)
        krows.append({"kappa":k,
          "gamma0_terminal_rate_1p1":terminal_rate_gamma0(6,k)["gamma0"],
          "gamma_pred_sink_over_bare_0p9":gamma_pred,
          "gamma_sink_model_persistent_10pct":sink_bare["threshold"],
          "sink_persistent_boundary":sink_bare["boundary"],
          "gamma_thr_full_quantum_vs_bare":gthr,
          "gamma_thr_over_gamma_pred_0p9":gthr/gamma_pred,
          "Tq_over_Tsink_at_gamma_thr":q_over_sink,
          "Tsink_over_Tbare_at_gamma_thr":sink_over_bare,
          "factorization_residual_at_gamma_thr":q_over_sink*sink_over_bare-
            ratio("q",ds,gthr,J0,k)/ratio("bare",ds,gthr,J0,k),
          "full_quantum_grid_tail_pass":q_bare["grid_tail_pass"],
          "sink_grid_tail_pass":sink_bare["grid_tail_pass"]})

    profiles=((3.0,6.0),(6.0,3.0),(3.0,-3.0))
    small=[_small_kappa_limit(x,J0,
             lambda d,g,j,k:ratio("q",d,g,j,k),
             lambda d,g,j,k:ratio("bare",d,g,j,k)) for x in profiles]
    large=[_large_kappa_limit(x,J0,
             lambda d,g,j,k:ratio("q",d,g,j,k),
             lambda d,g,j,k:ratio("bare",d,g,j,k)) for x in profiles]

    # Exact algebraic closure for the (3,6) three-site Zeno secular branch.
    exact_c_36 = float(brentq(
        _profile_36_exact_three_site_zeno_polynomial, 60.0, 70.0,
        xtol=1e-13, rtol=1e-14
    ))
    data36_3 = _secular_data((3.0, 6.0), 3, J0, 0, 2)
    exact_test_c = (0.1, 1.0, 10.0, exact_c_36, 100.0, 1000.0)
    exact_residuals = [
        abs(_profile_36_exact_three_site_zeno_S(c)
            / _secular_mfpt(data36_3, c, sink_factor=4*J0*J0) - 1.0)
        for c in exact_test_c
    ]
    classical_c_36 = float(large[0]["classical_sink_broadening_c_inf_prediction"])
    secular_root_refinement = {
        "profile_36_exact_three_site_zeno": {
            "rational_S": (
                "12*(36992*c^2+670488*c+28033)/((8*c+1)*(4624*c+1))"
            ),
            "condition": "S(c)*c/1080 = 0.9",
            "cubic_coefficients_descending": [36992, -2325864, -347159, -81],
            "root": exact_c_36,
            "classical_sink_broadened_prediction": classical_c_36,
            "relative_quantum_classical_difference": exact_c_36/classical_c_36-1.0,
            "max_relative_error_against_eigenbasis_secular_solve": float(max(exact_residuals)),
            "test_points": list(exact_test_c),
        },
        "small_kappa_four_site": [
            {
                "dets": x["dets"],
                "c_star": x["secular_c_star_quantum"],
                "mode_diagnostics": x["secular_mode_diagnostics"],
                "finite_kappa_checks": x["small_kappa_finite_checks"],
            }
            for x in small
        ],
        "large_kappa_three_site": [
            {
                "dets": x["dets"],
                "c_star": x["secular_c_inf_quantum"],
                "classical_prediction": x["classical_sink_broadening_c_inf_prediction"],
                "mode_diagnostics": x["secular_mode_diagnostics"],
                "finite_kappa_checks": x["large_kappa_finite_checks"],
            }
            for x in large
        ],
    }

    high=[]
    offset=3*KAPPA0/(4*J0*J0)
    for g in (1e3,1e4,1e5):
        tq=ratio("q",ds,g,J0,KAPPA0)
        high.append({"gamma":g,
          "Tq_minus_Tbare":tq-ratio("bare",ds,g,J0,KAPPA0),
          "Tq_minus_Tsink":tq-ratio("sink",ds,g,J0,KAPPA0),
          "predicted_Tq_minus_Tbare_limit":offset})

    # Independent classical-generator check: the closed Tcl expression must
    # equal the MFPT of the corresponding four-state Pauli birth-death chain.
    def pauli_mfpt(dets: tuple[float, float], gamma: float, J: float,
                   kappa: float, broaden_sink: bool) -> float:
        delta = detuning_vector(dets)
        widths = (gamma, gamma, gamma + (kappa / 2.0 if broaden_sink else 0.0))
        rates = [
            2.0 * J * J * width / (width * width + d * d)
            for width, d in zip(widths, delta)
        ]
        generator = np.zeros((4, 4), dtype=float)
        for site in range(4):
            outgoing = 0.0
            if site > 0:
                generator[site, site - 1] = rates[site - 1]
                outgoing += rates[site - 1]
            if site < 3:
                generator[site, site + 1] = rates[site]
                outgoing += rates[site]
            if site == 3:
                outgoing += kappa
            generator[site, site] = -outgoing
        source = np.zeros(4, dtype=float)
        source[0] = 1.0
        occupation = np.linalg.solve(-generator, source)
        return float(np.sum(occupation))

    pauli_rows = []
    for theta in (30.0, 60.0, 90.0):
        angle = math.radians(theta)
        norm = math.sqrt(54.0)
        e1 = np.asarray((1.0, -1.0, 0.0)) / math.sqrt(2.0)
        e2 = np.asarray((1.0, 1.0, -2.0)) / math.sqrt(6.0)
        delta = norm * (math.cos(angle) * e1 + math.sin(angle) * e2)
        dets = (float(delta[0]), float(delta[0] + delta[1]))
        for gamma in (0.01, 1.0):
            for broaden_sink in (False, True):
                formula = ratio(
                    "sink" if broaden_sink else "bare",
                    dets, gamma, J0, KAPPA0
                )
                matrix = pauli_mfpt(dets, gamma, J0, KAPPA0, broaden_sink)
                pauli_rows.append({
                    "theta_deg": theta,
                    "dets": [float(x) for x in dets],
                    "gamma": gamma,
                    "sink_broadened": broaden_sink,
                    "formula_mfpt": formula,
                    "pauli_matrix_mfpt": matrix,
                    "relative_residual": abs(matrix - formula) / abs(formula),
                })

    # The small-gamma coefficient is the weighted quadratic detuning W.
    small_gamma_rows = []
    for theta in (30.0, 60.0, 90.0):
        angle = math.radians(theta)
        norm = math.sqrt(54.0)
        e1 = np.asarray((1.0, -1.0, 0.0)) / math.sqrt(2.0)
        e2 = np.asarray((1.0, 1.0, -2.0)) / math.sqrt(6.0)
        delta = norm * (math.cos(angle) * e1 + math.sin(angle) * e2)
        dets = (float(delta[0]), float(delta[0] + delta[1]))
        W = weighted_detuning(dets)
        scaled_classical = (
            2.0 * J0 * J0 * 1e-6 * ratio("bare", dets, 1e-6, J0, KAPPA0)
        )
        small_gamma_rows.append({
            "theta_deg": theta,
            "bond_detunings": [float(x) for x in delta],
            "weighted_W": W,
            "scaled_Tcl": float(scaled_classical),
            "relative_difference_from_W": abs(scaled_classical - W) / W,
        })

    # delta1/delta2 has a coordinate pole at theta=60 degrees; the physical
    # Hamiltonian and full MFPT remain finite and smooth through that point.
    pole_rows = []
    for theta in (59.0, 59.9, 60.0, 60.1, 61.0):
        angle = math.radians(theta)
        norm = math.sqrt(54.0)
        e1 = np.asarray((1.0, -1.0, 0.0)) / math.sqrt(2.0)
        e2 = np.asarray((1.0, 1.0, -2.0)) / math.sqrt(6.0)
        delta = norm * (math.cos(angle) * e1 + math.sin(angle) * e2)
        dets = (float(delta[0]), float(delta[0] + delta[1]))
        q_coordinate = (
            float(delta[0] / delta[1]) if abs(float(delta[1])) > 1e-12
            else None
        )
        pole_rows.append({
            "theta_deg": theta,
            "bond_detunings": [float(x) for x in delta],
            "delta1_over_delta2": q_coordinate,
            "Tq_gamma_0p01": float(qsolve(dets, 0.01, J0, KAPPA0)),
        })
    pole_mfpts = [row["Tq_gamma_0p01"] for row in pole_rows]
    pole_adjacent_relative_jumps = [
        abs(pole_mfpts[i + 1] - pole_mfpts[i])
        / (0.5 * (pole_mfpts[i + 1] + pole_mfpts[i]))
        for i in range(len(pole_mfpts) - 1)
    ]

    # Global energy reversal H -> -H is a symmetry of the full MFPT.
    # Reflecting only the middle bond difference is a different profile and
    # is retained as a negative control, not called a symmetry.
    sign_profile = (float(1.0), float(1.5))
    sign_reversed = (-sign_profile[0], -sign_profile[1])
    middle_reflected = (
        sign_profile[0], 2.0 * sign_profile[0] - sign_profile[1]
    )
    sign_t = float(qsolve(sign_profile, 0.01, J0, KAPPA0))
    sign_t_reversed = float(qsolve(sign_reversed, 0.01, J0, KAPPA0))
    middle_reflected_t = float(qsolve(middle_reflected, 0.01, J0, KAPPA0))
    global_sign_relative_residual = (
        abs(sign_t - sign_t_reversed) / abs(sign_t)
    )
    middle_reflection_relative_change = (
        abs(middle_reflected_t - sign_t) / abs(sign_t)
    )

    # At (d1,d2)=(3,6), broadening the terminal bond by kappa/2 changes
    # its contribution to the classical MFPT by an amount that is exactly
    # the full bare-vs-broadened classical MFPT difference.
    sink_test_dets = (3.0, 6.0)
    sink_test_gamma = 0.01
    bare_rates = (
        2.0 * J0 * J0 * sink_test_gamma
        / (sink_test_gamma**2 + 6.0**2)
    )
    broadened_width = sink_test_gamma + KAPPA0 / 2.0
    broadened_rate = (
        2.0 * J0 * J0 * broadened_width
        / (broadened_width**2 + 6.0**2)
    )
    last_bond_wait_reduction = 3.0 * (
        1.0 / bare_rates - 1.0 / broadened_rate
    )
    classical_broadening_difference = (
        ratio("bare", sink_test_dets, sink_test_gamma, J0, KAPPA0)
        - ratio("sink", sink_test_dets, sink_test_gamma, J0, KAPPA0)
    )
    sink_broadening_diagnostic = {
        "profile": list(sink_test_dets),
        "gamma": sink_test_gamma,
        "delta3": -6.0,
        "bare_terminal_rate": bare_rates,
        "sink_broadened_terminal_rate": broadened_rate,
        "terminal_rate_ratio_sink_over_bare": broadened_rate / bare_rates,
        "terminal_bond_wait_reduction": last_bond_wait_reduction,
        "classical_MFPT_bare_minus_sink": classical_broadening_difference,
        "relative_decomposition_residual": abs(
            last_bond_wait_reduction - classical_broadening_difference
        ) / abs(classical_broadening_difference),
    }

    def upper_band_peak(kind: str, kappa: float) -> tuple[float, float]:
        # The transition is an interior tangency near gamma~10. Use a log grid
        # to bracket the local maximum, then refine its location continuously.
        if kind == "quantum":
            value = lambda g: qsolve(ds, g, J0, kappa) / bare(ds, g, J0, kappa)
        elif kind == "sink_classical":
            value = lambda g: sink(ds, g, J0, kappa) / bare(ds, g, J0, kappa)
        else:
            raise ValueError("kind must be quantum or sink_classical")
        zgrid = np.linspace(0.0, 2.0, 121)
        vals = np.asarray([value(10.0**float(z)) for z in zgrid])
        i = int(np.argmax(vals))
        lo = float(zgrid[max(0, i-1)])
        hi = float(zgrid[min(len(zgrid)-1, i+1)])
        opt = minimize_scalar(
            lambda z: -value(10.0**float(z)),
            bounds=(lo, hi), method="bounded",
            options={"xatol": 1e-12},
        )
        return float(-opt.fun), float(10.0**opt.x)

    kappa_critical_quantum = float(brentq(
        lambda k: upper_band_peak("quantum", float(k))[0] - 1.1,
        6.5, 7.0, xtol=1e-10, rtol=1e-12
    ))
    peak_quantum, gamma_peak_quantum = upper_band_peak(
        "quantum", kappa_critical_quantum
    )
    kappa_critical_sink = float(brentq(
        lambda k: upper_band_peak("sink_classical", float(k))[0] - 1.1,
        6.5, 7.0, xtol=1e-10, rtol=1e-12
    ))
    peak_sink, gamma_peak_sink = upper_band_peak(
        "sink_classical", kappa_critical_sink
    )

    same_sink_multiset_pair = [
        row for row in perm if row["label"] in ("6_on_bond_0", "6_on_bond_1")
    ]
    same_sink_permutation_ratio = (
        max(row["gamma_thr"] for row in same_sink_multiset_pair)
        / min(row["gamma_thr"] for row in same_sink_multiset_pair)
    )

    small_gap=small[0]["secular_c_star_quantum"]/small[0]["secular_c_pred_sink_vs_bare"]
    assertions={
      "classical_bond_formula_equals_pauli_generator_MFPT":(
        max(row["relative_residual"] for row in pauli_rows) < 1e-10
      ),
      "small_gamma_classical_coefficient_equals_weighted_W":(
        max(row["relative_difference_from_W"] for row in small_gamma_rows) < 1e-8
      ),
      "delta1_over_delta2_pole_is_not_a_MFPT_singularity":(
        all(math.isfinite(value) for value in pole_mfpts)
        and max(pole_adjacent_relative_jumps) < 0.02
        and pole_rows[2]["delta1_over_delta2"] is None
      ),
      "full_MFPT_is_invariant_under_global_energy_reversal":(
        global_sign_relative_residual < 1e-12
      ),
      "middle_difference_reflection_is_a_distinct_profile":(
        middle_reflection_relative_change > 0.01
      ),
      "terminal_sink_broadening_decomposes_classical_MFPT_exactly":(
        sink_broadening_diagnostic["terminal_rate_ratio_sink_over_bare"] > 50.0
        and sink_broadening_diagnostic["relative_decomposition_residual"] < 1e-10
      ),
      "matched_source_side_swaps_preserve_terminal_and_unordered_detunings":all(
        x["same_terminal_abs_detuning"] and x["same_sorted_absolute_bond_detunings"]
        for x in matched_source_side_swaps),
      "matched_source_side_swaps_change_persistent_threshold":all(
        x["threshold_ratio_max_over_min"] > 1.005
        for x in matched_source_side_swaps),
      "same_terminal_bond_position_permutation_changes_threshold_by_over_10pct":
        same_sink_permutation_ratio > 1.10,
      "upper_1p1_band_tangencies_reproduced":(
        abs(kappa_critical_quantum-6.72033128)<2e-6
        and abs(gamma_peak_quantum-10.0770620)<2e-4
        and abs(peak_quantum-1.1)<1e-9
        and abs(kappa_critical_sink-6.71440892)<2e-6
        and abs(gamma_peak_sink-10.0641663)<2e-4
        and abs(peak_sink-1.1)<1e-9),
      "fixed_terminal_bond_controls_keep_abs_delta3_exact":all(abs(x["abs_delta3"]-abs(x["d2"]))<1e-12 for x in fixed),
      "fixed_terminal_bond_source_side_scan_has_nonzero_threshold_spread":
        max(x["gamma_thr"] for x in fixed[:6])/min(x["gamma_thr"] for x in fixed[:6])>1.03 and
        max(x["gamma_thr"] for x in fixed[6:])/min(x["gamma_thr"] for x in fixed[6:])>1.1,
      "three_permutations_share_same_absolute_detuning_multiset":all(
        np.allclose(x["sorted_abs_bond_detunings"],[3,3,6],rtol=0,atol=1e-12) for x in perm),
      "threshold_changes_under_position_permutation":max(x["gamma_thr"] for x in perm)/min(x["gamma_thr"] for x in perm)>2.7,
      "symmetric_detuning_scale_threshold_is_monotone":all(symmetric[i+1]["gamma_thr"]>symmetric[i]["gamma_thr"] for i in range(len(symmetric)-1)),
      "terminal_rate_cubic_has_small_residual":max(terminal_rate_gamma0(6,k)["cubic_residual"] for k in kappas)<1e-8,
      "quantum_sink_bare_factorization_closes":max(x["factorization_residual_at_gamma_thr"] for x in krows)<1e-9,
      "moderate_kappa_predicted_crossing_tracks_full_quantum_threshold":max(abs(next(x for x in krows if x["kappa"]==k)["gamma_thr_over_gamma_pred_0p9"]-1) for k in (.25,.5,1,2,4))<.15,
      "small_kappa_quantum_threshold_not_predicted_by_terminal_broadening":small_gap>500 and max(abs(x["small_kappa_finite_check"]["relative_difference_from_secular_c_star"]) for x in small)<2e-6,
      "small_kappa_persistent_tail_matches_four_site_secular_limit":max(abs(x["small_kappa_finite_check"]["persistent_tail_relative_difference_from_secular_c_star"]) for x in small)<2e-5 and all(x["small_kappa_finite_check"]["persistent_tail_boundary"]=="ratio_equals_0.9" for x in small),
      "large_kappa_three_site_secular_limit_reproduces_full_lindblad_lower_0p9_crossing":max(abs(x["large_kappa_finite_check"]["relative_difference_from_secular_c_inf"]) for x in large)<2e-4,
      "large_kappa_persistent_full_quantum_tail_scales_as_2p5_kappa":(
        abs(next(x for x in krows if x["kappa"]==1024)["gamma_thr_full_quantum_vs_bare"]/1024.0-2.5)<3e-5
        and abs(next(x for x in krows if x["kappa"]==1024)["gamma_sink_model_persistent_10pct"]/1024.0-2.5)<3e-5
      ),
      "large_kappa_persistent_tail_is_upper_1p1_reentry":(
        next(x for x in krows if x["kappa"]==1024)["sink_persistent_boundary"]=="ratio_equals_1.1"
        and abs(next(x for x in krows if x["kappa"]==1024)["Tq_over_Tsink_at_gamma_thr"]-1.0)<1e-9
        and abs(next(x for x in krows if x["kappa"]==1024)["Tsink_over_Tbare_at_gamma_thr"]-1.1)<1e-9
      ),
      "small_kappa_four_site_secular_limit_reproduces_full_lindblad":max(abs(x["small_kappa_finite_check"]["relative_difference_from_secular_c_star"]) for x in small)<2e-6,
      "small_kappa_full_lindblad_converges_at_1e9_and_1e11":all(
        abs(fc["relative_difference_from_secular_c_star"])<1e-6
        for x in small for fc in x["small_kappa_finite_checks"] if fc["kappa"] in (1e-9,1e-11)
      ),
      "large_kappa_three_site_secular_limit_converges_through_4096":all(
        abs(x["large_kappa_finite_checks"][-1]["relative_difference_from_secular_c_inf"])<2e-5
        and abs(x["large_kappa_finite_checks"][-1]["relative_difference_from_secular_c_inf"])
            < abs(x["large_kappa_finite_checks"][0]["relative_difference_from_secular_c_inf"])
        for x in large
      ),
      "profile_36_exact_rational_matches_eigenbasis_secular_resolvent":
        max(exact_residuals)<1e-9,
      "profile_36_exact_cubic_root_matches_numerical_three_site_root":
        abs(exact_c_36-large[0]["secular_c_inf_quantum"])<1e-9,
      "profile_36_classical_63_is_not_the_quantum_secular_root":
        abs(classical_c_36-63.0)<1e-12 and abs(exact_c_36-classical_c_36)>0.02,
      "high_gamma_sink_broadening_asymptote_reproduced":abs(high[-1]["Tq_minus_Tbare"]-offset)<1e-5 and abs(high[-1]["Tq_minus_Tsink"])<1e-8,
      "sink_broadened_classical_tail_reentry_detected_for_large_kappa":
        next(x for x in krows if x["kappa"]==8)["sink_persistent_boundary"]=="ratio_equals_1.1" and
        next(x for x in krows if x["kappa"]==1)["sink_persistent_boundary"]=="ratio_equals_0.9"
    }
    return {"audit":"classical-threshold-deconfounding-and-singular-limits-v2",
      "classical_model_invariants":{
        "pauli_generator_crosscheck":pauli_rows,
        "small_gamma_weighted_W":small_gamma_rows,
        "smooth_MFPT_through_delta_ratio_pole":{
          "rows":pole_rows,
          "max_adjacent_relative_jump":float(max(pole_adjacent_relative_jumps)),
        },
        "global_sign_symmetry":{
          "profile":list(sign_profile),
          "global_reversal":list(sign_reversed),
          "Tq":sign_t,
          "Tq_global_reversal":sign_t_reversed,
          "relative_residual":global_sign_relative_residual,
          "middle_difference_reflection":list(middle_reflected),
          "Tq_middle_difference_reflection":middle_reflected_t,
          "relative_change_under_middle_difference_reflection":middle_reflection_relative_change,
        },
        "terminal_sink_broadening":sink_broadening_diagnostic,
      },
      "fixed_terminal_bond_source_side_scan":{"J":J0,"kappa":KAPPA0,"rows":fixed},
      "matched_source_side_swaps":matched_source_side_swaps,
      "same_terminal_same_multiset_permutation_ratio":float(same_sink_permutation_ratio),
      "upper_band_tangencies":{
        "full_quantum_vs_bare":{
          "kappa_critical":kappa_critical_quantum,
          "gamma_at_peak":gamma_peak_quantum,
          "peak_ratio":peak_quantum,
        },
        "sink_broadened_vs_bare":{
          "kappa_critical":kappa_critical_sink,
          "gamma_at_peak":gamma_peak_sink,
          "peak_ratio":peak_sink,
        },
        "interpretation":"At the critical kappa the ratio only touches the upper 1.1 tolerance boundary. Above it, two upper-band crossings appear; the persistent threshold is the later crossing.",
      },
      "same_absolute_detuning_multiset_permutations":{"multiset":[3.,3.,6.],"rows":perm},
      "symmetric_terminal_detuning_scale_scan":{"J":J0,"kappa":KAPPA0,"shape":"delta=(D3/2,D3/2,-D3)","rows":symmetric},
      "kappa_dependence_profile_36":{"profile":[3.,6.],"rows":krows},
      "small_kappa_secular_limit":{"scaling":"gamma=c*kappa; kappa*Tq -> 1^T[-(c(C-I)-diag(|U_sink,n|^2))]^-1 p_source","profiles":small},
      "large_kappa_zeno_secular_limit":{"scaling":"gamma=c/kappa; eliminate sink site, effective loss 4*J^2/kappa on site 2","profiles":large,
        "observable_scope":"The c_infinity coefficient describes the lower Tq/Tcl_bare=0.9 crossing, not the persistent-tail threshold when a later 1.1 crossing exists."},
      "large_kappa_persistent_tail_asymptote":{
        "scaling":"gamma_thr_persistent/kappa -> 2.5",
        "derivation":"For gamma=c*kappa with kappa->infinity and fixed detunings, T_cl_sink/T_cl_bare -> 1+1/(4*c); the upper 1.1 crossing is c=2.5. At this scale Tq/T_cl_sink -> 1.",
        "finite_check":next(x for x in krows if x["kappa"]==1024)
      },
      "high_gamma_asymptote":{"profile":[3.,6.],"rows":high,"limit":"Tq-Tcl_bare -> 3*kappa/(4*J^2); Tq-Tcl_sink_broadened -> 0"},
      "secular_root_refinement":secular_root_refinement,
      "assertions":assertions}


def reference_payload(r: dict[str, Any]) -> dict[str, Any]:
    return {
      "audit":r["audit"],
      "classical_model_invariants":{
        "pauli_generator_crosscheck":[
          [x["theta_deg"],x["gamma"],x["sink_broadened"],x["relative_residual"]]
          for x in r["classical_model_invariants"]["pauli_generator_crosscheck"]
        ],
        "small_gamma_weighted_W":[
          [x["theta_deg"],x["weighted_W"],x["scaled_Tcl"],x["relative_difference_from_W"]]
          for x in r["classical_model_invariants"]["small_gamma_weighted_W"]
        ],
        "smooth_MFPT_through_delta_ratio_pole":{
          "max_adjacent_relative_jump":r["classical_model_invariants"]["smooth_MFPT_through_delta_ratio_pole"]["max_adjacent_relative_jump"],
          "rows":[
            [x["theta_deg"],x["delta1_over_delta2"],x["Tq_gamma_0p01"]]
            for x in r["classical_model_invariants"]["smooth_MFPT_through_delta_ratio_pole"]["rows"]
          ],
        },
        "global_sign_symmetry":{
          "relative_residual":r["classical_model_invariants"]["global_sign_symmetry"]["relative_residual"],
          "relative_change_under_middle_difference_reflection":r["classical_model_invariants"]["global_sign_symmetry"]["relative_change_under_middle_difference_reflection"],
        },
        "terminal_sink_broadening":{
          "terminal_rate_ratio_sink_over_bare":r["classical_model_invariants"]["terminal_sink_broadening"]["terminal_rate_ratio_sink_over_bare"],
          "terminal_bond_wait_reduction":r["classical_model_invariants"]["terminal_sink_broadening"]["terminal_bond_wait_reduction"],
          "classical_MFPT_bare_minus_sink":r["classical_model_invariants"]["terminal_sink_broadening"]["classical_MFPT_bare_minus_sink"],
          "relative_decomposition_residual":r["classical_model_invariants"]["terminal_sink_broadening"]["relative_decomposition_residual"],
        },
      },
      "matched_source_side_swaps":[
        [*x["profiles"][0],*x["profiles"][1],x["threshold_ratio_max_over_min"]]
        for x in r["matched_source_side_swaps"]
      ],
      "same_terminal_same_multiset_permutation_ratio":r["same_terminal_same_multiset_permutation_ratio"],
      "upper_band_tangencies":{
        key:[value["kappa_critical"],value["gamma_at_peak"],value["peak_ratio"]]
        for key,value in r["upper_band_tangencies"].items()
        if isinstance(value,dict)
      },
      "fixed_terminal_bond_source_side_scan":[[x["d1"],x["d2"],x["weighted_W"],x["gamma_thr"]] for x in r["fixed_terminal_bond_source_side_scan"]["rows"]],
      "same_absolute_detuning_multiset_permutations":[[x["d1"],x["d2"],*x["bond_detunings"],x["weighted_W"],x["gamma_thr"]] for x in r["same_absolute_detuning_multiset_permutations"]["rows"]],
      "symmetric_terminal_detuning_scale_scan":[[x["abs_delta3"],x["weighted_W"],x["gamma_thr"]] for x in r["symmetric_terminal_detuning_scale_scan"]["rows"]],
      "kappa_dependence_profile_36":[[x["kappa"],x["gamma0_terminal_rate_1p1"],x["gamma_pred_sink_over_bare_0p9"],x["gamma_sink_model_persistent_10pct"],x["gamma_thr_full_quantum_vs_bare"],x["sink_persistent_boundary"]] for x in r["kappa_dependence_profile_36"]["rows"]],
      "small_kappa_limits":[[*x["dets"],x["secular_c_star_quantum"],x["secular_c_pred_sink_vs_bare"],x["small_kappa_finite_check"]["gamma_over_kappa_full"]] for x in r["small_kappa_secular_limit"]["profiles"]],
      "large_kappa_limits":[[*x["dets"],x["secular_c_inf_quantum"],x["classical_sink_broadening_c_inf_prediction"],x["large_kappa_finite_check"]["kappa_gamma_full"]] for x in r["large_kappa_zeno_secular_limit"]["profiles"]],
      "secular_root_refinement":{
        "profile_36_exact_three_site_zeno":[
          r["secular_root_refinement"]["profile_36_exact_three_site_zeno"]["root"],
          r["secular_root_refinement"]["profile_36_exact_three_site_zeno"]["classical_sink_broadened_prediction"],
          r["secular_root_refinement"]["profile_36_exact_three_site_zeno"]["relative_quantum_classical_difference"],
          r["secular_root_refinement"]["profile_36_exact_three_site_zeno"]["max_relative_error_against_eigenbasis_secular_solve"]
        ],
        "small_kappa_four_site":[
          [
            *x["dets"], x["c_star"],
            x["mode_diagnostics"]["uniform_mixing_c_prediction"],
            x["mode_diagnostics"]["minimum_sink_overlap"],
            x["mode_diagnostics"]["source_overlap_of_min_sink_mode"],
            x["mode_diagnostics"]["secular_relaxation_gap"],
            x["mode_diagnostics"]["mfpt_at_c_star"],
            [[fc["kappa"],fc["gamma_over_kappa_full"],fc["relative_difference_from_secular_c_star"]]
             for fc in x["finite_kappa_checks"]]
          ]
          for x in r["secular_root_refinement"]["small_kappa_four_site"]
        ],
        "large_kappa_three_site":[
          [
            *x["dets"], x["c_star"], x["classical_prediction"],
            x["mode_diagnostics"]["uniform_mixing_c_prediction"],
            x["mode_diagnostics"]["minimum_sink_overlap"],
            x["mode_diagnostics"]["source_overlap_of_min_sink_mode"],
            x["mode_diagnostics"]["secular_relaxation_gap"],
            x["mode_diagnostics"]["mfpt_at_c_star"],
            [[fc["kappa"],fc["kappa_gamma_full"],fc["relative_difference_from_secular_c_inf"]]
             for fc in x["finite_kappa_checks"]]
          ]
          for x in r["secular_root_refinement"]["large_kappa_three_site"]
        ]
      },
      "high_gamma_asymptote":[[x["gamma"],x["Tq_minus_Tbare"],x["Tq_minus_Tsink"]] for x in r["high_gamma_asymptote"]["rows"]]}


def csv_content(r: dict[str, Any]) -> str:
    f=io.StringIO(); w=csv.writer(f,lineterminator="\n")
    w.writerow(["kind","label","d1","d2","delta1","delta2","delta3","weighted_W","kappa","gamma0_terminal","gamma_pred_0p9","gamma_sink_persistent","gamma_thr_full","tail_boundary"])
    for x in r["fixed_terminal_bond_source_side_scan"]["rows"]:
        w.writerow(["fixed_terminal",f'd2={x["d2"]}:d1={x["d1"]}',x["d1"],x["d2"],*x["bond_detunings"],x["weighted_W"],1.0,"","","",x["gamma_thr"],x["threshold_boundary"]])
    for x in r["same_absolute_detuning_multiset_permutations"]["rows"]:
        w.writerow(["permutation",x["label"],x["d1"],x["d2"],*x["bond_detunings"],x["weighted_W"],1.0,"","","",x["gamma_thr"],"ratio_equals_0.9"])
    for x in r["symmetric_terminal_detuning_scale_scan"]["rows"]:
        w.writerow(["symmetric_scale",f'D3={x["abs_delta3"]}',x["d1"],x["d2"],*x["bond_detunings"],x["weighted_W"],1.0,"","","",x["gamma_thr"],"ratio_equals_0.9"])
    for x in r["kappa_dependence_profile_36"]["rows"]:
        w.writerow(["kappa_sweep","profile=(3,6)",3,6,3,3,-6,135,x["kappa"],x["gamma0_terminal_rate_1p1"],x["gamma_pred_sink_over_bare_0p9"],x["gamma_sink_model_persistent_10pct"],x["gamma_thr_full_quantum_vs_bare"],x["sink_persistent_boundary"]])
    for x in r["small_kappa_secular_limit"]["profiles"]:
        ds=tuple(x["dets"]); delta=detuning_vector(ds)
        w.writerow(["small_kappa_secular",str(ds),*ds,*delta,x["weighted_W"],1e-8,"",x["secular_c_pred_sink_vs_bare"],"",x["secular_c_star_quantum"],f'c_star={x["small_kappa_finite_check"]["gamma_over_kappa_full"]}'])
    for x in r["large_kappa_zeno_secular_limit"]["profiles"]:
        ds=tuple(x["dets"]); delta=detuning_vector(ds)
        w.writerow(["large_kappa_Zeno",str(ds),*ds,*delta,x["weighted_W"],1024.0,"",x["classical_sink_broadening_c_inf_prediction"],"",x["secular_c_inf_quantum"],f'kappa_gamma={x["large_kappa_finite_check"]["kappa_gamma_full"]}'])
    for x in r["small_kappa_secular_limit"]["profiles"]:
        ds=tuple(x["dets"]); delta=detuning_vector(ds)
        for fc in x["small_kappa_finite_checks"]:
            w.writerow([
                "small_kappa_secular_full_lindblad", f"profile_{ds[0]}_{ds[1]}",
                *ds, *delta, x["weighted_W"], fc["kappa"], "",
                x["secular_c_star_quantum"]*fc["kappa"], "",
                fc["gamma_over_kappa_full"]*fc["kappa"], "ratio_equals_0.9"
            ])
    for x in r["large_kappa_zeno_secular_limit"]["profiles"]:
        ds=tuple(x["dets"]); delta=detuning_vector(ds)
        for fc in x["large_kappa_finite_checks"]:
            w.writerow([
                "large_kappa_zeno_full_lindblad", f"profile_{ds[0]}_{ds[1]}",
                *ds, *delta, x["weighted_W"], fc["kappa"], "",
                x["secular_c_inf_quantum"]/fc["kappa"], "",
                fc["kappa_gamma_full"]/fc["kappa"], "ratio_equals_0.9"
            ])
    for x in r["high_gamma_asymptote"]["rows"]:
        w.writerow(["high_gamma_asymptote","profile=(3,6)",3,6,3,3,-6,135,x["gamma"],"","","",x["Tq_minus_Tbare"],f'Tq_minus_Tsink={x["Tq_minus_Tsink"]}'])
    return f.getvalue()


def validate_reference_files(r: dict[str, Any], json_path: Path, csv_path: Path) -> bool:
    try:
        expected=json.loads(json_path.read_text(encoding="utf-8"))
        actual=reference_payload(r)
        def same(a,b,key=None):
            if isinstance(a,dict) and isinstance(b,dict):
                return a.keys()==b.keys() and all(same(a[k],b[k],k) for k in a)
            if isinstance(a,list) and isinstance(b,list):
                if (key in {"full_quantum_vs_bare", "sink_broadened_vs_bare"}
                        and len(a)==3 and len(b)==3
                        and all(isinstance(x,(int,float)) for x in a)
                        and all(isinstance(x,(int,float)) for x in b)):
                    # reference_payload stores [kappa_critical, gamma_at_peak, peak_ratio].
                    # Only the flat-peak coordinate gets the explicit absolute tolerance.
                    return bool(
                        np.isclose(a[0],b[0],rtol=2e-8,atol=1e-10)
                        and np.isclose(a[1],b[1],rtol=0.0,atol=2e-6)
                        and np.isclose(a[2],b[2],rtol=2e-8,atol=1e-10)
                    )
                return len(a)==len(b) and all(same(x,y,key) for x,y in zip(a,b))
            if isinstance(a,(int,float)) and isinstance(b,(int,float)):
                # The peak location is a shallow, optimizer-selected coordinate.
                # Its O(1e-6) jitter is not a scientific threshold; keep the
                # critical kappa and all crossing/root fields under strict tolerance.
                if key=="gamma_at_peak":
                    return bool(np.isclose(a,b,rtol=0.0,atol=2e-6))
                return bool(np.isclose(a,b,rtol=2e-8,atol=1e-10))
            return a==b
        if not same(expected,actual):
            return False
        with csv_path.open(encoding="utf-8", newline="") as stream:
            expected_rows = list(csv.reader(stream))
        actual_rows = list(csv.reader(io.StringIO(csv_content(r))))
        if len(expected_rows) != len(actual_rows):
            return False
        for expected_row, actual_row in zip(expected_rows, actual_rows):
            if len(expected_row) != len(actual_row):
                return False
            for expected_cell, actual_cell in zip(expected_row, actual_row):
                if expected_cell == actual_cell:
                    continue
                try:
                    if not np.isclose(float(expected_cell), float(actual_cell),
                                      rtol=2e-8, atol=1e-10):
                        return False
                except ValueError:
                    if "=" not in expected_cell or "=" not in actual_cell:
                        return False
                    expected_label, expected_number = expected_cell.split("=", 1)
                    actual_label, actual_number = actual_cell.split("=", 1)
                    if expected_label != actual_label:
                        return False
                    try:
                        if not np.isclose(float(expected_number), float(actual_number),
                                          rtol=2e-8, atol=1e-10):
                            return False
                    except ValueError:
                        return False
        return True
    except (OSError,ValueError,KeyError,TypeError):
        return False
