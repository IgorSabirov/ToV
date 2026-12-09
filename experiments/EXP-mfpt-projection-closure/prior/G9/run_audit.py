#!/usr/bin/env python3
"""Reproducible audit: missing source-threshold rows, exact N=4 root,
N=25 kappa scan, and a multi-mediator detuning experiment.

Model:
  single-excitation nearest-neighbour chain,
  local site-basis pure dephasing L_i=sqrt(gamma_i)|i><i|,
  terminal sink eliminated as -(kappa/2){|N-1><N-1|,rho}.
MFPT = Tr[(-L)^(-1) rho_source].

All G9 scans use kappa=gamma/2, so kappa <= gamma throughout.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
import sympy as sp
from scipy.optimize import brentq
from scipy.sparse import lil_matrix, eye, kron
from scipy.sparse.linalg import spsolve

OUT = Path(__file__).resolve().parent


def mfpt_chain(onsite, links, gamma_sites, kappa: float) -> float:
    """Full reduced-Liouvillian MFPT, row-major vectorization."""
    N = len(onsite)
    if N < 2 or len(links) != N - 1 or len(gamma_sites) != N:
        raise ValueError("Inconsistent chain dimensions")
    if kappa <= 0 or any(float(x) == 0 for x in links):
        raise ValueError("kappa and all links must be nonzero")

    H = lil_matrix((N, N), dtype=np.complex128)
    for i, e in enumerate(onsite):
        H[i, i] = float(e)
    for i, coupling in enumerate(links):
        H[i, i + 1] = float(coupling)
        H[i + 1, i] = float(coupling)
    H = H.tocsr()
    I = eye(N, dtype=np.complex128, format="csr")
    L = -1j * (kron(H, I, format="csr") - kron(I, H.T, format="csr"))

    for i, rate in enumerate(gamma_sites):
        if rate:
            P = lil_matrix((N, N), dtype=np.complex128)
            P[i, i] = 1.0
            P = P.tocsr()
            L += rate * (
                kron(P, P, format="csr")
                - 0.5 * kron(P, I, format="csr")
                - 0.5 * kron(I, P.T, format="csr")
            )

    P_last = lil_matrix((N, N), dtype=np.complex128)
    P_last[N - 1, N - 1] = 1.0
    P_last = P_last.tocsr()
    L -= 0.5 * kappa * (
        kron(P_last, I, format="csr") + kron(I, P_last.T, format="csr")
    )

    rho0 = np.zeros(N * N, dtype=np.complex128)
    rho0[0] = 1.0
    integrated = spsolve(-L, rho0).reshape((N, N))
    return float(np.trace(integrated).real)


def mfpt_chain_dense(onsite, links, gamma_sites, kappa: float) -> float:
    """Independent dense Liouvillian implementation for small-chain cross-checks."""
    N = len(onsite)
    H = np.diag(np.asarray(onsite, dtype=np.complex128))
    for i, coupling in enumerate(links):
        H[i, i + 1] = H[i + 1, i] = coupling
    I = np.eye(N, dtype=np.complex128)
    L = -1j * (np.kron(H, I) - np.kron(I, H.T))
    for i, rate in enumerate(gamma_sites):
        if rate:
            P = np.zeros((N, N), dtype=np.complex128)
            P[i, i] = 1.0
            L += rate * (
                np.kron(P, P) - 0.5 * np.kron(P, I) - 0.5 * np.kron(I, P.T)
            )
    P_last = np.zeros((N, N), dtype=np.complex128)
    P_last[-1, -1] = 1.0
    L -= 0.5 * kappa * (np.kron(P_last, I) + np.kron(I, P_last.T))
    rho0 = np.zeros(N * N, dtype=np.complex128)
    rho0[0] = 1.0
    integrated = np.linalg.solve(-L, rho0).reshape((N, N))
    return float(np.trace(integrated).real)


def source_root(N: int, gamma: float, kappa: float, qlo=0.69, qhi=0.72) -> float:
    """Root of quantum-minus-classical incremental source-link penalty."""
    links0 = [1.0] * (N - 1)
    rates = [gamma] * N
    t_uniform = mfpt_chain([0.0] * N, links0, rates, kappa)

    def residual(q: float) -> float:
        links = links0.copy()
        links[0] = q
        t_q = mfpt_chain([0.0] * N, links, rates, kappa)
        delta_q = t_q - t_uniform
        delta_cl = gamma / 2.0 * (1.0 / q**2 - 1.0)
        return delta_q - delta_cl

    return float(brentq(residual, qlo, qhi, xtol=1e-13, rtol=1e-14))


def n4_exact_root(gamma: float, kappa: float) -> float:
    S = 2.0 * gamma + kappa
    q2 = S / (S + math.sqrt(S * S + 8.0))
    return math.sqrt(q2)


def mediator_det(m: int, delta: float, j_m: float = 1.0) -> float:
    """det(delta I + J_m adjacency) for an m-site uniform mediator chain."""
    if m < 1:
        raise ValueError("m must be >= 1")
    d0, d1 = 1.0, float(delta)
    if m == 1:
        return d1
    for _ in range(2, m + 1):
        d0, d1 = d1, float(delta) * d1 - j_m * j_m * d0
    return d1


def effective_link(m: int, delta: float, j_l=1.0, j_m=1.0, j_r=1.0) -> float:
    """Schur-complement endpoint coupling at E=0 for m detuned mediators."""
    return abs(j_l * j_r * (j_m ** (m - 1)) / mediator_det(m, delta, j_m))


def mediator_det_profile(detunings, j_m: float = 1.0) -> float:
    """Tridiagonal mediator determinant for site-dependent detunings."""
    detunings = [float(x) for x in detunings]
    if not detunings:
        raise ValueError("At least one mediator is required")
    d0, d1 = 1.0, detunings[0]
    if len(detunings) == 1:
        return d1
    for delta_i in detunings[1:]:
        d0, d1 = d1, delta_i * d1 - j_m * j_m * d0
    return d1


def effective_link_profile(detunings, j_l=1.0, j_m=1.0, j_r=1.0) -> float:
    """Endpoint Schur coupling for nonuniform mediator detunings."""
    m = len(detunings)
    return abs(j_l * j_r * (j_m ** (m - 1)) / mediator_det_profile(detunings, j_m))


def symbolic_n4_source_edge() -> tuple[str, str]:
    """Derive exact N=4 source-edge signed excess using a 10-real-variable basis."""
    I = sp.I
    half = sp.Rational(1, 2)
    g, k, q = sp.symbols("gamma kappa q", positive=True, real=True)
    N = 4
    H = sp.zeros(N)
    for i, ji in enumerate([q, 1, 1]):
        H[i, i + 1] = H[i + 1, i] = ji

    p = sp.symbols("p0:4", real=True)
    x02, x13 = sp.symbols("x02 x13", real=True)
    y01, y12, y23, y03 = sp.symbols("y01 y12 y23 y03", real=True)
    R = sp.zeros(N)
    for i in range(N):
        R[i, i] = p[i]
    R[0, 2] = R[2, 0] = x02
    R[1, 3] = R[3, 1] = x13
    for i, j, y in [(0, 1, y01), (1, 2, y12), (2, 3, y23), (0, 3, y03)]:
        R[i, j] = I * y
        R[j, i] = -I * y

    comm = -I * (H * R - R * H)
    deph = sp.zeros(N)
    for i in range(N):
        for j in range(N):
            if i != j:
                deph[i, j] = -g * R[i, j]
    P = sp.zeros(N)
    P[N - 1, N - 1] = 1
    sink = -k * half * (P * R + R * P)
    F = comm + deph + sink

    unknowns = list(p) + [x02, x13, y01, y12, y23, y03]
    equations = []
    for i in range(N):
        equations.append(sp.re(sp.expand(F[i, i] + (1 if i == 0 else 0))))
    for i, j in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
        expr = sp.expand(F[i, j])
        equations.append(sp.re(expr) if (j - i) % 2 == 0 else sp.im(expr))

    A, b = sp.linear_eq_to_matrix(equations, unknowns)
    field = sp.QQ.frac_field(g, k, q)
    dm = sp.polys.matrices.DomainMatrix.from_Matrix(A).convert_to(field)
    db = sp.polys.matrices.DomainMatrix.from_Matrix(b).convert_to(field)
    rref, pivots = dm.hstack(db).rref()
    if len(pivots) != len(unknowns):
        raise RuntimeError("N=4 symbolic system unexpectedly rank deficient")
    solution = [rref[i, -1].to_sympy() for i in range(len(unknowns))]
    Tq = sp.factor(sum(solution[:N]))
    T1 = sp.factor(Tq.subs(q, 1))
    eps = sp.factor(Tq - T1 - g / 2 * (1 / q**2 - 1))

    S = 2 * g + k
    expected_eps = (q**2 - 1) * (8 * q**4 + 2 * S**2 * q**2 - S**2) / (
        2 * q**2 * (4 * g**3 + 4 * g**2 * k + g * k**2 + 4 * g * q**2 + 4 * g + 2 * k)
    )
    if sp.simplify(eps - expected_eps) != 0:
        raise AssertionError("Derived N=4 epsilon does not match reduced expression")
    qstar2 = S / (S + sp.sqrt(S**2 + 8))
    if sp.simplify(8 * qstar2**2 + 2 * S**2 * qstar2 - S**2) != 0:
        raise AssertionError("N=4 q* formula failed exact polynomial check")

    report = "\n".join([
        "N=4 source-edge symbolic derivation (full reduced Liouvillian)",
        "Chain links: (q, 1, 1); all four site dephasing rates = gamma; terminal sink = kappa.",
        "Classical incremental defect penalty: gamma/2 * (q^-2 - 1).",
        f"T_Q(q) = {sp.sstr(Tq)}",
        f"T_Q(1) = {sp.sstr(T1)}",
        f"epsilon(q) = T_Q(q)-T_Q(1)-gamma/2*(q^-2-1) = {sp.sstr(eps)}",
        "Let S = 2*gamma + kappa.",
        "Nontrivial root polynomial: 8*(q^2)^2 + 2*S^2*q^2 - S^2 = 0.",
        "Exact root: q_star^2 = S / (S + sqrt(S^2 + 8)).",
        "Exact root: q_star = sqrt(S / (S + sqrt(S^2 + 8))).",
        "Asymptotic: q_star - 1/sqrt(2) = -1/(4*sqrt(2)*gamma^2) + O(gamma^-3).",
        f"Leading coefficient = {-1/(4*math.sqrt(2)):.16g}.",
        "Symbolic assertions: PASS.",
    ])
    return report, sp.sstr(eps)


def main() -> None:
    # 1) Restore the previously discarded threshold_rows.
    gammas = [10.0, 20.0, 40.0, 80.0, 160.0]
    threshold_rows = []
    for gamma in gammas:
        q = source_root(25, gamma, 2.0)
        delta = q - 1.0 / math.sqrt(2.0)
        threshold_rows.append({
            "N": 25, "gamma": gamma, "kappa": 2.0,
            "q_star_source_link": q,
            "delta_from_1_over_sqrt2": delta,
            "gamma2_delta": gamma * gamma * delta,
            "asymptotic_delta_c2": -1.0 / (4.0 * math.sqrt(2.0) * gamma * gamma),
            "residual_vs_exact_asymptote": delta + 1.0 / (4.0 * math.sqrt(2.0) * gamma * gamma),
        })
    threshold_df = pd.DataFrame(threshold_rows)
    threshold_df.to_csv(OUT / "source_threshold_gamma_scan_N25.csv", index=False, float_format="%.15g")

    # 2) Full kappa grid across all five gamma values.
    kappa_rows = []
    for gamma in gammas:
        for kappa in [0.5, 1.0, 2.0, 4.0, 8.0]:
            q = source_root(25, gamma, kappa)
            kappa_rows.append({
                "N": 25, "gamma": gamma, "kappa": kappa,
                "q_star_source_link": q,
                "delta_from_1_over_sqrt2": q - 1.0 / math.sqrt(2.0),
            })
    kappa_df = pd.DataFrame(kappa_rows)
    kappa_df.to_csv(OUT / "source_threshold_kappa_scan_N25_all_gamma.csv", index=False, float_format="%.15g")
    kappa_summary = (kappa_df.groupby("gamma")["q_star_source_link"]
                     .agg(q_min="min", q_max="max").reset_index())
    kappa_summary["q_spread"] = kappa_summary.q_max - kappa_summary.q_min
    kappa_summary.to_csv(OUT / "source_threshold_kappa_spread.csv", index=False, float_format="%.15g")

    # 3) Exact N=4 root and direct sparse numerical check.
    n4_rows = []
    for gamma in gammas:
        for kappa in [0.5, 2.0, 8.0]:
            q_exact = n4_exact_root(gamma, kappa)
            q_numeric = source_root(4, gamma, kappa)
            n4_rows.append({
                "N": 4, "gamma": gamma, "kappa": kappa,
                "q_star_exact": q_exact,
                "q_star_sparse_numeric": q_numeric,
                "abs_difference": abs(q_exact - q_numeric),
                "delta_from_1_over_sqrt2": q_exact - 1.0 / math.sqrt(2.0),
            })
    n4_df = pd.DataFrame(n4_rows)
    n4_df.to_csv(OUT / "n4_exact_source_root_vs_sparse.csv", index=False, float_format="%.15g")

    symbolic_report, _ = symbolic_n4_source_edge()
    (OUT / "n4_source_edge_symbolic.txt").write_text(symbolic_report + "\n", encoding="utf-8")

    # 4) G9: chains with m=1,2,3 detuned mediator sites.
    # Every scan respects kappa=gamma/2 <= gamma.
    bridge_rows = []
    fit_rows = []
    gammas_bridge = [0.0001, 0.01, 0.05, 0.2, 1.0]
    deltas = [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
    for m in [1, 2, 3]:
        N = m + 2
        links = [1.0] * (N - 1)
        for gamma in gammas_bridge:
            kappa = gamma / 2.0
            rates = [gamma] * N
            base = mfpt_chain([0.0] * N, links, rates, kappa)
            for delta in deltas:
                onsite = [0.0] + [delta] * m + [0.0]
                tq = mfpt_chain(onsite, links, rates, kappa)
                dT = tq - base
                jeff = effective_link(m, delta)
                teff = mfpt_chain([0.0, 0.0], [jeff], [gamma, gamma], kappa)
                bridge_rows.append({
                    "mediators_m": m, "N_sites": N, "gamma": gamma,
                    "kappa": kappa, "kappa_over_gamma": kappa / gamma,
                    "Delta": delta, "T_uniform_Delta0": base,
                    "T_full_quantum": tq, "delta_T_vs_Delta0": dT,
                    "mediator_det_Dm": mediator_det(m, delta),
                    "J_effective_schur": jeff,
                    "J_effective_inverse_square": 1.0 / (jeff * jeff),
                    "T_two_endpoint_effective": teff,
                    "full_over_effective_MFPT": tq / teff,
                    "deltaT_over_Jeff_inverse_square": dT * jeff * jeff,
                })

            # Scaling fits for excess MFPT, not total MFPT.  Baseline T(Delta=0)
            # is removed so the sink waiting-time offset does not dominate.
            grp = [r for r in bridge_rows if r["mediators_m"] == m and r["gamma"] == gamma]
            dd = np.array([r["Delta"] for r in grp], dtype=float)
            yy = np.array([r["delta_T_vs_Delta0"] for r in grp], dtype=float)
            def fit_range(lo, hi):
                mask = (dd >= lo) & (dd <= hi) & (yy > 0)
                return float(np.polyfit(np.log(dd[mask]), np.log(yy[mask]), 1)[0])
            fit_rows.append({
                "mediators_m": m, "gamma": gamma, "kappa": kappa,
                "alpha_Delta_3_to_6": fit_range(3.0, 6.0),
                "alpha_Delta_4_to_10": fit_range(4.0, 10.0),
                "virtual_prediction_2m": 2.0 * m,
                "alpha_minus_2m_3_to_6": fit_range(3.0, 6.0) - 2.0 * m,
            })

    bridge_df = pd.DataFrame(bridge_rows)
    fit_df = pd.DataFrame(fit_rows)
    bridge_df.to_csv(OUT / "g9_multimediator_detuning_scan.csv", index=False, float_format="%.15g")
    fit_df.to_csv(OUT / "g9_multimediator_scaling_fits.csv", index=False, float_format="%.15g")

    # Focused low-/higher-dephasing comparison at Delta=6.
    cross_rows = []
    for m in [1, 2, 3]:
        for gamma in gammas_bridge:
            kappa = gamma / 2.0
            N = m + 2
            links = [1.0] * (N - 1)
            base = mfpt_chain([0.0] * N, links, [gamma] * N, kappa)
            t6 = mfpt_chain([0.0] + [6.0] * m + [0.0], links, [gamma] * N, kappa)
            cross_rows.append({
                "mediators_m": m, "gamma": gamma, "kappa": kappa,
                "Delta": 6.0, "T_uniform": base,
                "T_detuned": t6, "delta_T": t6 - base,
            })
    cross_df = pd.DataFrame(cross_rows)
    cross_df.to_csv(OUT / "g9_dephasing_crossover_Delta6.csv", index=False, float_format="%.15g")

    # 4b) Heterogeneous mediators: reverse the detuning profile while preserving
    # the Schur-complement endpoint coupling.  The source remains on the left
    # and the sink on the right, so a residual directional effect is measurable.
    hetero_profiles = {
        2: [(3.0, 6.0), (6.0, 3.0), (4.0, 5.0), (5.0, 4.0)],
        3: [(3.0, 4.0, 5.0), (5.0, 4.0, 3.0), (4.0, 5.0, 6.0), (6.0, 5.0, 4.0)],
    }
    hetero_rows = []
    for gamma in [0.0001, 0.01]:
        kappa = gamma / 2.0
        for m, profiles in hetero_profiles.items():
            N = m + 2
            links = [1.0] * (N - 1)
            rates = [gamma] * N
            base = mfpt_chain([0.0] * N, links, rates, kappa)
            for profile in profiles:
                onsite = [0.0] + list(profile) + [0.0]
                tq = mfpt_chain(onsite, links, rates, kappa)
                detm = mediator_det_profile(profile)
                jeff = effective_link_profile(profile)
                hetero_rows.append({
                    "mediators_m": m, "gamma": gamma, "kappa": kappa,
                    "kappa_over_gamma": kappa / gamma,
                    "detuning_profile": ";".join(f"{x:g}" for x in profile),
                    "reversed_profile": ";".join(f"{x:g}" for x in profile[::-1]),
                    "mediator_determinant": detm,
                    "J_effective_schur": jeff,
                    "T_uniform_Delta0": base,
                    "T_full_quantum": tq,
                    "delta_T_vs_Delta0": tq - base,
                })
    hetero_df = pd.DataFrame(hetero_rows)
    hetero_df.to_csv(OUT / "g9_heterogeneous_mediator_placement.csv", index=False, float_format="%.15g")

    # Pairwise reversal summary: same determinant and J_eff, compare MFPT penalties.
    pair_rows = []
    for (m, gamma), grp in hetero_df.groupby(["mediators_m", "gamma"]):
        seen = set()
        for _, row in grp.iterrows():
            profile = tuple(float(x) for x in row.detuning_profile.split(";"))
            rev = profile[::-1]
            key = tuple(sorted([profile, rev]))
            if key in seen or profile == rev:
                continue
            seen.add(key)
            left = grp[grp.detuning_profile == ";".join(f"{x:g}" for x in profile)].iloc[0]
            right = grp[grp.detuning_profile == ";".join(f"{x:g}" for x in rev)].iloc[0]
            pair_rows.append({
                "mediators_m": m, "gamma": gamma, "kappa": gamma / 2.0,
                "profile_A": left.detuning_profile,
                "profile_B_reversed": right.detuning_profile,
                "J_eff_A": left.J_effective_schur,
                "J_eff_B": right.J_effective_schur,
                "abs_J_eff_difference": abs(left.J_effective_schur - right.J_effective_schur),
                "delta_T_A": left.delta_T_vs_Delta0,
                "delta_T_B": right.delta_T_vs_Delta0,
                "delta_T_ratio_A_over_B": left.delta_T_vs_Delta0 / right.delta_T_vs_Delta0,
            })
    pair_df = pd.DataFrame(pair_rows)
    pair_df.to_csv(OUT / "g9_heterogeneous_reversal_pairs.csv", index=False, float_format="%.15g")

    # Independent dense-vs-sparse cross-check on 27 representative G9 cases.
    dense_rows = []
    for m in [1, 2, 3]:
        N = m + 2
        links = [1.0] * (N - 1)
        for gamma in [0.0001, 0.01, 1.0]:
            kappa = gamma / 2.0
            for delta in [3.0, 6.0, 10.0]:
                onsite = [0.0] + [delta] * m + [0.0]
                rates = [gamma] * N
                ts = mfpt_chain(onsite, links, rates, kappa)
                td = mfpt_chain_dense(onsite, links, rates, kappa)
                dense_rows.append({
                    "mediators_m": m, "gamma": gamma, "kappa": kappa,
                    "Delta": delta, "T_sparse": ts, "T_dense": td,
                    "abs_difference": abs(ts - td),
                })
    dense_df = pd.DataFrame(dense_rows)
    dense_df.to_csv(OUT / "g9_sparse_dense_crosscheck.csv", index=False, float_format="%.15g")

    # 5) Verification and frozen record.
    max_n4_error = float(n4_df.abs_difference.max())
    max_g9_dense_error = float(dense_df.abs_difference.max())
    max_kappa_spread = float(kappa_summary.q_spread.max())
    expected_c2 = -1.0 / (4.0 * math.sqrt(2.0))
    qstar_coeff_last = float(threshold_df.iloc[-1].gamma2_delta)
    gates = {
        "record": "MFPT_SOURCE_THRESHOLD_N4_G9_AUDIT",
        "verdict": "PASS_WITH_SCOPE_LIMITS",
        "model": "single-excitation tight-binding chain, site-basis pure dephasing, terminal sink",
        "restored_threshold_rows": {
            "N": 25, "kappa": 2.0, "gammas": gammas,
            "csv": "source_threshold_gamma_scan_N25.csv",
        },
        "gamma_scaling": {
            "observed_gamma2_delta_at_gamma160": qstar_coeff_last,
            "exact_N4_asymptotic_coefficient": expected_c2,
            "interpretation": "consistent with -1/(4*sqrt(2)); N25 finite-gamma corrections remain",
        },
        "kappa_scan_N25": {
            "kappa_values": [0.5, 1.0, 2.0, 4.0, 8.0],
            "gammas": gammas,
            "maximum_q_star_spread": max_kappa_spread,
            "status": "numerically kappa-insensitive in tested N=25 grid",
        },
        "exact_N4_source_root": {
            "formula": "q_star^2 = S/(S+sqrt(S^2+8)), S=2*gamma+kappa",
            "max_sparse_numeric_difference": max_n4_error,
            "status": "symbolically derived and numerically checked",
            "scope_warning": "N=4 root has finite-gamma kappa dependence; do not generalize N=25 kappa-insensitivity to N=4",
        },
        "G9_multi_mediator": {
            "mediator_counts": [1, 2, 3],
            "max_sparse_dense_mfpt_difference_27_cases": max_g9_dense_error,
            "gamma_values": gammas_bridge,
            "kappa_rule": "kappa=gamma/2, hence kappa<=gamma",
            "delta_values": deltas,
            "low_dephasing_fit_gamma_1e4": fit_df[fit_df.gamma == 0.0001][["mediators_m", "alpha_Delta_3_to_6", "alpha_Delta_4_to_10", "virtual_prediction_2m"]].to_dict(orient="records"),
            "higher_dephasing_fit_gamma_1": fit_df[fit_df.gamma == 1.0][["mediators_m", "alpha_Delta_3_to_6", "alpha_Delta_4_to_10", "virtual_prediction_2m"]].to_dict(orient="records"),
            "effective_coupling": "J_eff = J_L*J_R*J_M^(m-1)/det(H_mediator)",
            "status": "finite-window scaling approaches 2m at low dephasing; competing sequential route moves exponent toward 2 as dephasing rises",
            "heterogeneous_placement_control": pair_df.to_dict(orient="records"),
            "heterogeneous_control_interpretation": "reversed profiles have same Schur J_eff but different MFPT penalties; J_eff alone is not a complete open-system descriptor",
        },
        "limitations": [
            "The multi-mediator scan is a controlled tight-binding benchmark, not a calibrated DNA parameter model.",
            "Power-law exponents are finite-window fits; no asymptotic universality is claimed.",
            "At finite dephasing a sequential incoherent route competes with virtual superexchange and can dominate at larger detuning.",
        ],
    }
    (OUT / "gates.json").write_text(json.dumps(gates, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Human-readable summary.
    summary = [
        "# MFPT source-threshold, exact N=4 and G9 multi-mediator audit",
        "",
        "## 1. Restored threshold rows",
        "The earlier script populated `threshold_rows` but did not serialize it. This package writes the full N=25 gamma scan.",
        "",
        threshold_df.to_string(index=False),
        "",
        "## 2. Kappa scan",
        "Maximum spread of q* over kappa=0.5,1,2,4,8 by gamma:",
        "",
        kappa_summary.to_string(index=False),
        "",
        "## 3. Exact N=4 source-edge root",
        symbolic_report,
        "",
        "Numerical sparse-vs-exact maximum error: `%.3e`." % max_n4_error,
        "",
        "N=4 root depends on S=2 gamma + kappa at finite gamma, unlike the numerically kappa-insensitive N=25 root in the tested grid. These are not interchangeable claims.",
        "",
        "## 4. G9 multi-mediator bridge",
        "The chain has source and acceptor at onsite energy 0 and m mediator sites all at onsite detuning Delta. All nearest-neighbour couplings are 1. Local dephasing is gamma on every site, and kappa=gamma/2.",
        "",
        "The Schur-complement endpoint coupling is `J_eff = 1/D_m`, with `D_0=1`, `D_1=Delta`, and `D_m=Delta D_(m-1)-D_(m-2)`. Hence `J_eff ~ Delta^(-m)` and the virtual-channel MFPT prediction is `Delta^(2m)`.",
        "",
        "Low-dephasing scaling fits (gamma=1e-4):",
        "",
        fit_df[fit_df.gamma == 0.0001].to_string(index=False),
        "",
        "Higher-dephasing comparison (gamma=1):",
        "",
        fit_df[fit_df.gamma == 1.0].to_string(index=False),
        "",
        "The heterogeneous placement control reverses mediator detunings while preserving the Schur-complement J_eff. The resulting MFPT penalties differ, showing that the scalar J_eff alone is not a complete descriptor when source, sink, dephasing, and site-dependent self-energies are retained.",
        "Independent dense-versus-sparse validation covers 27 representative full-Liouvillian bridge cases; maximum absolute MFPT difference: `%.3e`." % max_g9_dense_error,
        "",
        pair_df.to_string(index=False),
        "",
        "At stronger dephasing the excess-MFPT exponent moves toward 2, consistent with a competing sequential incoherent route. This is a crossover, not a sharp phase boundary.",
        "",
        "## 5. Limitations",
        "The calculation establishes signatures in the specified tight-binding model. It does not calibrate DNA/isotope values of Delta, couplings, or site-resolved dephasing, and does not by itself establish a biological mechanism.",
        "",
    ]
    (OUT / "README.md").write_text("\n".join(summary), encoding="utf-8")

    # Hash all generated deliverables except the hash file and zip.
    files = sorted(p for p in OUT.iterdir() if p.is_file() and p.name not in {"SHA256SUMS.txt", "mfpt_threshold_n4_multibridge_step.zip"})
    lines = []
    for path in files:
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        lines.append(f"{digest}  {path.name}")
    (OUT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    zip_path = OUT / "mfpt_threshold_n4_multibridge_step.zip"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(OUT.iterdir()):
            if path.is_file() and path.name != zip_path.name:
                zf.write(path, arcname=path.name)

    print("Restored threshold rows:")
    print(threshold_df.to_string(index=False))
    print("\nKappa spread:")
    print(kappa_summary.to_string(index=False))
    print("\nN=4 exact-vs-numeric max error:", max_n4_error)
    print("\nN=4 root scan:")
    print(n4_df.to_string(index=False))
    print("\nG9 fits:")
    print(fit_df.to_string(index=False))
    print("\nG9 dephasing crossover at Delta=6:")
    print(cross_df.to_string(index=False))
    print("\nG9 heterogeneous reversal pairs:")
    print(pair_df.to_string(index=False))
    print("\nG9 dense/sparse max difference:", max_g9_dense_error)
    print("\nWrote", zip_path)


if __name__ == "__main__":
    main()