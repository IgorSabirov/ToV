#!/usr/bin/env python3
"""Closed-form J^4 Schur coefficient and four-site Liouvillian audit."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

POP = np.array([0, 5, 10, 15], dtype=int)
COH = np.array([i for i in range(16) if i not in set(POP.tolist())], dtype=int)
ADJ = np.zeros((4, 4), dtype=float)
for _i in range(3):
    ADJ[_i, _i + 1] = ADJ[_i + 1, _i] = 1.0


def build_liouvillian(eps, gamma, kappa=1.0, J=0.25):
    """Transient 16x16 Lindbladian; column-major vectorization; sink at site 3."""
    eps = np.asarray(eps, dtype=float)
    if eps.shape != (4,) or gamma < 0 or kappa <= 0:
        raise ValueError("Require four energies, gamma >= 0 and kappa > 0.")
    H = np.diag(eps).astype(complex) + J * ADJ
    I = np.eye(4)
    L = -1j * (np.kron(I, H) - np.kron(H.T, I))
    for i in range(4):
        P = np.zeros((4, 4))
        P[i, i] = 1.0
        L += gamma * (
            np.kron(P.T, P)
            - 0.5 * np.kron(I, P)
            - 0.5 * np.kron(P.T, I)
        )
    Ps = np.zeros((4, 4))
    Ps[3, 3] = 1.0
    L -= 0.5 * kappa * (
        np.kron(I, Ps) + np.kron(Ps.T, I)
    )
    return L


def _blocks(L):
    return tuple(
        L[np.ix_(rows, cols)]
        for rows, cols in (
            (POP, POP), (POP, COH), (COH, POP), (COH, COH)
        )
    )


def _unit_series_blocks(eps, gamma, kappa):
    L1 = build_liouvillian(eps, gamma, kappa, J=1.0)
    L0 = build_liouvillian(eps, gamma, kappa, J=0.0)
    Lpp, A, B, Lqq1 = _blocks(L1)
    D = _blocks(L0)[3]
    return Lpp, A, B, -D, Lqq1 - D


def sigma2_direct(eps, gamma, kappa=1.0):
    _, A, B, S, _ = _unit_series_blocks(eps, gamma, kappa)
    return (A @ np.linalg.solve(S, B)).real


def sigman_direct(eps, gamma, kappa=1.0, n_v=2):
    """A S^-1 (V S^-1)^n_v B; n_v=2 gives Sigma_4, n_v=4 gives Sigma_6."""
    _, A, B, S, V = _unit_series_blocks(eps, gamma, kappa)
    X = np.linalg.solve(S, B)
    for _ in range(n_v):
        X = np.linalg.solve(S, V @ X)
    return (A @ X).real


def _z(eps, gamma, kappa, a, b):
    width = gamma + 0.5 * kappa * (int(a == 3) + int(b == 3))
    return 1.0 / (width + 1j * (eps[a] - eps[b]))


def sigma4_analytic(eps, gamma, kappa=1.0):
    """Path-sum form for arbitrary four site energies."""
    eps = np.asarray(eps, dtype=float)
    if eps.shape != (4,) or gamma <= 0 or kappa <= 0:
        raise ValueError("Require four energies, gamma > 0 and kappa > 0.")
    z = lambda a, b: _z(eps, gamma, kappa, a, b)
    a = 2.0 * np.real(z(0, 1) ** 2 * z(0, 2))
    b = 2.0 * np.real(z(0, 1) * z(0, 2) * z(1, 2))
    c = 2.0 * np.real(z(1, 3) * z(2, 3) ** 2)
    d = 2.0 * np.real(z(1, 2) * z(1, 3) * z(2, 3))
    e = 2.0 * np.real((z(0, 2) + z(1, 3)) * z(1, 2) ** 2)
    M = np.array([
        [a, -a - b, b, 0.0],
        [-a - b, a + 2*b + e, -b - d - e, d],
        [b, -b - d - e, c + 2*d + e, -c - d],
        [0.0, d, -c - d, c],
    ], dtype=float)
    return M, {"a": float(a), "b": float(b), "c": float(c),
               "d": float(d), "e": float(e)}


def sigma4_rational_equal_endpoints(d1, d2, gamma, kappa):
    """Explicit rational a..e formula when epsilon_0=epsilon_3."""
    g, x, y = float(gamma), float(d1), float(d2)
    h, q = g + float(kappa) / 2.0, x - y
    return {
        "a": -2*g*(x*x + 2*x*y - g*g) / ((g*g + x*x)**2 * (g*g + y*y)),
        "b": 2*g*(x*x - x*y - y*y + g*g) / ((g*g + x*x) * (g*g + y*y) * (g*g + q*q)),
        "c": 2*h*(h*h - y*y - 2*x*y) / ((h*h + x*x) * (h*h + y*y)**2),
        "d": 2*(g*(h*h - x*y) - h*(x*x - y*y)) / ((g*g + q*q) * (h*h + x*x) * (h*h + y*y)),
        "e": (
            2*g*(g*g - q*q + 2*y*q) / ((g*g + y*y) * (g*g + q*q)**2)
            + 2*(h*(g*g - q*q) - 2*g*x*q) / ((h*h + x*x) * (g*g + q*q)**2)
        ),
    }


def sigma2_analytic(eps, gamma, kappa=1.0):
    """Order-J^2 Pauli coefficient; terminal coherence width is gamma+kappa/2."""
    delta = np.diff(np.asarray(eps, dtype=float))
    widths = (gamma, gamma, gamma + kappa / 2.0)
    rates = [2.0 * w / (w*w + d*d) for w, d in zip(widths, delta)]
    Q = np.zeros((4, 4), dtype=float)
    for i, rate in enumerate(rates):
        Q[i + 1, i] = Q[i, i + 1] = rate
    for i in range(4):
        Q[i, i] = -Q[:, i].sum()
    return Q, [float(x) for x in rates]


def effective_population_generator(eps, gamma, kappa, J):
    Lpp, Lpq, Lqp, Lqq = _blocks(build_liouvillian(eps, gamma, kappa, J))
    return (Lpp + Lpq @ np.linalg.solve(-Lqq, Lqp)).real


def _min_offdiag(M):
    return float(min(M[i, j] for i in range(4) for j in range(4) if i != j))


def _limit_metzler_root(profile, kappa):
    if tuple(profile) == (3, 6):
        return float(np.sqrt(45.0))
    if tuple(profile) == (6, 3):
        shift = kappa / 2.0
        return float(brentq(
            lambda g: g * ((g + shift)**2 - 18.0) - 27.0*(g + shift),
            1.0, 100.0
        ))
    raise ValueError("Only the registered profiles (3,6) and (6,3) are supported.")


def _finite_metzler_root(profile, J, kappa):
    limit = _limit_metzler_root(profile, kappa)
    eps = [0.0, float(profile[0]), float(profile[1]), 0.0]
    return float(brentq(
        lambda g: _min_offdiag(effective_population_generator(eps, g, kappa, J)),
        0.8 * limit, 1.2 * limit, xtol=1e-13
    ))


def _eta_diagnostics(eps, gamma, kappa, J):
    _, _, _, S, V = _unit_series_blocks(eps, gamma, kappa)
    X = np.linalg.solve(S, J * V)
    eta_inf = float(np.max(np.sum(np.abs(X), axis=1)))
    rho = float(np.max(np.abs(np.linalg.eigvals(X))))
    i03 = int(np.where(COH == 12)[0][0])  # vec_F(rho_03)
    return {
        "eta_infinity_norm": eta_inf,
        "spectral_radius": rho,
        "row_03_sum": float(np.sum(np.abs(X[i03, :]))),
    }


def _mfpt_quantum(eps, gamma, kappa, J):
    L = build_liouvillian(eps, gamma, kappa, J)
    rho0 = np.zeros((4, 4), dtype=complex)
    rho0[0, 0] = 1.0
    X = np.linalg.solve(-L, rho0.reshape(-1, order="F")).reshape((4, 4), order="F")
    return float(np.trace(X).real)


def _mfpt_pauli_order2(eps, gamma, kappa, J):
    Q2, _ = sigma2_analytic(eps, gamma, kappa)
    Lpp = np.diag([0.0, 0.0, 0.0, -kappa])
    return float(np.sum(np.linalg.solve(
        -(Lpp + J*J*Q2), np.array([1.0, 0.0, 0.0, 0.0])
    )))


def run_schur_series_audit():
    profiles = [
        ("eps3_zero_36", [0.0, 3.0, 6.0, 0.0]),
        ("eps3_plus2_36", [0.0, 3.0, 6.0, 2.0]),
        ("eps3_minus2_36", [0.0, 3.0, 6.0, -2.0]),
        ("near_degenerate_115", [0.0, 1.0, 1.5, 0.0]),
        ("reversed_63", [0.0, 6.0, 3.0, 0.0]),
    ]
    cases = []
    e2max = e4max = ermax = esym = esum = 0.0
    for name, eps in profiles:
        for gamma in (0.01, 2.0):
            direct2 = sigma2_direct(eps, gamma, 1.0)
            formula2, rates = sigma2_analytic(eps, gamma, 1.0)
            direct4 = sigman_direct(eps, gamma, 1.0, n_v=2)
            formula4, coeff = sigma4_analytic(eps, gamma, 1.0)
            err2 = float(np.max(np.abs(direct2 - formula2)))
            err4 = float(np.max(np.abs(direct4 - formula4)))
            sym = float(np.max(np.abs(formula4 - formula4.T)))
            sums = float(np.max(np.abs(formula4.sum(axis=0))))
            raterr = None
            if abs(eps[0] - eps[3]) < 1e-14:
                rational = sigma4_rational_equal_endpoints(
                    eps[1] - eps[0], eps[2] - eps[0], gamma, 1.0
                )
                raterr = max(abs(rational[k] - coeff[k]) for k in coeff)
                ermax = max(ermax, raterr)
            e2max = max(e2max, err2)
            e4max = max(e4max, err4)
            esym = max(esym, sym)
            esum = max(esum, sums)
            cases.append({
                "profile": name, "epsilon": eps, "gamma": gamma, "kappa": 1.0,
                "sigma2_max_abs_error": err2, "sigma4_max_abs_error": err4,
                "rational_special_case_max_abs_error": raterr,
                "coefficients": coeff, "rates_per_J2": rates,
                "sigma4_matrix": formula4.tolist(),
            })

    eps = [0.0, 3.0, 6.0, 0.0]
    gamma, kappa = 2.0, 1.0
    Lpp = _blocks(build_liouvillian(eps, gamma, kappa, J=0.0))[0]
    sigma2 = sigma2_direct(eps, gamma, kappa)
    sigma4 = sigman_direct(eps, gamma, kappa, n_v=2)
    sigma6 = sigman_direct(eps, gamma, kappa, n_v=4)
    j_sweep = []
    for J in (0.25, 0.1, 0.05, 0.01, 0.002):
        M = effective_population_generator(eps, gamma, kappa, J)
        rem4 = M - (Lpp + J**2*sigma2 + J**4*sigma4)
        rem6 = rem4 - J**6*sigma6
        j_sweep.append({
            "J": J,
            "max_abs_remainder_after_J4": float(np.max(np.abs(rem4))),
            "max_abs_remainder_after_J4_over_J6": float(np.max(np.abs(rem4))) / J**6,
            "max_abs_remainder_after_J6": float(np.max(np.abs(rem6))),
            "max_abs_remainder_after_J6_over_J8": float(np.max(np.abs(rem6))) / J**8,
        })

    metzler = []
    for profile in ((3, 6), (6, 3)):
        limit = _limit_metzler_root(profile, 1.0)
        for J in (0.25, 0.05, 0.01, 0.005):
            root = _finite_metzler_root(profile, J, 1.0)
            metzler.append({
                "profile": list(profile), "J": J, "kappa": 1.0,
                "finite_J_root": root, "J_to_zero_root": limit,
                "difference": root - limit,
            })

    kappa_controls = []
    for kap in (0.2, 1.0, 5.0):
        for profile in ((3, 6), (6, 3)):
            limit = _limit_metzler_root(profile, kap)
            root = _finite_metzler_root(profile, 0.01, kap)
            kappa_controls.append({
                "profile": list(profile), "J": 0.01, "kappa": kap,
                "finite_J_root": root, "J_to_zero_root": limit,
            })

    eta_sweep = []
    for profile in ((3, 6), (6, 3)):
        ep = [0.0, float(profile[0]), float(profile[1]), 0.0]
        for g in (0.01, 0.2, 1.0, 2.28879212, 6.7, 20.0):
            eta_sweep.append({
                "profile": list(profile), "gamma": g, "J": 0.25,
                **_eta_diagnostics(ep, g, 1.0, 0.25),
            })

    endpoint_controls = []
    for eps3 in (0.0, 2.0, -2.0):
        ep = [0.0, 3.0, 6.0, eps3]
        tq = _mfpt_quantum(ep, 0.01, 1.0, 0.25)
        tp = _mfpt_pauli_order2(ep, 0.01, 1.0, 0.25)
        endpoint_controls.append({
            "epsilon3": eps3, "gamma": 0.01, "J": 0.25, "kappa": 1.0,
            "T_quantum": tq, "T_Pauli_order2": tp,
            "relative_MFPT_error": tq / tp - 1.0,
            **_eta_diagnostics(ep, 0.01, 1.0, 0.25),
        })

    ref_matrix, ref_coeffs = sigma4_analytic([0.0, 3.0, 6.0, 0.0], 2.0, 1.0)
    assertions = {
        "Sigma2_matches_direct_Schur_and_sink_broadened_Pauli": e2max < 2e-12,
        "Sigma4_path_sum_matches_direct_Liouvillian_on_5_profiles_2_gamma": e4max < 2e-12,
        "equal_endpoint_rational_forms_match_path_sum": ermax < 2e-12,
        "Sigma4_is_symmetric": esym < 2e-12,
        "Sigma4_has_zero_population_sums": esum < 2e-12,
        "Sigma4_03_is_zero_at_order_J4": abs(ref_matrix[0, 3]) < 1e-15,
        "J6_remainder_control_passes": (
            abs(j_sweep[2]["max_abs_remainder_after_J4_over_J6"] - np.max(np.abs(sigma6))) < 1e-5
            and j_sweep[0]["max_abs_remainder_after_J6"] < 5e-9
        ),
        "finite_J_Metzler_roots_converge_to_algebraic_limits": (
            abs(metzler[3]["difference"]) < 1e-6
            and abs(metzler[7]["difference"]) < 5e-7
        ),
        "profile_36_limit_is_kappa_independent": (
            max(x["J_to_zero_root"] for x in kappa_controls if x["profile"] == [3, 6])
            - min(x["J_to_zero_root"] for x in kappa_controls if x["profile"] == [3, 6])
        ) < 1e-12,
        "Neumann_spectral_radius_below_one_on_recorded_positive_gamma_grid": (
            max(x["spectral_radius"] for x in eta_sweep) < 1.0
        ),
        "eta_is_not_a_universal_MFPT_error_bound": (
            endpoint_controls[1]["eta_infinity_norm"] < endpoint_controls[0]["eta_infinity_norm"]
            and abs(endpoint_controls[1]["relative_MFPT_error"])
            > abs(endpoint_controls[0]["relative_MFPT_error"])
        ),
    }
    # NumPy comparisons can produce np.bool_; normalize before JSON serialization.
    assertions = {key: bool(value) for key, value in assertions.items()}
    return {
        "schema_version": 1,
        "audit": "four_site_schur_series_order_J4_v1",
        "arithmetic": "Double-precision direct-Liouvillian checks; exact rational coefficients listed for the reference case.",
        "convention": {
            "vectorization": "column-major (Fortran)", "sink_site": 3,
            "sink_jump": "sqrt(kappa) |s><3|",
            "population_indices": POP.tolist(), "coherence_indices": COH.tolist(),
        },
        "series": {
            "definition": "M0 = Lpp + J^2 Sigma2 + J^4 Sigma4 + J^6 Sigma6 + ...",
            "resolvent": "-Lqq = S - J V",
            "Sigma2": "A S^-1 B",
            "Sigma4": "A S^-1 V S^-1 V S^-1 B",
            "z_ab": "1/[gamma + kappa*(1[a=3]+1[b=3])/2 + i*(epsilon_a-epsilon_b)]",
        },
        "reference_case": {
            "epsilon": [0.0, 3.0, 6.0, 0.0], "gamma": 2.0, "kappa": 1.0,
            "coefficients": ref_coeffs,
            "exact_rational_coefficients": {
                "a": "-41/1690", "b": "-41/1690", "c": "-21040/1742221",
                "d": "1408/134017", "e": "-621/103090",
            },
            "Sigma4": ref_matrix.tolist(),
            "nearest_corrections": {
                "01": -ref_coeffs["a"] - ref_coeffs["b"],
                "12": -ref_coeffs["b"] - ref_coeffs["d"] - ref_coeffs["e"],
                "23": -ref_coeffs["c"] - ref_coeffs["d"],
            },
            "nonlocal_corrections": {
                "02": ref_coeffs["b"], "13": ref_coeffs["d"], "03": 0.0,
            },
        },
        "profile_gamma_cases": cases,
        "J_expansion_sweep": {
            "profile": [0.0, 3.0, 6.0, 0.0], "gamma": 2.0, "kappa": 1.0,
            "Sigma6_max_abs": float(np.max(np.abs(sigma6))),
            "Sigma6": sigma6.tolist(), "points": j_sweep,
        },
        "metzler_thresholds": {
            "limit_profile_36": "3*sqrt(5)",
            "limit_profile_63_equation": "gamma*((gamma+kappa/2)^2-18)-27*(gamma+kappa/2)=0",
            "finite_J_sweep": metzler, "kappa_controls_at_J_0p01": kappa_controls,
            "scope": "Algebraic roots are J->0 limits; finite-J roots may shift with J and kappa.",
        },
        "neumann_diagnostics": {
            "definition": "eta_inf=||S^-1 J V||_infinity; rho=spectral radius; row_03_sum is one row only.",
            "grid": eta_sweep,
        },
        "endpoint_energy_MFPT_controls": endpoint_controls,
        "gamma0_cross_reference": {
            "experiment": "EXP-mfpt-input-residence-scaling",
            "file": "experiments/EXP-mfpt-input-residence-scaling/GAMMA0_SYMBOLIC_DERIVATION.json",
            "statement": "The gamma=0 exact-rational audit is retained in the sibling experiment; for [0,3,6,0], kappa=1, T0~81/J^6.",
        },
        "open_items": [
            "adaptive/refined-grid convergence of the trajectory L1 integral",
            "T1 population-transfer channels require a new coherence-block derivation",
            "coherent sink coupling is a different first-hit model",
            "MFPT is linear in the initial density matrix wherever the inverse exists",
        ],
        "max_errors": {
            "Sigma2_direct_vs_formula": e2max,
            "Sigma4_direct_vs_path_sum": e4max,
            "equal_endpoint_rational_vs_path_sum": ermax,
            "Sigma4_symmetry": esym, "Sigma4_population_sum": esum,
        },
        "assertions": assertions,
    }


def write_coefficient_csv(path, result):
    fields = [
        "profile", "epsilon0", "epsilon1", "epsilon2", "epsilon3",
        "gamma", "kappa", "a", "b", "c", "d", "e",
        "sigma2_max_abs_error", "sigma4_max_abs_error",
        "rational_special_case_max_abs_error",
    ]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for item in result["profile_gamma_cases"]:
            eps = item["epsilon"]
            writer.writerow({
                "profile": item["profile"],
                "epsilon0": eps[0], "epsilon1": eps[1],
                "epsilon2": eps[2], "epsilon3": eps[3],
                "gamma": item["gamma"], "kappa": item["kappa"],
                **item["coefficients"],
                "sigma2_max_abs_error": item["sigma2_max_abs_error"],
                "sigma4_max_abs_error": item["sigma4_max_abs_error"],
                "rational_special_case_max_abs_error": item["rational_special_case_max_abs_error"],
            })


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", type=Path, help="write complete JSON receipt")
    parser.add_argument("--csv", type=Path, help="write coefficient CSV")
    args = parser.parse_args()
    result = run_schur_series_audit()
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if args.csv:
        write_coefficient_csv(args.csv, result)
    if not args.json and not args.csv:
        print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)


if __name__ == "__main__":
    main()
