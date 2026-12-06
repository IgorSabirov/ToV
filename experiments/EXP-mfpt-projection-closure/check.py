#!/usr/bin/env python3
"""Reproduce the four-site Lindblad MFPT and projection-closure controls.

Run from the repository root:
    python experiments/EXP-mfpt-projection-closure/check.py --profile deep

The model is a single excitation on four sites, local pure dephasing, and an
absorbing sink on site 3. All vectorization is column-major (Fortran order).
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eigvals
from projection_contracts import run_projection_contracts
from memory_kernel import memory_kernel, memory_kernel_diagnostics
from channel_responsibility import (channel_responsibility, evaluate_memory_tail_envelope, generator_structure_audit, memory_envelope_scan, prepare_memory_kernel_spectrum, reconstruct_memory_kernel)
from classical_threshold_scan import run_classical_threshold_scan, validate_reference_files
from classical_threshold_structure import (run_classical_threshold_structure_audit, validate_reference_files as validate_structure_reference_files)
from schur_series import run_schur_series_audit
from laplace_memory_sweep import run_laplace_memory_sweep, public_laplace_memory_summary
from two_level_limit_scan import run_two_level_limit_scan
from two_level_threshold import threshold_asymptotic_audit
from asymptotic_boundary_frequency_audit import run_boundary_frequency_audit
from endpoint_pole_residue import run_endpoint_pole_residue_audit
from endpoint_generalized_laurent import run_generalized_laurent_audit
from endpoint_approximation import run_endpoint_approximation_audit

HERE = Path(__file__).resolve().parent
J0 = 0.25
KAPPA0 = 1.0
POP = np.array([0, 5, 10, 15], dtype=int)
COH = np.array([i for i in range(16) if i not in set(POP)], dtype=int)


def build(dets, gamma, J=J0, kappa=KAPPA0, source=0, sink=3):
    """Return H and the transient (no sink state) 16x16 Liouvillian."""
    d1, d2 = map(float, dets)
    if gamma < 0 or J <= 0 or kappa <= 0:
        raise ValueError("Require gamma >= 0, J > 0 and kappa > 0.")
    if source == sink or not (0 <= source < 4 and 0 <= sink < 4):
        raise ValueError("Source and sink must be distinct valid site indices.")

    H = np.zeros((4, 4), dtype=complex)
    H[1, 1], H[2, 2] = d1, d2
    for i in range(3):
        H[i, i + 1] = H[i + 1, i] = J

    I = np.eye(4)
    L = -1j * (np.kron(I, H) - np.kron(H.T, I))

    # Each local projector contributes gamma to the decay of an off-diagonal
    # density-matrix element under this convention.
    for i in range(4):
        P = np.zeros((4, 4))
        P[i, i] = 1.0
        L += gamma * (
            np.kron(P.T, P)
            - 0.5 * np.kron(I, P)
            - 0.5 * np.kron(P.T, I)
        )

    P_sink = np.zeros((4, 4))
    P_sink[sink, sink] = 1.0
    L -= 0.5 * kappa * (
        np.kron(I, P_sink) + np.kron(P_sink.T, I)
    )
    return H, L


def solve_general(A, b):
    """Use a general dense solve; avoid matrix-structure auto-classification."""
    return np.linalg.solve(np.asarray(A), np.asarray(b))


def mfpt(dets, gamma, J=J0, kappa=KAPPA0, source=0, sink=3):
    """Exact mean first-passage time from (-L) X = |source><source|."""
    _, L = build(dets, gamma, J, kappa, source, sink)
    rho0 = np.zeros((4, 4), dtype=complex)
    rho0[source, source] = 1.0
    xvec = solve_general(-L, rho0.reshape(-1, order="F"))
    X = xvec.reshape((4, 4), order="F")
    return float(np.trace(X).real), X, L


def classical_mfpt(dets, gamma, J=J0, kappa=KAPPA0, mode="bond"):
    """Sequential-rate approximation; mode='bond' fixes the middle detuning."""
    if gamma <= 0:
        return math.inf
    d1, d2 = map(float, dets)
    if mode == "bond":
        detunings = (d1, d2 - d1, -d2)
    elif mode == "naive":
        detunings = (d1, d2, d2)
    else:
        raise ValueError("mode must be 'bond' or 'naive'")
    rates = [2 * J * J * gamma / (gamma * gamma + d * d)
             for d in detunings]
    return sum((i + 1) / rates[i] for i in range(3)) + 4 / kappa


def classical_mfpt_sink_broadened(dets, gamma, J=J0, kappa=KAPPA0):
    """Pairwise adiabatic-elimination estimate with sink broadening on bond 3.

    This is an approximation, not an exact elimination of the full coherence
    block: it neglects coupling between different coherences.
    """
    if gamma <= 0:
        return math.inf
    d1, d2 = map(float, dets)
    detunings = (d1, d2 - d1, -d2)
    widths = (gamma, gamma, gamma + kappa / 2)
    rates = [
        2 * J * J * width / (width * width + detuning * detuning)
        for width, detuning in zip(widths, detunings)
    ]
    return sum((i + 1) / rates[i] for i in range(3)) + 4 / kappa


def population_coherence_reduction_reference_pattern(dets, J=J0, kappa=KAPPA0):
    """Boolean mask of structurally nonzero off-diagonal entries of M0."""
    _, L = build(dets, 1.0, J, kappa)
    Lpp = L[np.ix_(POP, POP)]
    Lpc = L[np.ix_(POP, COH)]
    Lcp = L[np.ix_(COH, POP)]
    Lcc = L[np.ix_(COH, COH)]
    M0 = Lpp + Lpc @ solve_general(-Lcc, Lcp)
    mask = np.abs(M0) > 1e-14
    np.fill_diagonal(mask, False)
    return mask


def population_coherence_reduction(dets, gamma, J=J0, kappa=KAPPA0):
    """Exact Schur/Feshbach reduction from 16 Liouville components to 4 pops."""
    _, L = build(dets, gamma, J, kappa)
    Lpp = L[np.ix_(POP, POP)]
    Lpc = L[np.ix_(POP, COH)]
    Lcp = L[np.ix_(COH, POP)]
    Lcc = L[np.ix_(COH, COH)]

    def sigma(s):
        # Sigma(s)=L_PC (sI-L_CC)^(-1) L_CP.
        A = s * np.eye(len(COH), dtype=complex) - Lcc
        return Lpc @ solve_general(A, Lcp)

    M0 = Lpp + sigma(0.0)
    p0 = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    integrated_p = solve_general(-M0, p0)
    reduced_mfpt = float(integrated_p.sum().real)

    # Exact moments of the absorption-time distribution, and the moments
    # predicted by replacing the frequency-dependent Sigma(s) by Sigma(0).
    b = np.zeros(16, dtype=complex)
    b[0] = 1.0
    A = -L
    full_vectors = [b]
    for _ in range(3):
        full_vectors.append(solve_general(A, full_vectors[-1]))
    full_moments = [
        math.factorial(n) * full_vectors[n][POP].sum().real
        for n in (1, 2, 3)
    ]

    A0 = -M0
    red_vectors = [p0]
    for _ in range(3):
        red_vectors.append(solve_general(A0, red_vectors[-1]))
    static_moments = [
        math.factorial(n) * red_vectors[n].sum().real
        for n in (1, 2, 3)
    ]

    lam_p = float(-np.max(eigvals(M0).real))
    lam_q = float(-np.max(eigvals(Lcc).real))
    eps_sigma = float(
        np.linalg.norm(sigma(lam_p) - sigma(0.0), 2)
        / np.linalg.norm(sigma(0.0), 2)
    )
    offdiag = M0.copy()
    np.fill_diagonal(offdiag, 0.0)
    active = population_coherence_reduction_reference_pattern(dets, J, kappa)
    min_offdiag = float(offdiag.real[active].min())
    return {
        "M0": M0,
        "sigma0": sigma(0.0),
        "mfpt_reduced": reduced_mfpt,
        "full_moments": full_moments,
        "static_sigma0_moments": static_moments,
        "static_moment_relative_errors": [
            static_moments[i] / full_moments[i] - 1.0 for i in range(3)
        ],
        "lambda_population": lam_p,
        "lambda_coherence": lam_q,
        "lambda_ratio": lam_p / lam_q,
        "epsilon_sigma_at_lambda_population": eps_sigma,
        "min_real_offdiagonal_M0": min_offdiag,
        "column_sum_residual": float(
            np.max(np.abs(M0.sum(axis=0) - np.array([0, 0, 0, -kappa])))
        ),
    }


def feshbach_endpoint_matrix(dets, J=J0, energy=0.0):
    """Hilbert-space Feshbach matrix on endpoints {0,3}; internal sites {1,2}."""
    H = np.zeros((4, 4), dtype=complex)
    H[1, 1], H[2, 2] = map(float, dets)
    for i in range(3):
        H[i, i + 1] = H[i + 1, i] = J
    P = np.array([0, 3], dtype=int)
    Q = np.array([1, 2], dtype=int)
    Hpp = H[np.ix_(P, P)]
    Hpq = H[np.ix_(P, Q)]
    Hqp = H[np.ix_(Q, P)]
    Hqq = H[np.ix_(Q, Q)]
    return Hpp + Hpq @ solve_general(
        energy * np.eye(2, dtype=complex) - Hqq, Hqp
    )


def main(profile):
    gammas = [
        1e-6, 2e-6, 3e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1,
        0.25831117762725464, 0.3, 1.0, 1.6288, 10.0, 100.0,
        1000.0, 1e4, 1e5,
    ]
    table = []
    for g in gammas:
        t36 = mfpt((3, 6), g)[0]
        t63 = mfpt((6, 3), g)[0]
        table.append({
            "gamma": g,
            "T_36": t36,
            "T_63": t63,
            "ratio_63_over_36": t63 / t36,
            "classical_bond_ratio": (
                classical_mfpt((6, 3), g) / classical_mfpt((3, 6), g)
            ),
            "classical_naive_ratio": (
                classical_mfpt((6, 3), g, mode="naive")
                / classical_mfpt((3, 6), g, mode="naive")
            ),
            "classical_sink_broadened_ratio": (
                classical_mfpt_sink_broadened((6, 3), g)
                / classical_mfpt_sink_broadened((3, 6), g)
            ),
            "T36_minus_classical_bond": (
                t36 - classical_mfpt((3, 6), g)
            ),
            "T63_minus_classical_bond": (
                t63 - classical_mfpt((6, 3), g)
            ),
            "T36_minus_sink_broadened": (
                t36 - classical_mfpt_sink_broadened((3, 6), g)
            ),
            "T63_minus_sink_broadened": (
                t63 - classical_mfpt_sink_broadened((6, 3), g)
            ),
        })

    def ratio_log(log_gamma):
        g = 10.0 ** log_gamma
        return mfpt((6, 3), g)[0] / mfpt((3, 6), g)[0] - 1.0

    root1 = 10.0 ** brentq(ratio_log, -8.0, -4.0, xtol=1e-13)
    root2 = 10.0 ** brentq(ratio_log, -2.0, 0.0, xtol=1e-13)

    max_opt = minimize_scalar(
        lambda x: -(
            mfpt((6, 3), 10.0 ** x)[0] / mfpt((3, 6), 10.0 ** x)[0]
        ),
        bounds=(-4.0, -1.0), method="bounded",
        options={"xatol": 1e-10},
    )
    min_opt = minimize_scalar(
        lambda x: (
            mfpt((6, 3), 10.0 ** x)[0] / mfpt((3, 6), 10.0 ** x)[0]
        ),
        bounds=(0.0, 1.0), method="bounded",
        options={"xatol": 1e-10},
    )
    gamma_max, gamma_min = float(10.0 ** max_opt.x), float(10.0 ** min_opt.x)
    ratio_max, ratio_min = float(-max_opt.fun), float(min_opt.fun)

    n_scan = 501 if profile == "deep" else 101
    scan_gammas = np.logspace(-12, 5, n_scan)
    scan_values = [
        mfpt((6, 3), g)[0] / mfpt((3, 6), g)[0] - 1.0
        for g in scan_gammas
    ]
    sign_brackets = [
        [float(scan_gammas[i]), float(scan_gammas[i + 1])]
        for i in range(len(scan_gammas) - 1)
        if scan_values[i] * scan_values[i + 1] < 0
    ]

    # Exact P/Q memory-kernel audit on the same declared gamma grid,
    # augmented with the two independently solved MFPT roots.
    memory_gammas = sorted(set(
        [float(g) for g in scan_gammas] + [float(root1), float(root2)]
    ))
    memory_scan = []
    for g in memory_gammas:
        for dets, label in [((3, 6), "36"), ((6, 3), "63")]:
            _, L_mem = build(dets, g)
            memory_scan.append({
                "gamma": float(g),
                "profile": label,
                **memory_kernel_diagnostics(L_mem),
            })

    memory_by_gamma = {}
    for row in memory_scan:
        g = row["gamma"]
        memory_by_gamma.setdefault(g, 0.0)
        memory_by_gamma[g] = max(
            memory_by_gamma[g], row["kernel_norm_ratio_at_1_tau_full"]
        )
    memory_cutoff = 1e-2
    memory_exceedances = [
        g for g, value in memory_by_gamma.items() if value >= memory_cutoff
    ]
    memory_last_exceedance = max(memory_exceedances)
    memory_after = sorted(g for g in memory_by_gamma if g > memory_last_exceedance)
    memory_first_after = memory_after[0] if memory_after else None
    memory_sustained_below = bool(memory_after) and all(
        memory_by_gamma[g] < memory_cutoff for g in memory_after
    )
    memory_tail_cutoff = {
        "metric": "max_profiles ||K(1/lambda_full)||_2 / ||K(0)||_2",
        "population_clock": "tau_full = 1 / lambda_full; lambda_full = -max Re eig(L)",
        "relative_cutoff": memory_cutoff,
        "last_grid_gamma_at_or_above_cutoff": memory_last_exceedance,
        "first_grid_gamma_after_last_exceedance": memory_first_after,
        "all_later_grid_points_below_cutoff": memory_sustained_below,
        "gamma_2_over_last_exceedance": root2 / memory_last_exceedance,
        "interpretation": "finite-grid operational bound, not a universal critical gamma",
    }
    memory_root_diagnostics = {}
    for g, root_label in [(root1, "gamma_1"), (root2, "gamma_2")]:
        for dets, profile_label in [((3, 6), "36"), ((6, 3), "63")]:
            _, L_mem = build(dets, g)
            memory_root_diagnostics[f"{root_label}_profile_{profile_label}"] = (
                memory_kernel_diagnostics(L_mem)
            )

    # Exact structural identities, spectral memory envelope and six-channel audit.
    structure_audit = generator_structure_audit(
        build, [0.0, 1e-6, root1, 1e-2, root2, 1.0], kappa=KAPPA0
    )
    L36_zero = build((3, 6), 0.0)[1]
    L63_zero = build((6, 3), 0.0)[1]
    envelope_scan = memory_envelope_scan(L36_zero, L63_zero, profile)
    spectrum36 = prepare_memory_kernel_spectrum(L36_zero)
    spectrum63 = prepare_memory_kernel_spectrum(L63_zero)

    def envelope_max(gamma):
        return max(
            evaluate_memory_tail_envelope(spectrum36, gamma)["phase_independent_envelope"],
            evaluate_memory_tail_envelope(spectrum63, gamma)["phase_independent_envelope"],
        )

    gamma_memory_envelope_1pct = float(10.0 ** brentq(
        lambda logg: envelope_max(10.0 ** logg) - 1e-2,
        math.log10(5e-6), math.log10(7e-6), xtol=1e-13
    ))
    envelope_at_root = float(envelope_max(gamma_memory_envelope_1pct))
    envelope_at_6p36e6 = float(envelope_max(6.36e-6))

    laplace_memory_sweep_result = run_laplace_memory_sweep(
        build,
        root1,
        root2,
        envelope_gamma=gamma_memory_envelope_1pct,
    )

    spectral_expm_errors = {}
    for dets, label, spectrum in [
        ((3, 6), "36", spectrum36), ((6, 3), "63", spectrum63)
    ]:
        for gamma in [1e-6, root1, 6.36e-6, 1e-4]:
            _, L_direct = build(dets, gamma)
            lambda_full_direct = -float(np.max(eigvals(L_direct).real))
            tau_direct = 1.0 / lambda_full_direct
            K_direct = memory_kernel(L_direct, tau_direct)
            K_spectral = reconstruct_memory_kernel(spectrum, gamma, tau_direct)
            spectral_expm_errors[f"{label}:{gamma:.16g}"] = float(
                np.linalg.norm(K_direct - K_spectral, 2)
                / max(np.linalg.norm(K_direct, 2), 1e-300)
            )
    max_spectral_expm_error = max(spectral_expm_errors.values())

    channel_snapshots = {}
    for channel_key, gamma, ablate in [
        ("gamma_1e-6", 1e-6, True),
        ("gamma_1", root1, False),
        ("gamma_0p01", 1e-2, True),
        ("gamma_2", root2, False),
        ("gamma_1p0", 1.0, True),
    ]:
        channel_snapshots[channel_key] = channel_responsibility(
            build((3, 6), gamma)[1], build((6, 3), gamma)[1],
            gamma, compute_ablations=ablate
        )
    channel_sum_error = max(
        v["linear_channel_sum_relative_to_total_variation"]
        for v in channel_snapshots.values()
    )
    channel_sigma_sum_error = max(
        v["profiles"][p]["sigma_sum_relative_error"]
        for v in channel_snapshots.values() for p in ("36", "63")
    )
    channel_condition_max = max(
        v["profiles"][p]["eigenbasis_condition_number"]
        for v in channel_snapshots.values() for p in ("36", "63")
    )
    rho01_live = channel_snapshots["gamma_1"]["profiles"]["63"]["modes"]["01"]
    expected_ablation_flips = {
        "gamma_1e-6": ["01", "02", "03", "12"],
        "gamma_0p01": ["23"],
        "gamma_1p0": ["01"],
    }
    ablation_flips_match = all(
        channel_snapshots[k]["sign_flip_channels"] == expected
        for k, expected in expected_ablation_flips.items()
    )

    static_ratio_controls = {}
    for g in [1e-6, root1, 1e-2, root2, 1.0]:
        t36_static = population_coherence_reduction((3, 6), g)["mfpt_reduced"]
        t63_static = population_coherence_reduction((6, 3), g)["mfpt_reduced"]
        t36_full = mfpt((3, 6), g)[0]
        t63_full = mfpt((6, 3), g)[0]
        static_ratio_controls[f"{g:.16g}"] = {
            "ratio_from_static_Sigma0": t63_static / t36_static,
            "ratio_from_full_Liouvillian": t63_full / t36_full,
            "absolute_ratio_difference": abs(
                t63_static / t36_static - t63_full / t36_full
            ),
        }
    static_ratio_error = max(
        row["absolute_ratio_difference"] for row in static_ratio_controls.values()
    )
    static_ratio_signs = (
        static_ratio_controls["1e-06"]["ratio_from_static_Sigma0"] < 1.0
        and static_ratio_controls["0.01"]["ratio_from_static_Sigma0"] > 1.0
        and static_ratio_controls["1"]["ratio_from_static_Sigma0"] < 1.0
    )

    t36_0 = mfpt((3, 6), 0.0)[0]
    t63_0 = mfpt((6, 3), 0.0)[0]
    reflection_gammas = [0.0, 1e-6, 1e-4, 1e-2, root2, 1.0, 10.0]
    reflection_errors = []
    for g in reflection_gammas:
        a = mfpt((3, 6), g, source=0, sink=3)[0]
        b = mfpt((6, 3), g, source=3, sink=0)[0]
        reflection_errors.append(abs(a - b) / max(abs(a), abs(b), 1.0))

    diagnostic_gammas = [root1, 1e-4, 1e-2, root2, 1.0, 10.0]
    diagnostics = {}
    for g in diagnostic_gammas:
        for dets, label in [((3, 6), "36"), ((6, 3), "63")]:
            red = population_coherence_reduction(dets, g)
            full = mfpt(dets, g)[0]
            diagnostics[f"gamma={g:.16g},profile={label}"] = {
                "T_full": full,
                "T_from_exact_Sigma0": red["mfpt_reduced"],
                "relative_MFPT_difference": (
                    red["mfpt_reduced"] / full - 1.0
                ),
                "lambda_population": red["lambda_population"],
                "lambda_coherence": red["lambda_coherence"],
                "lambda_ratio": red["lambda_ratio"],
                "epsilon_sigma": red["epsilon_sigma_at_lambda_population"],
                "static_moment_relative_errors": red[
                    "static_moment_relative_errors"
                ],
                "min_real_offdiagonal_M0": red[
                    "min_real_offdiagonal_M0"
                ],
                "column_sum_residual": red["column_sum_residual"],
            }

    metzler_thresholds = {}
    for dets, label, bracket in [
        ((3, 6), "36", (6.6, 6.8)),
        ((6, 3), "63", (6.3, 6.5)),
    ]:
        def min_offdiag_at_log(logg):
            return population_coherence_reduction(dets, 10.0 ** logg)[
                "min_real_offdiagonal_M0"
            ]
        root_log = brentq(
            min_offdiag_at_log, math.log10(bracket[0]),
            math.log10(bracket[1]), xtol=1e-11
        )
        metzler_thresholds[label] = float(10.0 ** root_log)

    heff_36 = feshbach_endpoint_matrix((3, 6))
    heff_63 = feshbach_endpoint_matrix((6, 3))
    jeff_36 = float(heff_36[0, 1].real)
    jeff_63 = float(heff_63[0, 1].real)

    spectral = {}
    for g in [0.0, root1, 1e-4, 1e-2, root2, 1.0]:
        _, _, L = mfpt((3, 6), g)
        max_real = float(np.max(eigvals(L).real))
        spectral[f"{g:.16g}"] = {
            "max_real_eigenvalue": max_real,
            "inverse_spectral_decay_scale": -1.0 / max_real,
            "MFPT": mfpt((3, 6), g)[0],
        }

    numerical = {}
    for g in [0.0, 1e-8, 1e-6, root1, 1e-4, 1e-2, 1.0, 1e5]:
        t, X, L = mfpt((3, 6), g)
        b = np.zeros(16, dtype=complex)
        b[0] = 1.0
        x = solve_general(-L, b)
        residual = np.linalg.norm((-L) @ x - b) / np.linalg.norm(b)
        Xh = (X + X.conj().T) / 2.0
        numerical[f"{g:.16g}"] = {
            "condition_number_2": float(np.linalg.cond(-L)),
            "relative_linear_residual": float(residual),
            "integrated_sink_probability": float(KAPPA0 * X[3, 3].real),
            "min_eigenvalue_hermitian_integrated_density": float(
                np.linalg.eigvalsh(Xh).min()
            ),
            "MFPT": t,
        }

    prior_observations = json.loads(
        (HERE / "prior_observations.json").read_text(encoding="utf-8")
    )

    # Ten fixed-norm profile shapes; the primary classical formula is the
    # unbroadened bond-rate model from this experiment. The sink-broadened
    # variant is evaluated separately as a sensitivity control.
    classical_threshold_scan = run_classical_threshold_scan(
        quantum_solver=lambda dets, gamma, J, kappa: mfpt(dets, gamma, J, kappa)[0],
        bond_classical_solver=lambda dets, gamma, J, kappa: classical_mfpt(
            dets, gamma, J, kappa, mode="bond"
        ),
        sink_broadened_solver=lambda dets, gamma, J, kappa: (
            classical_mfpt_sink_broadened(dets, gamma, J, kappa)
        ),
        profile=profile,
    )

    assertions = {
        "two_root_values_reproduced": (
            abs(root1 / 3.022990498817267e-6 - 1) < 2e-8
            and abs(root2 / 0.25831117762725464 - 1) < 2e-9
        ),
        "two_sign_changes_in_deep_scan": len(sign_brackets) == 2,
        "root_residuals_small": (
            abs(ratio_log(math.log10(root1))) < 2e-10
            and abs(ratio_log(math.log10(root2))) < 2e-10
        ),
        "zero_dephasing_finite": (
            abs(t36_0 - 336688.0) < 1e-5
            and abs(t63_0 - 333232.0) < 1e-5
        ),
        "max_and_min_reproduced": bool(
            abs(ratio_max - 2.306158828799415) < 2e-7
            and abs(gamma_max - 0.00219133492027201) < 2e-7
            and abs(ratio_min - 0.7308229762588655) < 2e-7
            and abs(gamma_min - 1.6287986754021628) < 2e-6
        ),
        "reflection_with_source_sink_exchange": max(reflection_errors) < 2e-9,
        "exact_Sigma0_reproduces_MFPT": max(
            abs(v["relative_MFPT_difference"])
            for v in diagnostics.values()
        ) < 2e-9,
        "M0_column_sum_loss_is_sink_kappa": max(
            v["column_sum_residual"] for v in [
                population_coherence_reduction((3, 6), g)
                for g in [root1, root2, 1.0, 10.0]
            ]
        ) < 2e-9,
        "Feshbach_offdiagonal_is_reversal_invariant": bool(
            abs(jeff_36 - jeff_63) < 1e-12
        ),
        "Feshbach_diagonal_shifts_reverse": bool(
            abs(heff_36[0, 0].real - heff_63[1, 1].real) < 1e-12
            and abs(heff_36[1, 1].real - heff_63[0, 0].real) < 1e-12
        ),
        "strong_gamma_sink_broadening_removes_plus_12": (
            abs(
                mfpt((3, 6), 1e5)[0]
                - classical_mfpt_sink_broadened((3, 6), 1e5)
            ) < 2e-6
        ),
        "prior_observations_loaded_and_marked_unrerun": (
            prior_observations["verification_status"]
            == "USER_REPORTED_NOT_RERUN_IN_THIS_EXPERIMENT"
        ),
        "zero_frequency_static_Sigma0_preserves_MFPT_order_reversal": (
            static_ratio_error < 2e-9 and static_ratio_signs
        ),
        "memory_kernel_is_negligible_at_second_MFPT_root": (
            max(
                memory_root_diagnostics["gamma_2_profile_36"][
                    "kernel_norm_ratio_at_1_tau_full"
                ],
                memory_root_diagnostics["gamma_2_profile_63"][
                    "kernel_norm_ratio_at_1_tau_full"
                ],
            ) < 1e-100
            and min(
                memory_root_diagnostics["gamma_2_profile_36"][
                    "lambda_coherence_over_full"
                ],
                memory_root_diagnostics["gamma_2_profile_63"][
                    "lambda_coherence_over_full"
                ],
            ) > 100.0
            and max(
                memory_root_diagnostics["gamma_2_profile_36"][
                    "epsilon_sigma_at_full_gap"
                ],
                memory_root_diagnostics["gamma_2_profile_63"][
                    "epsilon_sigma_at_full_gap"
                ],
            ) < 1e-2
        ),
        "one_percent_memory_tail_bound_precedes_gamma_2_on_declared_scan": (
            memory_sustained_below
            and memory_first_after is not None
            and memory_first_after < root2 / 1000.0
        ),
        "generator_block_structure_lemmas_reproduced": max(
            structure_audit["max_residuals"].values()
        ) < 1e-12,
        "phase_independent_memory_envelope_root_reproduced": (
            abs(gamma_memory_envelope_1pct / 6.360534699e-6 - 1.0) < 2e-7
            and abs(envelope_at_root / 1e-2 - 1.0) < 2e-8
        ),
        "phase_independent_envelope_bounds_dense_tail": (
            envelope_scan["all_dense_grid_tails_below_phase_independent_envelope"]
        ),
        "dense_oscillatory_tail_scan_reproduced": (
            profile != "deep"
            or (
                envelope_scan["dense_grid_points"] == 4000
                and envelope_scan["strict_adjacent_sample_crossing_count"] > 500
                and envelope_scan["max_tail_after_gamma_6p30957e-6"] < 1e-2
            )
        ),
        "spectral_kernel_reconstruction_matches_expm": max_spectral_expm_error < 2e-8,
        "six_channel_spectral_sum_reproduces_Sigma0": (
            channel_sigma_sum_error < 1e-10 and channel_condition_max < 1.2
        ),
        "linear_channel_responsibility_identity_closes": channel_sum_error < 1e-10,
        "nonlinear_channel_ablation_sets_reproduced": ablation_flips_match,
        "gamma1_profile63_rho01_is_live_but_Sigma_dark": (
            rho01_live["dominant_coherence_weight"] > 0.99
            and abs(rho01_live["lambda_real"] + 8.9376006267e-6) < 1e-12
            and abs(rho01_live["lambda_imag_abs"] - 6.0208087345) < 1e-8
            and abs(rho01_live["single_mode_sigma_term_norm2"] - 0.0206658738) < 1e-8
            and rho01_live["pair_to_single_sigma_norm_ratio"] < 2e-5
            and memory_root_diagnostics["gamma_1_profile_63"][
                "kernel_norm_ratio_at_1_tau_full"
            ] > 0.02
        ),
        "memory_kernel_numeric_reference_values_reproduced": (
            abs(
                memory_root_diagnostics["gamma_1_profile_63"][
                    "kernel_norm_ratio_at_1_tau_full"
                ] - 0.02748
            ) < 1e-5
            and abs(
                memory_root_diagnostics["gamma_2_profile_36"][
                    "lambda_coherence_over_full"
                ] - 434.1749625802601
            ) < 1e-5
            and abs(
                memory_root_diagnostics["gamma_2_profile_63"][
                    "lambda_coherence_over_full"
                ] - 416.4762476512468
            ) < 1e-5
            and abs(
                memory_root_diagnostics["gamma_2_profile_36"][
                    "epsilon_sigma_at_full_gap"
                ] - 0.0021455946046004576
            ) < 1e-9
            and abs(
                memory_root_diagnostics["gamma_2_profile_63"][
                    "epsilon_sigma_at_full_gap"
                ] - 0.001075209219600966
            ) < 1e-9
            and abs(
                math.log10(
                    memory_root_diagnostics["gamma_2_profile_36"][
                        "kernel_norm_ratio_at_1_tau_full"
                    ]
                ) - math.log10(5.947127902124388e-190)
            ) < 1e-5
            and abs(
                math.log10(
                    memory_root_diagnostics["gamma_2_profile_63"][
                        "kernel_norm_ratio_at_1_tau_full"
                    ]
                ) - math.log10(7.283289816867362e-182)
            ) < 1e-5
            and abs(
                memory_last_exceedance / 5.83445104273746e-6 - 1.0
            ) < 1e-8
            and abs(
                memory_first_after / 6.309573444801943e-6 - 1.0
            ) < 1e-8
        ),
    }
    classical_threshold_scan["assertions"]["committed_reference_json_csv_match"] = (
        validate_reference_files(
            classical_threshold_scan,
            HERE / "CLASSICAL_THRESHOLD_SCAN.json",
            HERE / "CLASSICAL_THRESHOLD_SCAN.csv",
        )
    )
    assertions.update(classical_threshold_scan["assertions"])

    # Controlled profile and singular-limit audit: reuse the exact solvers above.
    classical_threshold_structure = run_classical_threshold_structure_audit(
        qsolve=lambda dets, gamma, J, kappa: mfpt(dets, gamma, J, kappa)[0],
        bare=lambda dets, gamma, J, kappa: classical_mfpt(
            dets, gamma, J, kappa, mode="bond"
        ),
        sink=lambda dets, gamma, J, kappa: classical_mfpt_sink_broadened(
            dets, gamma, J, kappa
        ),
    )
    classical_threshold_structure["assertions"]["committed_reference_json_csv_match"] = (
        validate_structure_reference_files(
            classical_threshold_structure,
            HERE / "CLASSICAL_THRESHOLD_STRUCTURE.json",
            HERE / "CLASSICAL_THRESHOLD_STRUCTURE.csv",
        )
    )
    assertions.update(classical_threshold_structure["assertions"])


    schur_series_audit = run_schur_series_audit()
    assertions.update({f"schur_series_{key}": value for key, value in schur_series_audit["assertions"].items()})

    laplace_memory_audit = public_laplace_memory_summary(laplace_memory_sweep_result)
    assertions.update({
        f"laplace_memory_{key}": value
        for key, value in laplace_memory_sweep_result["assertions"].items()
    })

    two_level_limit_scan_result = run_two_level_limit_scan(profile, include_raw=False)
    assertions.update({
        f"two_level_limit_{key}": value
        for key, value in two_level_limit_scan_result["assertions"].items()
    })

    two_level_threshold_audit = threshold_asymptotic_audit()
    threshold_no_go_rows = two_level_threshold_audit["high_dephasing_no_go_cases_Delta_over_J_6"]
    assertions.update({
        "two_level_threshold_exact_N2_limit": abs(
            threshold_no_go_rows[0]["high_dephasing_ratio"] - 1.0
        ) < 1e-14,
        "two_level_threshold_Delta6_N3_to_N8_asymptotic_no_go": all(
            not row["within_10pct_tail_band"] for row in threshold_no_go_rows[1:]
        ),
        "two_level_threshold_N2_to_N8_asymptotic_table_complete": [
            row["N"] for row in threshold_no_go_rows
        ] == list(range(2, 9)),
    })


    boundary_frequency_audit = run_boundary_frequency_audit(profile)
    assertions.update({
        f"rinf_boundary_frequency_{key}": value
        for key, value in boundary_frequency_audit["assertions"].items()
    })


    endpoint_pole_residue_audit = run_endpoint_pole_residue_audit(profile)
    assertions.update({
        f"endpoint_pole_residue_{key}": value
        for key, value in endpoint_pole_residue_audit["assertions"].items()
    })

    endpoint_generalized_laurent_audit = run_generalized_laurent_audit()
    assertions.update({
        f"endpoint_generalized_laurent_{key}": value
        for key, value in endpoint_generalized_laurent_audit["assertions"].items()
    })

    endpoint_approximation_audit = run_endpoint_approximation_audit()
    assertions.update({
        f"endpoint_approximation_{key}": value
        for key, value in endpoint_approximation_audit["assertions"].items()
    })

    review_contracts = run_projection_contracts(HERE)
    assertions.update(review_contracts['assertions'])

    return {
        "experiment": "EXP-mfpt-projection-closure",
        "profile": profile,
        "model": {
            "sites": 4,
            "Hamiltonian_diagonal": [0.0, "d1", "d2", 0.0],
            "nearest_neighbour_J": J0,
            "pure_dephasing_gamma": "local projector Lindblad; off-diagonal decay gamma",
            "absorbing_sink_site": 3,
            "sink_rate_kappa": KAPPA0,
            "initial_state": "|0><0|",
            "vectorization": "column-major / Fortran order",
            "time_units": "inverse energy units with hbar=1",
        },
        "dependencies": {
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "assertions": assertions,
        "projection_contracts": review_contracts,
        "classical_threshold_scan_audit": classical_threshold_scan,
        "classical_threshold_structure_audit": classical_threshold_structure,
        "schur_series_audit": schur_series_audit,
        "gamma_table": table,
        "prior_observations": prior_observations,
        "roots": {
            "gamma_1": root1,
            "gamma_2": root2,
            "residuals": [
                ratio_log(math.log10(root1)),
                ratio_log(math.log10(root2)),
            ],
            "sign_change_brackets_scan": sign_brackets,
        },
        "extrema": {
            "max_ratio": ratio_max,
            "gamma_at_max": gamma_max,
            "min_ratio": ratio_min,
            "gamma_at_min": gamma_min,
        },
        "zero_dephasing": {
            "T36": t36_0,
            "T63": t63_0,
            "ratio": t63_0 / t36_0,
        },
        "reflection_relative_errors": reflection_errors,
        "schur_diagnostics": diagnostics,
        "metzler_thresholds_for_M0": metzler_thresholds,
        "hilbert_feshbach": {
            "H_eff_36_real": heff_36.real.tolist(),
            "H_eff_63_real": heff_63.real.tolist(),
            "J_eff_36": jeff_36,
            "J_eff_63": jeff_63,
        },
        "spectral_controls": spectral,
        "numerical_controls": numerical,
        "generator_structure_audit": structure_audit,
        "memory_envelope_audit": {
            **envelope_scan,
            "phase_independent_1pct_crossing_gamma": gamma_memory_envelope_1pct,
            "phase_independent_envelope_at_crossing": envelope_at_root,
            "phase_independent_envelope_at_6p36e-6": envelope_at_6p36e6,
            "gamma_2_over_envelope_crossing": root2 / gamma_memory_envelope_1pct,
            "spectral_vs_expm_relative_errors": spectral_expm_errors,
            "max_spectral_vs_expm_relative_error": max_spectral_expm_error,
            "interpretation": (
                "The oscillatory 1% tail crossings are phase- and grid-dependent. "
                "The smooth phase-independent envelope supplies the operational "
                "1% bound; it is not a physical critical constant."
            ),
        },
        "channel_responsibility_audit": {
            "method": {
                "sigma_mode_residue": "R_k=L_PQ v_k (V^-1)_k L_QP",
                "channel_matrix": "A_c=R_k/(-lambda_k)+R_kbar/(-lambda_kbar)",
                "linear_identity": "d_c=1^T M_63^-1 (A_c^63-A_c^36) M_36^-1 p0",
                "delta_T": "T_63-T_36=sum_c d_c",
                "labels": "six Q mode pairs assigned to coherence labels by one-to-one maximum overlap",
                "ablation": "remove A_c from both Sigma(0) matrices and recompute inverses; nonlinear algebraic counterfactual only",
            },
            "snapshots": channel_snapshots,
            "rho01_live_sigma_dark_at_gamma1_profile63": rho01_live,
            "interpretation": (
                "The exact additive balance is collective and cancellation-dominated. "
                "The nonlinear ablation test is not the additive d_c decomposition; "
                "neither identifies one uniquely causal coherence."
            ),
        },
        "asymptotic_boundary_frequency_audit": boundary_frequency_audit,
        "endpoint_pole_residue_audit": endpoint_pole_residue_audit,
        "endpoint_generalized_laurent_audit": endpoint_generalized_laurent_audit,
        "endpoint_approximation_audit": endpoint_approximation_audit,
        "two_level_threshold_audit": two_level_threshold_audit,
        "two_level_limit_scan_audit": {
            "record": two_level_limit_scan_result["record"],
            "model": two_level_limit_scan_result["model"],
            "two_level_reference": two_level_limit_scan_result["two_level_reference"],
            "scan_grid": two_level_limit_scan_result["scan_grid"],
            "max_errors": two_level_limit_scan_result["max_errors"],
            "assertions": two_level_limit_scan_result["assertions"],
            "case_summaries": [
                {key: value for key, value in row.items()
                 if key not in ("frequency_anchors", "kernel_anchors")}
                for row in two_level_limit_scan_result["case_summaries"]
            ],
        },
        "laplace_memory_sweep_audit": laplace_memory_audit,
        "memory_kernel_audit": {
            "projection": "P = diagonal populations (4 components); Q = coherences (12 components)",
            "Sigma_definition": "Sigma(s) = L_PQ (s I - L_QQ)^(-1) L_QP",
            "effective_operator": "L_eff(s) = L_PP + Sigma(s)",
            "kernel_definition": "K(t) = L_PQ exp(t L_QQ) L_QP",
            "norm": "matrix spectral 2-norm; ratios are normalized to ||K(0)||_2",
            "time_scale": "tau_full = 1 / (-max Re eig(L))",
            "scan_points_per_profile": len(memory_gammas),
            "scan": memory_scan,
            "one_percent_tail_bound": memory_tail_cutoff,
            "at_mfpt_roots": memory_root_diagnostics,
            "static_Sigma0_ratio_controls": static_ratio_controls,
            "max_static_vs_full_ratio_error": static_ratio_error,
            "interpretation": (
                "The mean MFPT ordering and both sign changes are already "
                "reproduced by the exact frequency-independent zero-frequency "
                "Schur operator. Long-lived non-Markovian memory is not required "
                "to produce the MFPT sign reversal. The kernel tail is already "
                "negligible at gamma_2 under the declared operational norm/time test."
            ),
        },
        "scope": {
            "status": "bounded mathematical/open-system toy-model result",
            "non_conclusions": [
                "does not establish a physical mechanism common to MFPT, ADD/Connes and ToV clocks",
                "does not establish a phase transition at either MFPT crossing",
                "does not identify the toy chain with a biological, cosmological or vacuum system",
                "large-N scaling and mediator exponents from prior notes are user-reported, not rerun here",
                "the N=2..8 comparison uses a static E=0 Hilbert Feshbach surrogate; it is not exact elimination of dissipative mediators and does not prove an N-to-infinity limit",
                "the two-level persistent MFPT threshold is distinct from the existing four-site sequential-Pauli gamma_thr; it is N- and tolerance-indexed",
                "the sink-broadened classical model is an approximation, not exact Liouvillian elimination",
            ],
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    args = parser.parse_args()
    result = main(args.profile)
    print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
