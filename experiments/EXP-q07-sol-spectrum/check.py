"""Q07. Low orbit spectrum and probe selection at prescribed Sol metrics."""
import argparse
import json
import math

import numpy as np
import scipy
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.special import roots_hermite


NU = 8 * math.pi**2 / math.sqrt(5)
BACKGROUNDS = (1.0, 2.25, 4.0)


def grid(b, radius, intervals):
    w = np.linspace(-radius, radius, intervals + 1)[1:-1]
    hopping = 1 / (b * (2 * radius / intervals)**2)
    return w, 2 * hopping + NU * np.cosh(2 * w), -hopping * np.ones(len(w) - 1)


def grid_levels(b, radius, intervals):
    w, diagonal, off = grid(b, radius, intervals)
    levels, modes = eigh_tridiagonal(diagonal, off, select="i", select_range=(0, 2))
    element = modes[:, 0] * modes[:, 1]
    return levels, float((element @ w)**2), float(abs(element @ (w**2)))


def hermite_levels(b, size):
    # x=sqrt(alpha)*w; alpha matches the quadratic well at its minimum.
    alpha = math.sqrt(2 * NU * b)
    x, weights = roots_hermite(2 * size + 16)
    basis = np.empty((size, len(x)))
    basis[0] = np.sqrt(weights / math.sqrt(math.pi))
    basis[1] = math.sqrt(2) * x * basis[0]
    for n in range(1, size - 1):
        basis[n + 1] = (math.sqrt(2) * x * basis[n] - math.sqrt(n) * basis[n - 1]) / math.sqrt(n + 1)
    w = x / math.sqrt(alpha)
    n = np.arange(size)
    kinetic = np.diag(alpha / b * (n + 0.5))
    off = -alpha / (2 * b) * np.sqrt((n[:-2] + 1) * (n[:-2] + 2))
    kinetic += np.diag(off, 2) + np.diag(off, -2)
    potential = (basis * (NU * np.cosh(2 * w))) @ basis.T
    levels, vectors = eigh(kinetic + potential, subset_by_index=(0, 2))
    wave = vectors.T @ basis
    weight = float((wave[0] @ (w * wave[1]))**2)
    return levels, weight


def continuant(diagonal):
    # det of a tridiagonal matrix normalized to off-diagonals -1.
    previous, current = 0.0, 1.0
    for a in diagonal:
        previous, current = current, a * current - previous
    return current


def determinant_check(b):
    _, diagonal, off = grid(b, 2.0, 48)
    matrix = np.diag(diagonal) + np.diag(off, 1) + np.diag(off, -1)
    levels, vectors = np.linalg.eigh(matrix)
    middle = len(diagonal) // 2
    pole = eigh_tridiagonal(diagonal[:middle], off[:middle - 1],
                            eigvals_only=True, select="i", select_range=(0, 0))[0]
    errors = []
    # Below the spectrum and in both of the first two spectral gaps.
    for z in (0.0, (levels[0] + levels[1]) / 2, (levels[1] + levels[2]) / 2):
        scaled = (diagonal - z) / abs(off[0])
        half = continuant(scaled[:middle])
        minor = continuant(scaled[:middle - 1])
        schur = half * (scaled[middle] * half - 2 * minor)
        product = np.prod((levels - z) / abs(off[0]))
        direct = np.linalg.det((matrix - z * np.eye(len(levels))) / abs(off[0]))
        errors.extend([abs(schur / direct - 1), abs(product / direct - 1)])
    return {
        "max_relative_determinant_error": float(max(errors)),
        "half_chain_pole_minus_full_odd_level": float(pole - levels[1]),
        "central_site_weight_at_odd_level": float(vectors[middle, 1]**2),
        "central_site_weight_at_ground_level": float(vectors[middle, 0]**2),
    }


def compare(b, intervals, size):
    radius = 3.5
    coarse, _, _ = grid_levels(b, radius, intervals // 2)
    fine, grid_weight, even_element = grid_levels(b, radius, intervals)
    extended, _, _ = grid_levels(b, 4.375, 5 * intervals // 4)
    extrapolated = (4 * fine - coarse) / 3
    levels, weight = hermite_levels(b, size)
    smaller, _ = hermite_levels(b, size - 8)
    omega = np.sqrt(levels)
    row = {
        "b": b, "lambda": levels.tolist(), "omega": omega.tolist(),
        "delta_omega_01": float(omega[1] - omega[0]), "w_01_squared": weight,
    }
    diagnostics = {
        "fd_coarse": coarse.tolist(), "fd_fine": fine.tolist(), "fd_richardson": extrapolated.tolist(),
        "fd_vs_hermite": float(max(abs(extrapolated - levels))),
        "hermite_basis_change": float(max(abs(smaller - levels))),
        "box_change_fixed_spacing": float(max(abs(extended - fine))),
        "odd_probe_weight_difference": float(abs(grid_weight - weight)),
        "even_probe_01_abs": even_element,
        **determinant_check(b),
    }
    return row, diagnostics


def run(profile):
    intervals, size = (1024, 24) if profile == "fast" else (2048, 36)
    rows, diagnostics = zip(*(compare(b, intervals, size) for b in BACKGROUNDS))
    ratios = [row["delta_omega_01"] / rows[0]["delta_omega_01"] for row in rows]
    fd_gaps = [np.diff(np.sqrt(d["fd_richardson"]))[0] for d in diagnostics]
    fd_ratios = np.array(fd_gaps) / fd_gaps[0]
    wrong_gaps = [r["lambda"][1] - r["lambda"][0] for r in rows]
    wrong_ratios = np.array(wrong_gaps) / wrong_gaps[0]
    assertions = {
        "independent_three_levels": all(d["fd_vs_hermite"] < 4e-6 for d in diagnostics),
        "box_and_basis_refinement": all(max(d["box_change_fixed_spacing"], d["hermite_basis_change"]) < 2e-7 for d in diagnostics),
        "positive_simple_order": all(NU < r["lambda"][0] < r["lambda"][1] < r["lambda"][2] for r in rows),
        "probe_selection": all(r["w_01_squared"] > 0.01 and d["even_probe_01_abs"] < 1e-8 and d["odd_probe_weight_difference"] < 1e-5 for r, d in zip(rows, diagnostics)),
        "signed_determinants": all(d["max_relative_determinant_error"] < 1e-9 for d in diagnostics),
        "odd_level_at_schur_pole": all(abs(d["half_chain_pole_minus_full_odd_level"]) < 1e-9 and d["central_site_weight_at_odd_level"] < 1e-20 and d["central_site_weight_at_ground_level"] > 0.01 for d in diagnostics),
        "frequency_transfer": bool(np.max(np.abs(fd_ratios - ratios)) < 2e-7),
        "wrong_generator_rejected_after_calibration": bool(np.min(np.abs(wrong_ratios[1:] - ratios[1:])) > 1e-3),
    }
    print(json.dumps({
        "assertions": assertions, "dependencies": {"numpy": np.__version__, "scipy": scipy.__version__},
        "intervals": intervals, "hermite_basis_size": size, "diagnostics_in_b_order": diagnostics,
        "fd_frequency_ratios": fd_ratios.tolist(), "wrong_L_frequency_ratios": wrong_ratios.tolist(),
        "q10_input": {
            "orbit_spectrum": {"k0": [1, 0], "A": [[2, 1], [1, 1]], "nu": NU,
                               "generator": "sqrt(L_b)", "parities": ["even", "odd", "even"],
                               "units": "model angular frequencies", "rows": rows},
            "sol_transition_transfer": {"reference_b": 1, "transition": [0, 1], "probe": "w",
                                        "b": BACKGROUNDS, "frequency_over_reference": ratios,
                                        "frequency_standard_hz": None, "physical_readings_hz": None},
        },
    }, indent=2, allow_nan=False))
    return all(assertions.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), default="fast")
    raise SystemExit(0 if run(parser.parse_args().profile) else 1)
