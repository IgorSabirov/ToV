"""Two coherent probe preparations in a fixed Hermite basis on a Sol orbit."""
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, gammaln, roots_legendre

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-q10-sol-axial"))
import photometer


def orbit_matrices(size):
    alpha = 8.0
    n = np.arange(size)
    kinetic = np.diag(alpha * (n + 0.5))
    off = -alpha / 2 * np.sqrt((n[:-2] + 1) * (n[:-2] + 2))
    kinetic += np.diag(off, 2) + np.diag(off, -2)
    w = np.diag(np.sqrt((n[:-1] + 1) / (2 * alpha)), 1)
    w = w + w.T
    # <m|cosh(2w)|n> follows by normal ordering exp(2w). Odd differences vanish.
    potential = np.zeros((size, size))
    strength = 8 * np.pi**2 / math.sqrt(5)
    x = math.sqrt(2 / alpha)
    for m in range(size):
        for k in range(m, size, 2):
            norm = math.exp((gammaln(m + 1) - gammaln(k + 1)) / 2 + 1 / alpha)
            element = strength * norm * x**(k - m) * eval_genlaguerre(m, k - m, -x*x)
            potential[m, k] = potential[k, m] = element
    return kinetic, potential, w


def background(tag, start, clock):
    end = start + clock[-1]
    solution = solve_ivp(lambda t, y: photometer.canonical(y)[0], (0., end),
                         photometer.initial(tag), dense_output=True, method="DOP853",
                         rtol=2e-12, atol=2e-14)
    if not solution.success:
        raise RuntimeError(solution.message)
    sampled = solution.sol(start + clock)
    constraint = max(abs(photometer.canonical(state)[1]) for state in sampled.T)

    def scales(s):
        return np.exp(solution.sol(start + s)[:2])

    return scales, float(constraint)


def record(tag, selected, clock, matrices, rtol):
    kinetic, potential, w = matrices
    size = len(w)
    scales, constraint = background(tag, selected["time"], clock)
    a0, c0 = scales(0.)

    def modes(s):
        a, c = scales(s)
        levels, basis = eigh(kinetic / c**2 + potential / a**2)
        return np.sqrt(levels), basis

    omega0, basis0 = modes(0.)
    even, odd = basis0[:, 0], basis0[:, 1]
    if even @ w @ odd < 0:
        odd = -odd
    initial = np.column_stack((even + odd, even + 1j * odd)) / math.sqrt(2)

    def propagate(frozen):
        def derivative(s, state):
            omega, basis = (omega0, basis0) if frozen else modes(s)
            columns = state.reshape(size, 2)
            return (-1j * (basis @ (omega[:, None] * (basis.T @ columns)))).ravel()

        sol = solve_ivp(derivative, (0., clock[-1]), initial.ravel(), t_eval=clock,
                        method="DOP853", rtol=rtol, atol=rtol * 0.01)
        if not sol.success:
            raise RuntimeError(sol.message)
        readings = []
        norm_error = 0.
        for state in sol.y.T:
            psi = state.reshape(size, 2)
            norm_error = max(norm_error, np.max(abs(np.sum(abs(psi)**2, axis=0) - 1)))
            readings.append(np.sum(psi.conjugate() * (w @ psi), axis=0).real)
        q0, q90 = np.round(readings, 9).T
        return {"clock": clock.tolist(), "q0": q0.tolist(), "q90": q90.tolist()}, float(norm_error)

    # This scalar quadrature is used only as a reference for the instantaneous model.
    nodes, weights = roots_legendre(12)
    h = clock[-1] / 2
    gaps = [np.diff(modes(h * (x + 1))[0][:2])[0] for x in nodes]
    moving, moving_norm = propagate(False)
    fixed, fixed_norm = propagate(True)
    return {
        "moving": moving, "fixed": fixed,
        "instantaneous_gap_integral": float(h * (weights @ gaps)),
        "norm_error": max(moving_norm, fixed_norm),
        "constraint_error": constraint,
        "start_time": selected["time"], "a_start": float(a0), "c_start": float(c0),
        "a_end": float(scales(clock[-1])[0]), "c_end": float(scales(clock[-1])[1]),
        "start_scale_error": float(max(abs(a0 - selected["a"]), abs(c0 - selected["c"]))),
    }
