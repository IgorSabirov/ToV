"""Passive spectral-pair readouts of the same two evolving wavefunctions."""
from pathlib import Path
import sys

import numpy as np
from scipy.fft import dst
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-q07-expanding-phase"))
from probe import background


PROBES = {"full": None, "omit_12": (1, 2), "omit_03": (0, 3)}


def observable(w, basis, pair):
    if pair is None:
        return w
    i, j = pair
    u, v = basis[:, i], basis[:, j]
    term = (u @ w @ v) * np.outer(u, v)
    return w - term - term.T


def records(tag, start, duration, grid_size, steps, samples):
    clock = np.linspace(0., duration, samples)
    scales, constraint = background(tag, start["start_time"], clock)
    j = np.arange(1, grid_size + 1)
    radius = 3.5
    w = np.diag(-radius + 2 * radius * j / (grid_size + 1))
    sine = dst(np.eye(grid_size), type=1, axis=0, norm="ortho")
    kinetic = (sine * (np.pi * j / (2 * radius))**2) @ sine.T
    potential = np.diag(8 * np.pi**2 / np.sqrt(5) * np.cosh(2 * np.diag(w)))

    def modes(time):
        a, c = scales(time)
        lam, basis = eigh(kinetic / c**2 + potential / a**2)
        return np.sqrt(lam), basis

    _, initial = modes(0.)
    even, odd = initial[:, 0], initial[:, 1]
    if even @ w @ odd < 0:
        odd = -odd
    states = np.column_stack((even + odd, even + 1j * odd)) / np.sqrt(2)
    readings = {name: [] for name in PROBES}
    norm_error = operator_error = symmetry_error = 0.
    step = duration / steps
    stride, rem = divmod(steps, samples - 1)
    if rem or stride == 0:
        raise ValueError("Clock samples must be on the propagation grid")
    for k in range(steps + 1):
        if k % stride == 0:
            _, basis = modes(k * step)
            unfiltered = basis.T @ w @ basis
            norm_error = max(norm_error, float(np.max(abs(np.sum(abs(states)**2, axis=0) - 1))))
            for name, pair in PROBES.items():
                operator = observable(w, basis, pair)
                if pair is not None:
                    i, j = pair
                    expected = unfiltered.copy()
                    expected[i, j] = expected[j, i] = 0.
                    operator_error = max(operator_error, float(np.max(abs(basis.T @ operator @ basis - expected))))
                    symmetry_error = max(symmetry_error, float(np.max(abs(operator - operator.T))))
                averages = np.sum(states.conj() * (operator @ states), axis=0)
                readings[name].append(averages.real)
        if k < steps:
            energies, basis = modes((k + 0.5) * step)
            states = basis @ (np.exp(-1j * step * energies)[:, None] * (basis.T @ states))

    raw = {}
    for name, rows in readings.items():
        q0, q90 = np.round(rows, 9).T
        raw[name] = {"clock": clock.tolist(), "q0": q0.tolist(), "q90": q90.tolist()}
    a, c = scales(0.)
    diagnostics = {"sampled_norm_error": norm_error, "sampled_constraint_error": constraint,
                   "max_instantaneous_matrix_error": operator_error, "max_asymmetry": symmetry_error,
                   "start_scale_error": float(max(abs(a - start["a_start"]), abs(c - start["c_start"])))}
    return raw, diagnostics
