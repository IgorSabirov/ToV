"""Select slices by optical records and evolve a coherent probe on each static copy."""
from pathlib import Path
import sys

import numpy as np
from scipy.fft import dst
from scipy.linalg import eigh, expm, sqrtm
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-q10-sol-axial"))
import photometer


def optical_length(tag, time, stations, steps):
    series, constraint = photometer.records(tag, time, stations, steps)
    estimates = {}
    for row in series:
        t0, t1, t2 = row["proper_times"]
        estimates[row["N"]] = row["N"] * (4 * (t1 - t0) - (t2 - t0)) / 2
    n = max(stations)
    length = (4 * estimates[n] - estimates[n // 2]) / 3
    return {"length": length, "station_records": series, "max_constraint": constraint}


def copies(lock, steps):
    def observed(tag, time):
        return optical_length(tag, time, lock["optical_stations"], steps)

    time_a = lock["time_A"]
    target = observed("A", time_a)["length"]
    time_b = brentq(lambda t: observed("B", t)["length"] - target,
                    *lock["time_bracket_B"], xtol=1e-13)
    records = {}
    for tag, time in (("A", time_a), ("B", time_b)):
        state = photometer.advance(lambda x: photometer.canonical(x)[0],
                                   photometer.initial(tag), time, steps)
        records[tag] = dict(time=time, a=float(np.exp(state[0])), c=float(np.exp(state[1])),
                            **observed(tag, time))
    return records


def trace(a, c, phase, model_time, size, places):
    radius = 3.5
    j = np.arange(1, size + 1)
    w = -radius + j * 2 * radius / (size + 1)
    sine = dst(np.eye(size), type=1, axis=0, norm="ortho")
    kinetic = (sine * (j * np.pi / (2 * radius * c))**2) @ sine.T
    operator = kinetic + np.diag(8 * np.pi**2 / np.sqrt(5) * np.cosh(2 * w) / a**2)
    _, modes = eigh(operator, subset_by_index=(0, 1))
    # Orient the ground state at the center and the odd mode in the right lobe.
    modes[:, 0] *= np.sign(modes[size // 2, 0])
    modes[:, 1] *= np.sign(np.sum(modes[w > 0, 1]))
    wave = (modes[:, 0] + np.exp(1j * phase) * modes[:, 1]) / np.sqrt(2)
    omega = sqrtm(operator)
    dt = model_time[1] - model_time[0]
    step = expm(-1j * dt * omega)
    odd, even = [], []
    max_norm_error = 0.
    for i in range(len(model_time)):
        density = abs(wave)**2
        odd.append(float(density @ w))
        even.append(float(density @ (w**2)))
        max_norm_error = max(max_norm_error, abs(density.sum() - 1))
        if i + 1 < len(model_time):
            wave = step @ wave
    checks = {
        "max_norm_error": float(max_norm_error),
        "sqrt_relative_residual": float(np.linalg.norm(omega @ omega - operator) / np.linalg.norm(operator)),
        "even_peak_to_peak_before_rounding": float(np.ptp(even)),
    }
    return np.round(odd, places).tolist(), np.round(even, places).tolist(), checks
