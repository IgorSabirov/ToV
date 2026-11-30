"""Replay the Hermite-basis forecast independently of the sine-grid records."""
import json
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "EXP-q07-expanding-phase"))
from probe import background, orbit_matrices


def predict(tag, start, size, windows, end):
    kinetic, potential, position = orbit_matrices(size)
    scales, _ = background(tag, start, np.array([0., end]))

    def modes(time):
        a, c = scales(time)
        values, vectors = eigh(kinetic / c**2 + potential / a**2)
        return np.sqrt(values), vectors

    _, basis = modes(0.)
    initial = basis[:, :2].copy()
    if initial[:, 0] @ position @ initial[:, 1] < 0:
        initial[:, 1] *= -1

    def derivative(time, y):
        energies, basis = modes(time)
        columns = y[:-1].reshape(size, 2)
        evolved = -1j * basis @ (energies[:, None] * (basis.T @ columns))
        return np.r_[evolved.ravel(), energies[1] - energies[0]]

    solution = solve_ivp(derivative, (0., end), np.r_[initial.ravel(), 0j],
                         method="DOP853", rtol=5e-13, atol=5e-15, dense_output=True)
    if not solution.success:
        raise RuntimeError(solution.message)

    def signal(time):
        y = solution.sol(time)
        states = y[:-1].reshape(size, 2)
        _, basis = modes(time)
        u, v = basis[:, 1], basis[:, 2]
        coupling = (u @ position @ v) * np.outer(u, v)
        operator = position - coupling - coupling.T
        return np.vdot(states[:, 1], operator @ states[:, 0]), y[-1].real

    rows = []
    for left, right in windows:
        first, gi = signal(left)
        last, gf = signal(right)
        rows.append(float((gf - gi) - np.angle(last / first)))
    return rows


if __name__ == "__main__":
    lock = json.loads((HERE / "prediction.json").read_text())
    geometry = json.loads((HERE.parents[1] / "results" / lock["geometry_run"] / "stdout.txt").read_text())
    unit, width = lock["clock_ticks_per_unit"], lock["width_ticks"]
    windows = [(w["start_tick"] / unit, (w["start_tick"] + width) / unit) for w in lock["windows"]]
    for size in (24, 36):
        a, b = (predict(tag, geometry["numerics"][tag]["start_time"], size, windows, lock["final_tick"] / unit)
                for tag in ("A", "B"))
        print(json.dumps({"hermite_modes": size, "residuals_rad": [x - y for x, y in zip(a, b, strict=True)]}))
