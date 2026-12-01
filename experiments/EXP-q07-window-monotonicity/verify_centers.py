"""Check the low-level error allowance at every real disk center."""
import json
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.linalg import eigh
from measure import HERE, read_run
from model import Orbit


def verify():
    lock = json.loads((HERE / "prediction.json").read_text())
    geo = read_run(lock["source_geometry"])
    left, right = lock["start_interval"]
    width = lock["width"]
    results = {}
    for profile, cfg in lock["profiles"].items():
        worst = 0.
        intervals = [(left, right, cfg["cells"]), (left + width, right + width, cfg["cells"]),
                     (right, left + width, 600)]
        for tag in ("A", "B"):
            orbit = Orbit(tag, geo["numerics"][tag]["start_time"], cfg["nodes"][-1],
                          4e-13 if profile == "deep" else 2e-12)
            for lo, hi, count in intervals:
                for t in lo + (np.arange(count) + .5) * (hi-lo)/count:
                    state = orbit.geometry(orbit.origin + t)
                    a, c = np.exp(-2 * state[:2])
                    matrix = c * orbit.kinetic
                    matrix.flat[::orbit.n+1] += a * orbit.potential
                    lam, u = eigh(matrix)
                    orth = np.linalg.norm(u.T @ u - np.eye(orbit.n), ord=np.inf)
                    defect = np.linalg.norm(matrix - (u*lam) @ u.T, ord=np.inf)
                    # The polar factor of U gives an orthonormal comparison basis.
                    delta = orth / (1 + np.sqrt(1-orth))
                    backward = defect + max(abs(lam)) * delta * (2 + delta)
                    # Relative form perturbation for the admitted real background error.
                    error = backward + (lam[3] + backward)*np.expm1(2e-8)
                    worst = max(worst, float(error))
        results[profile] = {"centers": 2 * sum(n for _,_,n in intervals),
                            "max_low_level_error_at_admitted_background_accuracy": worst}
        if worst >= 1e-4:
            raise ArithmeticError("Real low-spectrum allowance exceeded")
    return results


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
