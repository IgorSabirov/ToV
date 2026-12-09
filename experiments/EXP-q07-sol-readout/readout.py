"""Read one series of clock stamps and probe values from stdin."""
import json
import sys

import numpy as np
from scipy.interpolate import CubicSpline


def read_line(clock, signal):
    t = np.asarray(clock, dtype=float)
    y = np.asarray(signal, dtype=float)
    if t.ndim != 1 or y.shape != t.shape or len(t) < 4:
        raise ValueError("Expected two one-dimensional arrays of equal length")
    if not (np.isfinite(t).all() and np.isfinite(y).all() and (np.diff(t) > 0).all()):
        raise ValueError("Invalid clock or probe record")
    empty = {"frequency": None, "rising_crossings": []}
    if np.ptp(y) < 1e-7:
        return empty
    curve = CubicSpline(t, y, extrapolate=False)
    roots = curve.roots(extrapolate=False)
    rising = roots[curve(roots, 1) > 0]
    if len(rising) < 5:
        return {"frequency": None, "rising_crossings": rising.tolist()}
    cycle = np.arange(len(rising))
    slope, offset = np.polyfit(cycle, rising, 1)
    return {
        "frequency": float(1 / slope),
        "rising_crossings": rising.tolist(),
        "max_time_residual": float(np.max(abs(rising - offset - slope * cycle))),
    }


if __name__ == "__main__":
    record = json.load(sys.stdin)
    if set(record) != {"clock", "signal"}:
        raise ValueError("Reader accepts only clock and signal")
    print(json.dumps(read_line(**record), allow_nan=False))
