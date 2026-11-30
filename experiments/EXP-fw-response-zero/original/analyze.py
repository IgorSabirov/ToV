"""Compare an archived response branch with an independently measured FW position.

Input intervals must cover the entire scan simultaneously. See PROTOCOL.md.
The calculator has no force law and does not generate research observations.
"""
import argparse
import json
import math
from pathlib import Path


RATIOS = (0.8, 1.0, 1.25)
TOLERANCE = 0.045  # y = kappa Qp / J


def fw_prediction(r):
    if not math.isfinite(r) or r <= 0:
        raise ValueError("r must be finite and positive")
    return -(r - 1 / r) / 2


def interval(pair):
    lo, hi = pair
    if not (math.isfinite(lo) and math.isfinite(hi) and lo <= hi):
        raise ValueError("invalid closed interval")
    return lo, hi


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def sign(a):
    return 1 if a[0] > 0 else -1 if a[1] < 0 else 0


def derivative_band(contrasts, h, third_bound, stencil):
    """Intersect the error-enlarged contrast bands at three nested steps."""
    if stencil not in {"central", "forward"}:
        raise ValueError("unknown intervention stencil")
    if not (math.isfinite(h) and h > 0 and math.isfinite(third_bound) and third_bound >= 0):
        raise ValueError("invalid step or bound on third derivative")
    lower, upper = [], []
    for s, contrast in zip((h, h / 2, h / 4), contrasts, strict=True):
        a, b = interval(contrast)
        bias = third_bound * s**2 / (6 if stencil == "central" else 3)
        lower.append(a / (2 * s) - bias)
        upper.append(b / (2 * s) + bias)
    lo, hi = max(lower), min(upper)
    return (lo, hi) if lo <= hi else None


def root_band(grid, bands, orientation):
    """Bound a unique continuous, strictly monotone root in the frozen branch."""
    if orientation not in (-1, 1):
        raise ValueError("orientation must be +1 or -1")
    if len(bands) != len(grid):
        raise ValueError("missing responses on lab grid")
    if any(item is None for item in bands):
        return None
    oriented = [b if orientation == 1 else (-b[1], -b[0]) for b in bands]
    if oriented[0][1] >= 0 or oriented[-1][0] <= 0:
        return None
    # Test whether the bands admit a strictly increasing sequence on the grid.
    floor = -math.inf
    for a, b in oriented:
        if b <= floor:
            return None
        floor = max(floor, a)
    left = max(x for x, (_, hi) in zip(grid, oriented) if hi <= 0)
    right = min(x for x, (lo, _) in zip(grid, oriented) if lo >= 0)
    return (left, right) if left <= right else None


def analyze(table):
    grid = table["y"]
    if len(grid) < 3 or not all(map(math.isfinite, grid)) or any(
        b <= a for a, b in zip(grid, grid[1:])
    ):
        raise ValueError("y must be a strictly increasing common signed grid")
    levels = table["levels"]
    if tuple(v["r"] for v in levels) != RATIOS:
        raise ValueError("expected ordered reciprocal design 4/5, 1, 5/4")
    if table["orientation"] not in (-1, 1):
        raise ValueError("undefined branch orientation")
    results = []
    for level in levels:
        fw = interval(level["fw"])
        cells = level["contrasts"]
        if len(cells) != len(grid):
            raise ValueError("one row is required for every y")
        bands = [derivative_band(row, table["h"], table["third_bound"], table["stencil"])
                 for row in cells]
        root = root_band(grid, bands, table["orientation"])
        results.append(dict(r=level["r"], fw=fw, root=root,
                            root_minus_fw=difference(root, fw) if root is not None else None))
    status = "INCONCLUSIVE"
    baseline = results[1]
    for row in (results[0], results[2]):
        row["fw_shift"] = difference(row["fw"], baseline["fw"])
        if row["root"] is not None and baseline["root"] is not None:
            row["root_shift"] = difference(row["root"], baseline["root"])
            row["mismatch"] = difference(row["root_shift"], row["fw_shift"])
    aligned = all(row["fw"][0] <= fw_prediction(row["r"]) <= row["fw"][1]
                  for row in results)
    sides = (results[0], results[2])
    calibrated = aligned and all(sign(row["fw_shift"]) == direction
                                 for row, direction in zip(sides, (1, -1)))
    stationary = None
    if calibrated and all("mismatch" in row for row in sides):
        compatible = []
        incompatible = []
        for row in sides:
            low, high = row["mismatch"]
            compatible.append(low >= -TOLERANCE and high <= TOLERANCE
                              and sign(row["root_shift"]) == sign(row["fw_shift"]))
            incompatible.append(low > TOLERANCE or high < -TOLERANCE)
        if all(compatible):
            status = "TRACKING_WITHIN_TOLERANCE"
        elif any(incompatible):
            status = "INCOMPATIBLE_WITH_TRACKING"
        stationary = all(-TOLERANCE <= row["root_shift"][0]
                         and row["root_shift"][1] <= TOLERANCE for row in sides)
    marker = "INCONCLUSIVE"
    if calibrated and all(row["root_minus_fw"] is not None for row in results):
        offsets = [row["root_minus_fw"] for row in results]
        if all(-TOLERANCE <= lo and hi <= TOLERANCE for lo, hi in offsets):
            marker = "WITHIN_TOLERANCE"
        elif any(lo > TOLERANCE or hi < -TOLERANCE for lo, hi in offsets):
            marker = "OUTSIDE_TOLERANCE"
    return dict(interval_verdict=status, absolute_marker_verdict=marker, calibrated_spectrum=calibrated,
                stationary_within_tolerance=stationary, tolerance_y=TOLERANCE, levels=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path, nargs="?")
    args = parser.parse_args()
    if args.table:
        output = analyze(json.loads(args.table.read_text()))
    else:
        output = dict(kind="spectral_prediction_only", force_law_execution="NOT_RUN",
                      y_fw={str(r): fw_prediction(r) for r in RATIOS})
    print(json.dumps(output, ensure_ascii=False, indent=2, allow_nan=False))
