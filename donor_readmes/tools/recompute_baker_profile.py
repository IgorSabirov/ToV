#!/usr/bin/env python3
"""Compute profile moments from one explicitly selected transverse grid slice.

The input must be a numeric table (whitespace, comma or tab separated).
Column mapping, slice and centre are explicit: this program does not guess the
schema of an upstream ancillary file.

Example, headerless table x y z ExNP, after verifying the actual file schema:
  python recompute_baker_profile.py EX_FULL-3d.dat --no-header \
      --x-col 0 --y-col 1 --slice-col 2 --slice-value 0 --field-col 3 \
      --center-x 0 --center-y 0 --tail-radii 0.5,1.0,1.5
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np


def split_line(line: str, delimiter: str) -> list[str]:
    return line.split() if delimiter == "whitespace" else next(csv.reader([line], delimiter=delimiter))


def resolve_column(spec: str, header: list[str] | None) -> int:
    if header is not None:
        if spec not in header:
            raise ValueError(f"column {spec!r} not in header {header!r}")
        return header.index(spec)
    try:
        index = int(spec)
    except ValueError as exc:
        raise ValueError(f"without a header, column must be a zero-based integer: {spec!r}") from exc
    if index < 0:
        raise ValueError("column indices must be nonnegative")
    return index


def read_grid(args):
    path = Path(args.input)
    if not path.is_file():
        raise FileNotFoundError(path)
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    lines = raw.decode("utf-8-sig").splitlines()
    rows = []
    header = None
    x_idx = y_idx = e_idx = z_idx = None

    for line_no, original in enumerate(lines, 1):
        line = original.strip()
        if not line or line.startswith(("#", "%", "@", "&")):
            continue
        parts = split_line(line, args.delimiter)
        if header is None and args.header:
            header = [part.strip() for part in parts]
            x_idx = resolve_column(args.x_col, header)
            y_idx = resolve_column(args.y_col, header)
            e_idx = resolve_column(args.field_col, header)
            if args.slice_col is not None:
                z_idx = resolve_column(args.slice_col, header)
            continue
        if x_idx is None:
            x_idx = resolve_column(args.x_col, header)
            y_idx = resolve_column(args.y_col, header)
            e_idx = resolve_column(args.field_col, header)
            if args.slice_col is not None:
                z_idx = resolve_column(args.slice_col, header)
        needed = [x_idx, y_idx, e_idx] + ([z_idx] if z_idx is not None else [])
        if max(needed) >= len(parts):
            raise ValueError(f"line {line_no}: expected column {max(needed)}, got {len(parts)} fields")
        try:
            x, y, field = float(parts[x_idx]), float(parts[y_idx]), float(parts[e_idx])
            z = float(parts[z_idx]) if z_idx is not None else None
        except ValueError as exc:
            raise ValueError(f"line {line_no}: nonnumeric selected field: {line!r}") from exc
        vals = [x, y, field] + ([z] if z is not None else [])
        if not all(math.isfinite(v) for v in vals):
            raise ValueError(f"line {line_no}: non-finite coordinate or field")
        if z_idx is not None and args.slice_value is not None:
            if not math.isclose(z, args.slice_value, rel_tol=0.0, abs_tol=args.slice_atol):
                continue
        rows.append((x, y, field, z))

    if not rows:
        raise ValueError("no numeric rows matched the selected slice")
    if z_idx is not None and args.slice_value is None:
        z_values = sorted({row[3] for row in rows if row[3] is not None})
        if len(z_values) != 1:
            raise ValueError("multiple slices are present; set --slice-value explicitly")
        selected_slice = z_values[0]
        rows = [row for row in rows if math.isclose(row[3], selected_slice, rel_tol=0.0, abs_tol=args.slice_atol)]
    else:
        selected_slice = args.slice_value

    xs = np.array(sorted({row[0] for row in rows}), dtype=float)
    ys = np.array(sorted({row[1] for row in rows}), dtype=float)
    if len(xs) < 2 or len(ys) < 2:
        raise ValueError("need at least two distinct x and y coordinates")
    grid = np.full((len(ys), len(xs)), np.nan, dtype=float)
    xi, yi = {v: i for i, v in enumerate(xs)}, {v: i for i, v in enumerate(ys)}
    for x, y, field, _ in rows:
        j, i = yi[y], xi[x]
        if math.isfinite(grid[j, i]):
            raise ValueError(f"duplicate point ({x}, {y}) in selected slice")
        grid[j, i] = field
    if not np.isfinite(grid).all():
        missing = int((~np.isfinite(grid)).sum())
        raise ValueError(f"selected coordinates are not a complete rectangular grid ({missing} missing cells)")
    metadata = {
        "path": str(path), "sha256": digest, "numeric_rows_selected": len(rows),
        "nx": int(len(xs)), "ny": int(len(ys)), "x_min": float(xs[0]),
        "x_max": float(xs[-1]), "y_min": float(ys[0]), "y_max": float(ys[-1]),
        "selected_slice_value": selected_slice,
        "source_column_mapping": {"x": args.x_col, "y": args.y_col,
                                  "field": args.field_col, "slice": args.slice_col},
    }
    return xs, ys, grid, metadata


def trapezoid_weights(coords: np.ndarray) -> np.ndarray:
    delta = np.diff(coords)
    if np.any(delta <= 0):
        raise ValueError("coordinates must be strictly increasing")
    weights = np.empty_like(coords)
    weights[0], weights[-1] = delta[0] / 2, delta[-1] / 2
    if len(coords) > 2:
        weights[1:-1] = (delta[:-1] + delta[1:]) / 2
    return weights


def integrate_profile(xs, ys, field, center_x, center_y, tail_radii):
    weights = np.outer(trapezoid_weights(ys), trapezoid_weights(xs))
    radius2 = (xs[None, :] - center_x) ** 2 + (ys[:, None] - center_y) ** 2
    i1 = float(np.sum(weights * field))
    i2 = float(np.sum(weights * field ** 2))
    ir2 = float(np.sum(weights * radius2 * field))
    scale = max(1.0, float(np.sum(weights * np.abs(field))))
    if abs(i1) <= 1e-14 * scale:
        raise ValueError("integrated signed profile is zero within numerical tolerance")
    if i2 <= 0 or not math.isfinite(i2):
        raise ValueError("integral of squared field must be strictly positive")
    w2 = ir2 / i1
    if w2 < -1e-12:
        raise ValueError("second moment is negative; check field sign, centre and slice")
    result = {
        "integral_E_d2x": i1,
        "integral_E2_d2x": i2,
        "integral_r2E_d2x": ir2,
        "w2_second_moment": w2,
        "w_second_moment_sqrt": math.sqrt(max(0.0, w2)),
        "A_IPR": i1 * i1 / i2,
        "sigma_eff_component": 0.5 * i2,
        "field_min": float(np.min(field)),
        "field_max": float(np.max(field)),
        "negative_grid_points": int(np.count_nonzero(field < 0)),
        "center": {"x": center_x, "y": center_y},
        "tail_grid_node_fractions": {},
        "interpretation": {
            "A_IPR": "effective profile area for this signed-field convention and integration window; not geometric area",
            "w2_second_moment": "second transverse moment; not IPR or geometric area",
            "sigma_eff_component": "one measured profile-component integral; not full color-summed string tension and not area",
        },
    }
    for radius in tail_radii:
        if radius < 0:
            raise ValueError("tail radii must be nonnegative")
        mask = radius2 >= radius * radius
        tail_flux = float(np.sum(weights * np.where(mask, field, 0.0)))
        tail_e2 = float(np.sum(weights * np.where(mask, field ** 2, 0.0)))
        result["tail_grid_node_fractions"][format(radius, ".12g")] = {
            "outside_radius_signed_E_over_total": tail_flux / i1,
            "outside_radius_E2_over_total": tail_e2 / i2,
            "definition": "trapezoidal-node mask r >= radius; grid-resolution dependent, no analytic tail extrapolation",
        }
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("--delimiter", choices=("whitespace", "comma", "tab"), default="whitespace")
    parser.add_argument("--header", action="store_true")
    parser.add_argument("--no-header", dest="header", action="store_false")
    parser.set_defaults(header=False)
    parser.add_argument("--x-col", required=True, help="column name with --header, else zero-based index")
    parser.add_argument("--y-col", required=True)
    parser.add_argument("--field-col", required=True)
    parser.add_argument("--slice-col", default=None)
    parser.add_argument("--slice-value", type=float, default=None)
    parser.add_argument("--slice-atol", type=float, default=1e-10)
    parser.add_argument("--center-x", type=float, required=True)
    parser.add_argument("--center-y", type=float, required=True)
    parser.add_argument("--tail-radii", default="", help="comma-separated radii in coordinate units")
    parser.add_argument("--output", default="-")
    args = parser.parse_args()
    args.delimiter = {"comma": ",", "tab": "\t"}.get(args.delimiter, args.delimiter)
    radii = [float(v) for v in args.tail_radii.split(",") if v.strip()]
    xs, ys, field, metadata = read_grid(args)
    result = {
        "schema": "baker-profile-moments-v1",
        "source_file": metadata,
        "coordinate_units": "NOT_INFERRED_FROM_DATA; record from source metadata",
        "field_units": "NOT_INFERRED_FROM_DATA; record from source metadata",
        "integration": "tensor-product composite trapezoidal rule on a complete rectangular x-y grid",
        "profile_observables": integrate_profile(xs, ys, field, args.center_x, args.center_y, radii),
        "caution": "Use only after verifying source column order, component, midplane/slice, units, field definition and subtraction convention.",
    }
    rendered = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.output == "-":
        print(rendered, end="")
    else:
        Path(args.output).write_text(rendered, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
