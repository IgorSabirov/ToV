#!/usr/bin/env python3
"""Recompute cylindrical profile moments from Baker EX_FULL-3d.dat.

Native columns: x_l [fm], x_t [fm], E_x [GeV^2], ERR E_x [GeV^2].
x_l is longitudinal; x_t is one signed transverse coordinate. This is not a
Cartesian transverse x-y grid. The code interpolates to the requested
longitudinal midplane, reports the odd +/- x_t component, and conditionally
integrates 2*pi*r dr under a transverse-axisymmetry assumption.

The output is for the full E_x component, not E_x^NP. Signed E_x is retained
in I1 and Ir2. Marginal errors use a diagonal/uncorrelated approximation
because the source does not provide cross-coordinate covariance.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np

HBARC_GEV_FM = 0.1973269804
EXPECTED_SOURCE_SHA256 = "9a9951ddfee7cfd921f8b51a628698d0fa63163377cd8587b031aae2ab0ed87f"
EXPECTED_NUMERIC_ROWS = 203


def read_baker_table(path, expected_sha256=None):
    """Read the fixed four-column EX_FULL-3d.dat format and validate its grid."""
    path = Path(path)
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if expected_sha256 and digest.lower() != expected_sha256.lower():
        raise ValueError(f"SHA-256 mismatch: got {digest}, expected {expected_sha256}")

    header_seen = False
    rows = []
    for line_no, original in enumerate(raw.decode("utf-8-sig").splitlines(), 1):
        line = original.strip()
        if not line:
            continue
        if line.startswith(("#", "%", "@", "&")):
            head = re.sub(r"\s+", " ", line.lstrip("# ").strip()).lower()
            if head.startswith("x_l [fm] x_t [fm] e_x [gev^2]") and "err e_x [gev^2]" in head:
                if header_seen:
                    raise ValueError(f"line {line_no}: duplicate Baker header")
                header_seen = True
            continue
        parts = line.split()
        if len(parts) != 4:
            raise ValueError(f"line {line_no}: expected 4 numeric columns, found {len(parts)}")
        try:
            xl, xt, ex, err = map(float, parts)
        except ValueError as exc:
            raise ValueError(f"line {line_no}: nonnumeric data row") from exc
        if not all(math.isfinite(v) for v in (xl, xt, ex, err)):
            raise ValueError(f"line {line_no}: non-finite value")
        if err < 0:
            raise ValueError(f"line {line_no}: ERR E_x must be nonnegative")
        rows.append((xl, xt, ex, err))

    if not header_seen:
        raise ValueError("native Baker column header was not found")
    if not rows:
        raise ValueError("no numeric rows found")

    xl_values = np.array(sorted({row[0] for row in rows}), dtype=float)
    xt_values = np.array(sorted({row[1] for row in rows}), dtype=float)
    field = np.full((len(xl_values), len(xt_values)), np.nan)
    error = np.full_like(field, np.nan)
    xl_index = {value: i for i, value in enumerate(xl_values)}
    xt_index = {value: i for i, value in enumerate(xt_values)}
    for xl, xt, ex, err in rows:
        i, j = xl_index[xl], xt_index[xt]
        if math.isfinite(field[i, j]):
            raise ValueError(f"duplicate coordinate pair x_l={xl}, x_t={xt}")
        field[i, j], error[i, j] = ex, err

    if not np.isfinite(field).all() or not np.isfinite(error).all():
        missing = int(np.count_nonzero(~np.isfinite(field)))
        raise ValueError(f"incomplete x_l/x_t product grid: {missing} missing cells")
    if len(rows) != len(xl_values) * len(xt_values):
        raise ValueError("row count does not equal the complete coordinate product")
    if digest == EXPECTED_SOURCE_SHA256:
        if len(raw) != 20504 or len(rows) != EXPECTED_NUMERIC_ROWS:
            raise ValueError("file matches reported SHA but not reported size/row count")
        if len(xl_values) != 7 or len(xt_values) != 29:
            raise ValueError("reported EX_FULL-3d.dat grid must be 7 x 29")

    if len(xt_values) < 3 or not np.any(np.isclose(xt_values, 0.0, atol=1e-8)):
        raise ValueError("x_t grid must contain zero and at least one +/- pair")
    if not np.allclose(xt_values, -xt_values[::-1], rtol=0.0, atol=2e-6):
        raise ValueError("x_t grid is not symmetric about zero")
    dxt = np.diff(xt_values)
    if np.any(dxt <= 0) or not np.allclose(dxt, np.median(dxt), rtol=2e-4, atol=2e-6):
        raise ValueError("x_t grid is not strictly increasing and approximately uniform")
    if np.any(np.diff(xl_values) <= 0):
        raise ValueError("x_l coordinates are not strictly increasing")

    meta = {
        "source_file": path.name,
        "source_bytes": len(raw),
        "sha256": digest,
        "numeric_rows": len(rows),
        "grid_shape_longitudinal_by_transverse": [int(len(xl_values)), int(len(xt_values))],
        "x_l_values_fm": [float(v) for v in xl_values],
        "x_t_min_fm": float(xt_values[0]),
        "x_t_max_fm": float(xt_values[-1]),
        "x_t_spacing_median_fm": float(np.median(dxt)),
        "field_component": "full E_x; not E_x^NP",
        "units": {"x_l": "fm", "x_t": "fm", "E_x": "GeV^2", "ERR E_x": "GeV^2"},
    }
    return xl_values, xt_values, field, error, meta


def interpolate_longitudinal_midplane(xl, field, error, target_fm, atol_fm=1e-8):
    """Linear interpolation to target x_l; retain the bracketing half-difference."""
    exact = np.flatnonzero(np.isclose(xl, target_fm, rtol=0.0, atol=atol_fm))
    if len(exact) == 1:
        idx = int(exact[0])
        return field[idx].copy(), error[idx].copy(), {
            "method": "exact_longitudinal_slice",
            "target_x_l_fm": float(target_fm),
            "bracketing_x_l_fm": [float(xl[idx])],
            "linear_weights": [1.0],
            "bracketing_half_difference_field": None,
        }
    if len(exact) > 1:
        raise ValueError("multiple x_l slices match the requested midplane")
    below, above = np.flatnonzero(xl < target_fm), np.flatnonzero(xl > target_fm)
    if not len(below) or not len(above):
        raise ValueError("requested midplane is outside x_l range; extrapolation refused")
    lo, hi = int(below[-1]), int(above[0])
    w_hi = float((target_fm - xl[lo]) / (xl[hi] - xl[lo]))
    w_lo = 1.0 - w_hi
    if not (0 <= w_lo <= 1 and 0 <= w_hi <= 1):
        raise ValueError("invalid interpolation weights")
    mid = w_lo * field[lo] + w_hi * field[hi]
    # Diagonal/independent marginal-error propagation only.
    mid_err = np.sqrt((w_lo * error[lo]) ** 2 + (w_hi * error[hi]) ** 2)
    halfdiff = 0.5 * (field[hi] - field[lo])
    return mid, mid_err, {
        "method": "linear_interpolation_between_adjacent_longitudinal_slices",
        "target_x_l_fm": float(target_fm),
        "bracketing_x_l_fm": [float(xl[lo]), float(xl[hi])],
        "linear_weights": [w_lo, w_hi],
        "bracketing_half_difference_field": [float(v) for v in halfdiff],
        "bracketing_half_difference_rms_GeV2": float(np.sqrt(np.mean(halfdiff**2))),
        "bracketing_half_difference_max_abs_GeV2": float(np.max(np.abs(halfdiff))),
    }


def make_even_radial_profile(xt, field, error):
    """Return E_even(r), ERR_even(r), and E_odd(r) from signed +/- x_t pairs."""
    zero = np.flatnonzero(np.isclose(xt, 0.0, rtol=0.0, atol=1e-8))
    if len(zero) != 1:
        raise ValueError("x_t must contain exactly one zero coordinate")
    z = int(zero[0])
    r = np.abs(xt[z:])
    even, odd, even_err = np.empty_like(r), np.zeros_like(r), np.empty_like(r)
    even[0], even_err[0] = field[z], error[z]
    for k in range(1, len(r)):
        ip, im = z + k, z - k
        if not math.isclose(float(xt[ip]), -float(xt[im]), rel_tol=0.0, abs_tol=2e-6):
            raise ValueError("unmatched +/- x_t radial pair")
        even[k] = 0.5 * (field[ip] + field[im])
        odd[k] = 0.5 * (field[ip] - field[im])
        even_err[k] = 0.5 * math.hypot(error[ip], error[im])
    rms_even = float(np.sqrt(np.mean(even**2)))
    rms_odd = float(np.sqrt(np.mean(odd**2)))
    diagnostic = {
        "odd_component_rms_GeV2": rms_odd,
        "odd_component_max_abs_GeV2": float(np.max(np.abs(odd))),
        "even_component_rms_GeV2": rms_even,
        "odd_to_even_rms_ratio": float(rms_odd / rms_even) if rms_even else None,
        "even_profile_used_for_cylindrical_integral": True,
        "assumption": "axisymmetry is conditional; +/- agreement is a diagnostic, not proof of full 2-D rotational symmetry",
    }
    return r, even, even_err, odd, diagnostic


def trapezoid_node_weights(x):
    if len(x) < 2:
        raise ValueError("at least two radial nodes are required")
    dx = np.diff(x)
    if np.any(dx <= 0):
        raise ValueError("radial coordinates must be strictly increasing")
    weights = np.empty_like(x)
    weights[0], weights[-1] = dx[0] / 2, dx[-1] / 2
    if len(x) > 2:
        weights[1:-1] = (dx[:-1] + dx[1:]) / 2
    return weights


def integrate_radial_profile(r, e, err):
    """Compute axisymmetric 2-D profile functionals from a radial line profile."""
    dr = trapezoid_node_weights(r)
    a1 = 2 * math.pi * r * dr
    a2 = a1
    ar2 = 2 * math.pi * r**3 * dr
    i1 = float(np.sum(a1 * e))
    i2 = float(np.sum(a2 * e**2))
    ir2 = float(np.sum(ar2 * e))
    scale = max(1.0, float(np.sum(np.abs(a1 * e))))
    if abs(i1) <= 1e-14 * scale:
        raise ValueError("signed integral I1 is zero within numerical tolerance")
    if i2 <= 0 or not math.isfinite(i2):
        raise ValueError("I2 must be positive and finite")
    w2, aip = ir2 / i1, i1**2 / i2
    sigma = 0.5 * i2 / HBARC_GEV_FM**2

    # Diagonal point-error propagation; gradients retain induced covariance
    # among the moments under this diagonal source-error approximation.
    d_i2 = 2 * a2 * e
    grad_w2 = (ar2 * i1 - ir2 * a1) / i1**2
    grad_ipr = (2 * i1 / i2) * a1 - (i1**2 / i2**2) * d_i2
    return {
        "I1_integral_E_d2x_GeV2_fm2": i1,
        "I1_diagonal_error_GeV2_fm2": float(np.sqrt(np.sum((a1 * err)**2))),
        "I2_integral_E2_d2x_GeV4_fm2": i2,
        "I2_diagonal_error_GeV4_fm2": float(np.sqrt(np.sum((d_i2 * err)**2))),
        "Ir2_integral_r2E_d2x_GeV2_fm4": ir2,
        "Ir2_diagonal_error_GeV2_fm4": float(np.sqrt(np.sum((ar2 * err)**2))),
        "w2_second_moment_fm2": w2,
        "w2_diagonal_error_fm2": float(np.sqrt(np.sum((grad_w2 * err)**2))),
        "w_second_moment_fm": math.sqrt(max(0.0, w2)),
        "A_IPR_fm2": aip,
        "A_IPR_diagonal_error_fm2": float(np.sqrt(np.sum((grad_ipr * err)**2))),
        "sigma_half_I2_full_E_x_GeV2": sigma,
        "sigma_half_I2_full_E_x_diagonal_error_GeV2": float(
            0.5 * np.sqrt(np.sum((d_i2 * err)**2)) / HBARC_GEV_FM**2
        ),
        "r_max_integrated_fm": float(r[-1]),
        "field_min_GeV2": float(np.min(e)),
        "field_max_GeV2": float(np.max(e)),
        "negative_radial_nodes": int(np.count_nonzero(e < 0)),
        "uncertainty_model": "diagonal independent pointwise ERR propagation; cross-point/cross-slice covariance unavailable",
        "definitions": {
            "I1": "2*pi*integral_0^R r E(r) dr; signed E retained",
            "I2": "2*pi*integral_0^R r E(r)^2 dr",
            "Ir2": "2*pi*integral_0^R r^3 E(r) dr; signed E retained",
            "w2": "Ir2/I1; second radial moment, not an area",
            "A_IPR": "I1^2/I2; effective profile area under this declared measure, not geometric area",
            "sigma_half_I2_full_E_x": "I2/2 on the full E_x component; not the NP-only sigma_eff and not the full colour sum",
            "sigma_conversion": "divide GeV^4 fm^2 by (hbar*c)^2; hbar*c in GeV fm",
        },
    }


def tail_cutoff_sensitivity(r, e, err, cutoffs_fm):
    results = {}
    for cutoff in cutoffs_fm:
        if cutoff <= 0:
            raise ValueError("tail cutoffs must be positive")
        mask = r <= cutoff + 1e-12
        if np.count_nonzero(mask) < 2:
            results[format(cutoff, ".8g")] = {"status": "insufficient_radial_nodes"}
            continue
        try:
            values = integrate_radial_profile(r[mask], e[mask], err[mask])
        except ValueError as exc:
            results[format(cutoff, ".8g")] = {
                "status": "undefined_for_signed_profile_at_cutoff",
                "nodes_used": int(np.count_nonzero(mask)),
                "actual_r_max_fm": float(r[mask][-1]),
                "reason": str(exc),
            }
            continue
        results[format(cutoff, ".8g")] = {
            "status": "computed_on_nodes_r_le_cutoff",
            "nodes_used": int(np.count_nonzero(mask)),
            "actual_r_max_fm": values["r_max_integrated_fm"],
            "w2_second_moment_fm2": values["w2_second_moment_fm2"],
            "A_IPR_fm2": values["A_IPR_fm2"],
            "sigma_half_I2_full_E_x_GeV2": values["sigma_half_I2_full_E_x_GeV2"],
            "I1_integral_E_d2x_GeV2_fm2": values["I1_integral_E_d2x_GeV2_fm2"],
            "I2_integral_E2_d2x_GeV4_fm2": values["I2_integral_E2_d2x_GeV4_fm2"],
        }
    return results


def recompute(path, separation_fm, expected_sha256=None, tail_cutoffs_fm=None):
    xl, xt, field, error, source = read_baker_table(path, expected_sha256)
    midplane = separation_fm / 2
    emid, errmid, longitudinal = interpolate_longitudinal_midplane(
        xl, field, error, midplane
    )
    r, erad, errad, eodd, symmetry = make_even_radial_profile(xt, emid, errmid)
    observables = integrate_radial_profile(r, erad, errad)
    cutoffs = tail_cutoffs_fm if tail_cutoffs_fm is not None else [0.5, 1.0, 1.5, 2.0]
    return {
        "schema": "baker-ex-full-cylindrical-profile-v1",
        "source": source,
        "geometry": {
            "quark_antiquark_separation_fm": float(separation_fm),
            "longitudinal_midplane_x_l_fm": float(midplane),
            "transverse_coordinate": "one signed line coordinate x_t; radial coordinate r=|x_t|",
            "integration_measure": "d^2x_t=2*pi*r*dr, conditional on transverse rotational symmetry",
        },
        "longitudinal_midplane": longitudinal,
        "transverse_symmetry_diagnostic": symmetry,
        "radial_profile": [
            {
                "r_fm": float(r[i]),
                "E_even_GeV2": float(erad[i]),
                "ERR_E_even_diagonal_GeV2": float(errad[i]),
                "E_odd_half_difference_GeV2": float(eodd[i]),
            }
            for i in range(len(r))
        ],
        "observables_full_E_x": observables,
        "tail_cutoff_sensitivity": tail_cutoff_sensitivity(r, erad, errad, cutoffs),
        "scope_and_limits": [
            "EX_FULL-3d.dat is the full E_x component, not E_x^NP.",
            "A single signed transverse line does not prove rotational symmetry; +/- asymmetry is reported, not hidden.",
            "Signed E_x is retained in I1 and Ir2; E_x is squared only in I2.",
            "The marginal ERR column contains no cross-coordinate covariance matrix.",
            "No tail extrapolation is applied beyond the last radial data point.",
            "A_IPR, w2 and the quadratic full-E_x functional are distinct observables.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="path to Baker ancillary EX_FULL-3d.dat")
    parser.add_argument("--separation-fm", type=float, required=True,
                        help="Q--anti-Q separation d in fm; midplane is d/2")
    parser.add_argument("--expected-sha256", default=EXPECTED_SOURCE_SHA256,
                        help="raw-file SHA-256 assertion (defaults to the committed EX_FULL-3d.dat digest, locally recomputed)")
    parser.add_argument("--tail-cutoffs-fm", default="0.5,1.0,1.5,2.0")
    parser.add_argument("--output", default="-", help="JSON output path or '-' for stdout")
    args = parser.parse_args()
    if args.separation_fm <= 0:
        parser.error("--separation-fm must be positive")
    try:
        cutoffs = [float(v) for v in args.tail_cutoffs_fm.split(",") if v.strip()]
        result = recompute(args.input, args.separation_fm, args.expected_sha256, cutoffs)
        rendered = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        if args.output == "-":
            print(rendered, end="")
        else:
            Path(args.output).write_text(rendered, encoding="utf-8")
    except (OSError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
