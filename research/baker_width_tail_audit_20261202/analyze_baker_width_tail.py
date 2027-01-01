#!/usr/bin/env python3
"""Reproduce the Baker full-width endpoint audit.

Uses only the Python standard library. Run:
    python3 analyze_baker_width_tail.py
    python3 analyze_baker_width_tail.py --output analysis.json
Input .agr files are preserved as raw upstream bytes in data/.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
HBARC_GEV_FM = 0.1973269804

TARGET_D_FM = 0.912182
LATTICE_A_FM = 0.15203
MIDPLANE_XL_FM = TARGET_D_FM / 2.0
TARGET_SET = "G0.S0"
FULL_INTEGRAL_SET = "G0.S2"
NP_INTEGRAL_SET = "G0.S0"

SCALING_SETS = {
    "G0.S0": 0.912182,
    "G0.S1": 0.886605,
    "G0.S2": 0.854799,
    "G0.S3": 0.959801,
    "G0.S4": 0.949777,
}

EXPECTED_SHA256 = {
    "Ex_FULL_d0.9fm_scaling_normfact.agr":
        "90faabfc5a243e840d7e3349488f0c814ed225b9c3aa9cb965bfd28457223d6a",
    "Ex_NP_d0.9fm_scaling_normfact.agr":
        "68e4e9e879910ad339c73c4f4ce2e97af3786f1f7fb2820a055d28a5202e539e",
    "width_from_integral.agr":
        "eb6cde15b32f2454c8a7dafdfd6f7f2cc9613c6fe81d3c51a1bab2cf7414ffc3",
    "EX_FULL-3d.dat":
        "9a9951ddfee7cfd921f8b51a628698d0fa63163377cd8587b031aae2ab0ed87f",
}

EXPECTED_GIT_BLOB_SHA1 = {
    "sqrtstring_from_integral.agr": "668d41a18948241ba2d6ad0914b3a21627681500",
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_inputs() -> dict[str, dict[str, Any]]:
    result = {}
    for filename, expected in EXPECTED_SHA256.items():
        path = DATA / filename
        if not path.is_file():
            raise FileNotFoundError(path)
        digest = sha256_file(path)
        if digest != expected:
            raise ValueError(f"{filename}: SHA-256 {digest}, expected {expected}")
        result[filename] = {
            "bytes": path.stat().st_size,
            "sha256": digest,
            "status": "PASS",
        }
    for filename, expected in EXPECTED_GIT_BLOB_SHA1.items():
        path = DATA / filename
        raw = path.read_bytes()
        header = f"blob {len(raw)}\0".encode("ascii")
        digest = hashlib.sha1(header + raw).hexdigest()
        if digest != expected:
            raise ValueError(f"{filename}: Git blob SHA-1 {digest}, expected {expected}")
        result[filename] = {
            "bytes": len(raw),
            "git_blob_sha1": digest,
            "upstream_original_sha256": "b9c775a7b754e7ff1d0ba8aeaebfea22a923a61304ad3f861e900ab4c2dd8ee6",
            "status": "PASS",
            "note": "GitHub API UTF-8-normalized text copy; numeric Grace series retained",
        }
    return result


def read_grace_set(path: Path, target: str) -> list[tuple[float, float, float]]:
    """Read xydy rows from one Grace target; retain both signed x coordinates."""
    active = False
    found = False
    rows = []
    for line in path.read_bytes().decode("latin-1").splitlines():
        if line.startswith("@target "):
            active = line.split()[-1] == target
            found = found or active
            continue
        if not active:
            continue
        if line.strip() == "&":
            break
        fields = line.split()
        if len(fields) != 3:
            continue
        try:
            x, value, error = map(float, fields)
        except ValueError:
            continue
        rows.append((x, value, error))
    if not found or not rows:
        raise ValueError(f"{path.name}: missing data set {target}")
    return rows


def fold_even_profile(
    signed_rows: list[tuple[float, float, float]],
) -> tuple[list[float], list[float], list[float]]:
    """Fold +/- x_t and propagate marginal errors."""
    by_x = {round(x, 6): (value, error) for x, value, error in signed_rows}
    xs = sorted(x for x, _, _ in signed_rows)
    if len(by_x) != len(signed_rows):
        raise ValueError("duplicate transverse coordinates")
    if not any(abs(x) < 1e-8 for x in xs):
        raise ValueError("profile has no x_t=0 point")
    if any(round(-x, 6) not in by_x for x in xs):
        raise ValueError("profile is not symmetric on the stored +/- grid")

    radii = sorted({round(abs(x), 6) for x in xs})
    values, errors = [], []
    for radius in radii:
        if radius == 0:
            value, error = by_x[0.0]
        else:
            yp, ep = by_x[radius]
            ym, em = by_x[-radius]
            value = 0.5 * (yp + ym)
            error = 0.5 * math.hypot(ep, em)
        values.append(value)
        errors.append(error)
    return radii, values, errors


def trapezoid_node_weights(x: list[float]) -> list[float]:
    if len(x) < 2:
        raise ValueError("at least two radial nodes required")
    dx = [x[i + 1] - x[i] for i in range(len(x) - 1)]
    if any(v <= 0 for v in dx):
        raise ValueError("radii must be strictly increasing")
    weights = [0.0] * len(x)
    weights[0] = dx[0] / 2.0
    weights[-1] = dx[-1] / 2.0
    for i in range(1, len(x) - 1):
        weights[i] = 0.5 * (dx[i - 1] + dx[i])
    return weights


def integrate_radial(
    radii: list[float],
    values: list[float],
    errors: list[float],
    *,
    append_zero_node: bool,
) -> dict[str, Any]:
    """Signed 2*pi*r dr moments; optional next-node E=0 is an explicit hypothesis."""
    r, e, err = list(radii), list(values), list(errors)
    if append_zero_node:
        dr_next = r[-1] - r[-2]
        r.append(r[-1] + dr_next)
        e.append(0.0)
        err.append(0.0)

    node_weights = trapezoid_node_weights(r)
    a0 = [2.0 * math.pi * r[i] * node_weights[i] for i in range(len(r))]
    a2 = [2.0 * math.pi * r[i] ** 3 * node_weights[i] for i in range(len(r))]

    i0 = sum(a0[i] * e[i] for i in range(len(r)))
    i2 = sum(a2[i] * e[i] for i in range(len(r)))
    i_sq = sum(a0[i] * e[i] ** 2 for i in range(len(r)))
    if i0 <= 0 or i2 <= 0 or i_sq <= 0:
        raise ValueError("signed width moments must be positive for sqrt(I2/I0)")

    width = math.sqrt(i2 / i0)
    grad_w2 = [
        (a2[i] * i0 - i2 * a0[i]) / (i0 ** 2)
        for i in range(len(r))
    ]
    var_w2 = sum((grad_w2[i] * err[i]) ** 2 for i in range(len(r)))
    width_error = math.sqrt(var_w2) / (2.0 * width)

    grad_isq = [2.0 * a0[i] * e[i] for i in range(len(r))]
    var_isq = sum((grad_isq[i] * err[i]) ** 2 for i in range(len(r)))
    sqrt_sigma = math.sqrt(0.5 * i_sq / (HBARC_GEV_FM ** 2))
    sqrt_sigma_error = math.sqrt(var_isq) / (
        4.0 * (HBARC_GEV_FM ** 2) * sqrt_sigma
    )

    return {
        "n_radial_nodes": len(r),
        "r_max_fm": r[-1],
        "I0_signed_2pi_r_E_dr": i0,
        "I2_signed_2pi_r3_E_dr": i2,
        "width_fm": width,
        "width_diagonal_error_fm": width_error,
        "sqrt_sigma_eff_GeV": sqrt_sigma,
        "sqrt_sigma_diagonal_error_GeV": sqrt_sigma_error,
        "outer_boundary": (
            "one extra lattice step with E=0 and error=0 (hypothesis)"
            if append_zero_node else
            "last stored radial node; no extrapolation"
        ),
        "uncertainty_model": (
            "diagonal pointwise errors after +/- even-folding; "
            "no cross-coordinate covariance"
        ),
    }


def find_integrated_value(
    rows: list[tuple[float, float, float]], distance: float
) -> tuple[float, float]:
    matches = [row for row in rows if abs(row[0] - distance) < 2e-6]
    if len(matches) != 1:
        raise ValueError(f"expected one integrated value at d={distance}")
    return matches[0][1], matches[0][2]


def parse_full_3d(path: Path):
    xl_values, xt_values = set(), set()
    grid = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if not line or line.startswith(("#", "%", "@", "&")):
            continue
        x_l, x_t, ex, error = map(float, line.split())
        xl_values.add(x_l)
        xt_values.add(x_t)
        if x_t in grid.setdefault(x_l, {}):
            raise ValueError("duplicate coordinate in EX_FULL-3d.dat")
        grid[x_l][x_t] = (ex, error)
    xl, xt = sorted(xl_values), sorted(xt_values)
    if len(xl) != 7 or len(xt) != 29 or sum(map(len, grid.values())) != 203:
        raise ValueError("EX_FULL-3d.dat is not the expected complete 7x29 grid")
    return xl, xt, grid


def full_3d_midplane_audit(scaling_rows):
    xl, xt, grid = parse_full_3d(DATA / "EX_FULL-3d.dat")
    lower = max(x for x in xl if x < MIDPLANE_XL_FM)
    upper = min(x for x in xl if x > MIDPLANE_XL_FM)
    alpha = (MIDPLANE_XL_FM - lower) / (upper - lower)
    mid = {}
    for x_t in xt:
        e0, s0 = grid[lower][x_t]
        e1, s1 = grid[upper][x_t]
        mid[x_t] = (
            (1.0 - alpha) * e0 + alpha * e1,
            math.hypot((1.0 - alpha) * s0, alpha * s1),
        )
    radial_rows = [(x, *mid[x]) for x in xt]
    radii, values, errors = fold_even_profile(radial_rows)
    integrated = integrate_radial(radii, values, errors, append_zero_node=False)

    scaling_by_x = {round(x, 6): value for x, value, _error in scaling_rows}
    core = [
        abs(mid[x_t][0] / (1.25 * scaling_by_x[round(x_t, 6)]) - 1.0)
        for x_t in xt if abs(x_t) <= 0.456091 + 1e-9
    ]
    return {
        "grid_shape_xl_by_xt": [len(xl), len(xt)],
        "xl_values_fm": xl,
        "target_midplane_xl_fm": MIDPLANE_XL_FM,
        "interpolation_bracket_xl_fm": [lower, upper],
        "interpolation_weights": [1.0 - alpha, alpha],
        "full_3d_table_cylindrical_width": integrated,
        "scaling_core_test": {
            "factor_tested": 1.25,
            "core_abs_xt_max_fm": 0.456091,
            "max_abs_relative_residual": max(core),
            "interpretation": (
                "the 3-D table midplane is approximately 1.25 times the scaling "
                "midplane on the central core. This changes sqrt(sigma) but a "
                "constant factor cancels from w; it does not explain the width gap."
            ),
        },
    }


def build_analysis() -> dict[str, Any]:
    input_hashes = verify_inputs()
    width_path = DATA / "width_from_integral.agr"
    sigma_path = DATA / "sqrtstring_from_integral.agr"
    full_path = DATA / "Ex_FULL_d0.9fm_scaling_normfact.agr"
    np_path = DATA / "Ex_NP_d0.9fm_scaling_normfact.agr"

    author_width_full = read_grace_set(width_path, "G0.S2")
    author_width_np = read_grace_set(width_path, "G0.S0")
    author_sigma_full = read_grace_set(sigma_path, "G0.S2")
    author_sigma_np = read_grace_set(sigma_path, "G0.S0")

    output: dict[str, Any] = {
        "schema_version": 1,
        "scope": "Baker et al. arXiv:2409.20168v1, endpoint/width discrepancy audit",
        "variables": {
            "target_d_fm": TARGET_D_FM,
            "lattice_spacing_a_fm": LATTICE_A_FM,
            "target_midplane_xl_fm": MIDPLANE_XL_FM,
            "target_scaling_grace_set": TARGET_SET,
            "full_integrated_grace_set": FULL_INTEGRAL_SET,
            "np_integrated_grace_set": NP_INTEGRAL_SET,
            "target_full_scaling_outer_r_fm": 2.128424,
            "candidate_next_node_r_fm": 2.280454,
            "candidate_next_node_field_GeV2": 0.0,
        },
        "input_hash_receipts": input_hashes,
        "integral_definition": {
            "measure": "2*pi*r dr",
            "I0": "2*pi*integral r*E(r) dr (signed field)",
            "I2": "2*pi*integral r^3*E(r) dr (signed field)",
            "width": "sqrt(I2/I0)",
            "sigma_eff": "integral E(r)^2 d^2x / 2; constant HBARC conversion",
            "quadrature": "composite trapezoidal rule on radial nodes",
        },
        "candidate_typo": {
            "name": "possible omitted next radial boundary node (off-by-one endpoint)",
            "status": "HYPOTHESIS_NOT_VERIFIED",
            "confirmed_publication_typo": False,
            "reason": (
                "the author-integrated value is present in the author's Grace file; "
                "adding one next lattice node with E=0 brings the central full width "
                "close to it, but the article does not document this full-field tail rule"
            ),
        },
        "scaling_profiles": {},
    }

    for kind, path, width_series, sigma_series in (
        ("full", full_path, author_width_full, author_sigma_full),
        ("np", np_path, author_width_np, author_sigma_np),
    ):
        kind_out = {}
        for set_name, distance in SCALING_SETS.items():
            raw_rows = read_grace_set(path, set_name)
            radii, values, errors = fold_even_profile(raw_rows)
            measured = integrate_radial(radii, values, errors, append_zero_node=False)
            zero = integrate_radial(radii, values, errors, append_zero_node=True)
            author_w, author_w_err = find_integrated_value(width_series, distance)
            author_s, author_s_err = find_integrated_value(sigma_series, distance)
            kind_out[set_name] = {
                "d_fm": distance,
                "source_rows_signed": len(raw_rows),
                "radial_nodes": len(radii),
                "author_width_fm": author_w,
                "author_width_error_fm": author_w_err,
                "author_sqrt_sigma_eff_GeV": author_s,
                "author_sqrt_sigma_error_GeV": author_s_err,
                "measured_endpoint": measured,
                "append_zero_next_node": zero,
                "width_abs_residual_measured_fm": abs(measured["width_fm"] - author_w),
                "width_abs_residual_zero_node_fm": abs(zero["width_fm"] - author_w),
            }
        output["scaling_profiles"][kind] = kind_out

    output["target_comparison"] = {
        "full": output["scaling_profiles"]["full"][TARGET_SET],
        "np": output["scaling_profiles"]["np"][TARGET_SET],
    }
    output["full_3d_grid_comparison"] = full_3d_midplane_audit(
        read_grace_set(full_path, TARGET_SET)
    )
    output["np_3d_grid_availability"] = {
        "status": "NOT_FOUND_IN_ARXIV_ANCILLARY_INDEX",
        "available_target_distance_data": {
            "file": "Ex_NP_d0.9fm_scaling_normfact.agr",
            "shape": "five 1-D midplane profiles; 29 signed transverse coordinates per profile",
            "has_seven_longitudinal_slices": False,
        },
        "other_np_surface_file": {
            "file": "ENP_1064_0532.agr",
            "recorded_setup": "beta=6.3942, d=7a=1.064 fm, x_l=0.532 fm",
            "same_target_as_d6a": False,
        },
        "missing_required_component_for_exact_curl_reconstruction": "E_y on the corresponding longitudinal/transverse grid",
        "consequence": (
            "a 7x29 E_x^NP table cannot be reconstructed exactly from EX_FULL-3d.dat; "
            "the curl subtraction uses transverse E_y and a boundary prescription"
        ),
    }
    output["interpretation_limits"] = [
        "A next-node E=0 extension is a sensitivity scenario, not an author-confirmed prescription.",
        "The 2020 curl-method boundary condition E_x^C(y_max+1)=0 concerns Coulomb subtraction, not the integration endpoint of the full E_x width.",
        "The author paper states trapezoidal integration but does not state the full-field tail endpoint rule.",
        "Point errors are propagated diagonally; cross-coordinate and cross-ensemble covariance are unavailable.",
        "No NP 7x29 spatial grid or exact author curl reconstruction is claimed.",
        "No ToV scientific result is claimed.",
    ]
    return output


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, help="write the JSON variable report to this path")
    args = parser.parse_args()
    result = build_analysis()
    rendered = json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
