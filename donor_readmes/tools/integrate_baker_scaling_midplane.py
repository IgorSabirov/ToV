#!/usr/bin/env python3
"""Cylindrical integrals of the author midplane curves, not of EX_FULL-3d.dat.

The d≈0.9 fm scaling Grace files store the midplane profiles named
EX_FULL-midplane.dat-normalized and EX_NP-midplane.dat-normalized.
Their sets are compared with the author-integrated width and sqrt(sigma_eff)
series. Quadrature is the existing signed 2*pi*r dr measure. No tail is
added. Width errors are the diagonal propagation of the quoted midplane
errors; that is not a covariance-aware uncertainty.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

from recompute_baker_ex_full_profile import (
    integrate_radial_profile,
    make_even_radial_profile,
    read_baker_table,
    interpolate_longitudinal_midplane,
    EXPECTED_SOURCE_SHA256,
)

# Separations are the author-integrated Grace abscissae. Legends in the
# scaling files identify the same ensembles at the printed precision.
SCALING_DISTANCE_FM = {
    "G0.S0": 0.912182,
    "G0.S1": 0.886605,
    "G0.S2": 0.854799,
    "G0.S3": 0.959801,
    "G0.S4": 0.949777,
}


def read_grace_xydy(path: Path, target: str) -> list[tuple[float, float, float]]:
    rows: list[tuple[float, float, float]] = []
    active = False
    found = False
    for line in path.read_text(encoding="latin-1").splitlines():
        if line.startswith("@target "):
            active = line.split()[-1] == target
            found = found or active
            continue
        if not active:
            continue
        if line.strip() == "&":
            break
        parts = line.split()
        if len(parts) != 3:
            continue
        rows.append(tuple(map(float, parts)))
    if not found or not rows:
        raise ValueError(f"{path.name} has no xydy rows for {target}")
    return rows


def _series_map(path: Path, target: str) -> dict[float, tuple[float, float]]:
    return {round(x, 6): (y, err) for x, y, err in read_grace_xydy(path, target)}


def integrate_curve(rows: list[tuple[float, float, float]]) -> dict:
    xs = [row[0] for row in rows]
    field = [row[1] for row in rows]
    error = [row[2] for row in rows]
    r, even, even_err, _odd, diagnostic = make_even_radial_profile(xs, field, error)
    values = integrate_radial_profile(r, even, even_err)
    width = values["w_second_moment_fm"]
    sigma = values["sigma_half_I2_full_E_x_GeV2"]
    sqrt_sigma = math.sqrt(sigma)
    return {
        "w_fm": width,
        "w_diagonal_error_fm": values["w2_diagonal_error_fm2"] / (2.0 * width),
        "sqrt_sigma_eff_GeV": sqrt_sigma,
        "sqrt_sigma_diagonal_error_GeV": (
            values["sigma_half_I2_full_E_x_diagonal_error_GeV2"] / (2.0 * sqrt_sigma)
        ),
        "odd_component_max_abs_GeV2": diagnostic["odd_component_max_abs_GeV2"],
        "r_max_fm": values["r_max_integrated_fm"],
    }


def _pull(value: float, error: float, published: float, published_error: float) -> float:
    return (value - published) / math.hypot(error, published_error)


def compare_scaling_directory(ancillary: Path) -> dict:
    width_path = ancillary / "width_from_integral.agr"
    sigma_path = ancillary / "sqrtstring_from_integral.agr"
    published = {
        "full": (
            _series_map(width_path, "G0.S2"),
            _series_map(sigma_path, "G0.S2"),
            ancillary / "Ex_FULL_d0.9fm_scaling_normfact.agr",
        ),
        "np": (
            _series_map(width_path, "G0.S0"),
            _series_map(sigma_path, "G0.S0"),
            ancillary / "Ex_NP_d0.9fm_scaling_normfact.agr",
        ),
    }
    report = {
        "scope": (
            "Cylindrical integral of author scaling midplanes. "
            "Not an integral of EX_FULL-3d.dat and not a ToV scientific run."
        ),
        "measure": "signed 2*pi*r dr over the stored radial nodes; no tail added",
        "fields": {},
    }
    for kind, (width_map, sigma_map, path) in published.items():
        sets = {}
        for target, distance in SCALING_DISTANCE_FM.items():
            integrated = integrate_curve(read_grace_xydy(path, target))
            w_pub, w_err = width_map[round(distance, 6)]
            s_pub, s_err = sigma_map[round(distance, 6)]
            sets[target] = {
                "d_fm": distance,
                "integrated": integrated,
                "published_w_fm": w_pub,
                "published_w_error_fm": w_err,
                "published_sqrt_sigma_GeV": s_pub,
                "published_sqrt_sigma_error_GeV": s_err,
                "w_pull_if_independent": _pull(
                    integrated["w_fm"], integrated["w_diagonal_error_fm"], w_pub, w_err
                ),
                "sqrt_sigma_pull_if_independent": _pull(
                    integrated["sqrt_sigma_eff_GeV"],
                    integrated["sqrt_sigma_diagonal_error_GeV"],
                    s_pub,
                    s_err,
                ),
            }
        report["fields"][kind] = {"source": path.name, "sets": sets}

    dat = ancillary / "EX_FULL-3d.dat"
    xl, xt, field, error, _meta = read_baker_table(dat, EXPECTED_SOURCE_SHA256)
    mid, _mid_err, _info = interpolate_longitudinal_midplane(xl, field, error, 0.912182 / 2)
    scaling = read_grace_xydy(ancillary / "Ex_FULL_d0.9fm_scaling_normfact.agr", "G0.S0")
    scale_by_x = {round(x, 6): y for x, y, _err in scaling}
    core = []
    for x_coord, value in zip(xt, mid):
        if abs(x_coord) <= 0.456091 + 1e-9:
            core.append(value / scale_by_x[round(float(x_coord), 6)] / 1.25 - 1.0)
    report["ex_full_3d_versus_scaling_midplane"] = {
        "core_abs_xt_max_fm": 0.456091,
        "scale_factor_tested": 1.25,
        "max_abs_relative_residual": max(abs(v) for v in core),
        "note": (
            "The 3-D table midplane is 1.25 times the scaling midplane on this core, "
            "to the residual above. Integrating the 3-D table therefore cannot reproduce "
            "the published sqrt(sigma_eff). The factor cancels in w, so it does not "
            "explain the width."
        ),
    }
    return report


def main() -> int:
    ancillary = Path(sys.argv[1]) if len(sys.argv) > 1 else (
        Path(__file__).resolve().parents[1] / "ancillary/arxiv-2409.20168v1"
    )
    print(json.dumps(compare_scaling_directory(ancillary), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
