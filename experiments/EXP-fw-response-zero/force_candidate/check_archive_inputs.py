"""Audit the six supplied NPZs locally, emitting aggregate comparisons only."""
import argparse
import json
from pathlib import Path

import numpy as np

from archived_lookup import ArchivedLookup
from generator import compare_grid


def circulation(field, x, y):
    """Counterclockwise integral, Simpson on each individual grid interval."""
    def integrate(axis, values):
        a, b = axis[:-1], axis[1:]
        return np.sum((b-a)*(values(a) + 4*values((a+b)/2) + values(b))/6)
    return float(integrate(x, lambda v: field(v,y[0])[...,0] - field(v,y[-1])[...,0])
                 + integrate(y, lambda v: field(x[-1],v)[...,1] - field(x[0],v)[...,1]))


def audit(root):
    v3 = root/"forcegrid_FW3mode_v3.npz"
    with (np.load(root/"forcegrid_FW3mode.npz", allow_pickle=False) as a,
          np.load(root/"forcegrid_FW3mode_v2.npz", allow_pickle=False) as b,
          np.load(v3, allow_pickle=False) as c):
        old = len(a["QH"])
        same12 = (np.array_equal(a["QP"], b["QP"]) and np.array_equal(a["QH"], b["QH"][:old])
                  and all(np.array_equal(a[k], b[k][:,:old]) for k in ("Fp","Fh","ND")))
        same23 = all(np.array_equal(b[k],c[k]) for k in b.files)
        shape = c["Fp"].shape
        x, y = c["QP"][12:37], c["QH"][12:37]
        bound = {k: float(np.abs(c[k][c["QP"]==0]).max()) for k in ("Fp","Fh")}
    with np.load(root/"forcegrid_fixed.npz", allow_pickle=False) as z:
        p = json.loads(z["params_json"].item())
        fixed = dict(kappa=p["kappa"], J=p["J"], g0=p["g0"], Ew=p["Ew"],
                     max_error_Fp=float(abs(z["Fp"]-p["kappa"]*(z["nB"]-z["nA"])).max()),
                     max_error_Fh=float(abs(z["Fh"]-p["g0"]*z["XG"]).max()))
    with np.load(root/"block24_chiA.npz", allow_pickle=False) as z:
        u, action, coef = z["rhos"], z["dAs"], z["coef"]
        chi = dict(amplitudes=u.tolist(), contrasts=action.tolist(), quadratic=coef.tolist(),
                   max_fit_error=float(abs(np.polyval(coef,u)-action).max()),
                   chi_num=z["chi_num"].item(), chi_th=z["chi_th"].item())
    with np.load(root/"block2D_B22_legA_control_raw.npz", allow_pickle=False) as z:
        control = {k:list(z[k].shape) for k in z.files}
    return dict(v3_shape=shape, v1_matches_v2_on_overlap=same12, v2_matches_v3=same23,
                differences_from_candidate=compare_grid(v3,1.,0.), max_force_on_qp0=bound,
                contour=[x[0],x[-1],y[0],y[-1]],
                circulation_v3=circulation(ArchivedLookup(v3).electronic,x,y),
                fixed_file=fixed, response=chi, legA_control=control)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.directory), indent=2, allow_nan=False))
