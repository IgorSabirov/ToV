"""Cross-check the shared coordinates and exact-k spectrum ratios in the vm-lab record."""
import argparse
import csv
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np


def section(path, panel, temperature):
    intersections = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            if row["panel"] != panel:
                continue
            t0, t1 = float(row["T0_MeV"]), float(row["T1_MeV"])
            if not min(t0, t1) <= temperature < max(t0, t1):
                continue
            m0, m1 = float(row["m0_GeV"]), float(row["m1_GeV"])
            mass = m0 + (m1 - m0) * (temperature - t0) / (t1 - t0)
            intersections.setdefault((row["curve"], float(row["level"])), []).append(mass)
    target, = intersections["delta_neff", 0.2]
    borders = sorted((m, r) for (curve, r), masses in intersections.items()
                     if curve == "r_min" for m in masses)
    lower = [r for m, r in borders if m < target][-1]
    upper = [r for m, r in borders if m > target][0]
    return {"m_GeV": target, "r_band": [lower, upper]}


def power(archive, case):
    with np.load(io.BytesIO(archive.read(case + "/sample.npz"))) as data:
        pk = data["pk"]
    # Both k values are actual native export nodes.
    return np.array([pk[pk[:, 0] == k, 1].item() for k in (0.1, 0.2)])


def verify(root):
    panels = {p: section(root/"figure10_segments.csv", p, 150.) for p in ("I", "II")}
    if abs(panels["I"]["m_GeV"] - panels["II"]["m_GeV"]) > 0.002:
        raise ValueError("Panel calibrations disagree at 150 MeV")
    if panels["II"]["r_band"][1] >= panels["I"]["r_band"][0]:
        raise ValueError("Expected disjoint minimum-fraction bands")
    reference = json.loads((root/"observables.json").read_text())
    ratios = {}
    with ZipFile(root/"slip_samples.zip") as archive:
        for case in reference["slip"]:
            ratio = 100 * (power(archive, "locked_"+case) / power(archive, "native_"+case) - 1)
            np.testing.assert_allclose(ratio, reference["slip"][case]["pk_pct"][2:4], rtol=0, atol=1e-10)
            ratios[case] = ratio.tolist()
    return {"T_AR_MeV": 150, "Delta_N": 0.2, "panels": panels, "k_h_per_Mpc": [0.1,0.2], "P_change_pct": ratios}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="vm-lab analysis/MIRROR_TWIN_HIGGS_20261207/projection")
    print(json.dumps(verify(parser.parse_args().data), indent=2))
