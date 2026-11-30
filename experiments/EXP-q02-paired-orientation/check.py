"""Q02 owns both preparations and emits native endpoint data after its exact checks."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import runpy

parent = Path(__file__).resolve().parents[1]
q02 = runpy.run_path(str(parent / "EXP-q02-frame-transport/check.py"))
r = q02["r133"]
mul, adj, data, change = (q02[k] for k in ("mul", "adj", "data", "change"))


def run():
    baseline = json.loads((parent.parent / "closure/inputs/q02_frame_transport.json").read_text())
    x, y, z, h, port, e, unit = (r[k] for k in ("x", "y", "z", "h", "contact_b", "e1", "identity"))
    raw = r["State"](tuple((*row, link) for row, link in zip(r["initial"], (x, y, z))),
                     r["B"], e, port)
    checks = {}
    cases = {}
    realizations = []
    for label, initial in (("A", e), ("B", mul(adj(x), mul(adj(x), e)))):
        prepared = replace(raw, psi=initial)
        _, reference = r["history"](prepared, h, "MS")
        reference_h = q02["holonomy"](reference)
        reference_p, _ = r["readings"](reference, e, e)
        hp = mul(reference_h, reference_p)
        ph = mul(reference_p, reference_h)
        overlap = hp[0][0] + hp[1][1]
        chi = 1 - overlap.norm2()
        checks[label + "_commutator"] = chi == sum(
            (a-b).norm2() for s, t in zip(hp, ph) for a, b in zip(s, t)) / 2
        record = dict(initial_spinor=data(initial), holonomy=data(reference_h),
                      projector=data(reference_p), chi=str(chi))
        cases[label] = record
        for frame, frames in (("original", (unit,)*5), ("rotated", (y, z, x, h, port))):
            ka, kb, kc, kr, kp = frames
            nodes = (ka, kb, kc)
            links = tuple((u, l, change(nodes[i], link, nodes[(i+1) % 3]))
                          for i, (u, l, link) in enumerate(raw.rows))
            start = replace(raw, rows=links, psi=mul(kb, initial), contact=change(kb, port, kp))
            for order in ("MS", "SM"):
                _, end = r["history"](start, change(kc, h, kr), order)
                q, eta = mul(ka, e), mul(kp, e)
                p, m = r["readings"](end, q, eta)
                matrix = q02["holonomy"](end)
                named = [[u, l] for u, l, _ in end.rows]
                scalar = dict(wilson_trace_half=str(q02["trace_half"](matrix)),
                              probe_probability=str(mul(adj(q), mul(p, q))[0][0].re),
                              coherent_contact=m.data())
                checks["_".join((label, frame, order))] = (
                    json.loads(json.dumps(named)) == baseline["final_ring"]
                    and json.loads(json.dumps(end.mark)) == baseline["base"] and end.rows[0][0] == end.mark
                    and matrix == change(ka, reference_h, ka) and p == change(ka, reference_p, ka)
                    and scalar == baseline["invariant"] and mul(adj(end.psi), end.psi) == mul(adj(e), e))
                realizations.append(dict(case=label, order=order, frame=frame, mark=end.mark,
                    rows=[dict(name=u, label=l, link=data(link)) for u, l, link in end.rows],
                    spinor=data(end.psi)))
    checks["reference_fields"] = (cases["A"]["holonomy"] == baseline["covariant"]["based_holonomy"]
        and cases["A"]["projector"] == baseline["covariant"]["matter_projector"]
        and cases["A"]["holonomy"] == cases["B"]["holonomy"])
    checks["two_exact_orientations"] = ([cases[k]["chi"] for k in ("A", "B")]
                                        == ["288/625", "5177376/9765625"])
    packet = dict(producer="Q-02", recipient="Q10", interface="IF-Q02-Q10-TRANSPORT",
                  initial_ring=baseline["preparation"]["initial_ring"], base=baseline["base"],
                  common_readings=baseline["invariant"], matrix_encoding=baseline["matrix_encoding"],
                  cases=cases, realizations=realizations,
                  scope="One native F, three oriented links. Two freely chosen initial spinors; no metric.")
    return dict(assertions=checks, outputs={"q02_paired_orientation":packet} if all(checks.values()) else {})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    parser.parse_args()
    result = run()
    print(json.dumps(result, ensure_ascii=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
