"""Q-02 producer. Exact link, matter and coherent-port calculations."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import runpy

r133 = runpy.run_path(str(Path(__file__).resolve().parents[1] / "EXP-r133-marked-spinor/check.py"))
mul, adj, su2 = (r133[k] for k in ("mul", "adj", "su2"))
data = r133["matrix_data"]


def trace_half(matrix):
    trace = matrix[0][0] + matrix[1][1]
    assert trace.im == 0
    return trace.re / 2


def q8_test():
    # Index by exact SU(2) matrices. All links and all three frames vary independently.
    units = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    group = [su2(*(s * x for x in u)) for u in units for s in (1, -1)]
    table = [[group.index(mul(a, b)) for b in group] for a in group]
    inverse = [group.index(adj(a)) for a in group]
    traces = [trace_half(a) for a in group]
    indices = range(len(group))
    transforms = [[[table[table[i][u]][inverse[j]] for j in indices] for u in indices]
                  for i in indices]
    triples = list(product(indices, repeat=3))
    histogram = Counter()
    failures = Counter(matrix=0, trace=0, cyclic_base=0, reverse=0)
    configurations = changed = 0
    for x, y, z in triples:
        h = table[table[x][y]][z]
        histogram[str(traces[h])] += 1
        failures["cyclic_base"] += table[table[y][z]][x] != transforms[inverse[x]][h][inverse[x]]
        reverse = table[table[inverse[z]][inverse[y]]][inverse[x]]
        failures["reverse"] += reverse != inverse[h]
        for a, b, c in triples:
            xy = table[transforms[a][x][b]][transforms[b][y][c]]
            result = table[xy][transforms[c][z][a]]
            failures["matrix"] += result != transforms[a][h][a]
            failures["trace"] += traces[result] != traces[h]
            changed += result != h
            configurations += 1
    # Common fixed base A and installed frames. Interchanging x and y is a control defect.
    ix, iy = group.index(su2(0, 1, 0, 0)), group.index(su2(0, 0, 1, 0))
    ordered, swapped = table[ix][iy], table[iy][ix]
    order_witness = ordered != swapped and traces[ordered] == traces[swapped] == 0
    stats = dict(link_triples=len(triples), frame_triples=len(triples), combinations=configurations,
                 matrix_changed=changed, wilson_histogram=histogram, failures=failures,
                 opposite_order=dict(xy=data(group[ordered]), yx=data(group[swapped])))
    checks = dict(q8_covariance=not any(failures.values()),
                  q8_complete=configurations == 8**6 and changed == 98304,
                  q8_trace_counts=histogram == {"1": 64, "-1": 64, "0": 384},
                  same_trace_wrong_matrix=order_witness)
    return stats, checks


def holonomy(state):
    matrix = r133["identity"]
    for _, _, link in state.rows:  # history() returns the ring starting at the final mark
        matrix = mul(matrix, link)
    return matrix


def change(left, link, right):
    return mul(left, mul(link, adj(right)))


def material_test():
    x, y, z, h, port, e1 = (r133[k] for k in ("x", "y", "z", "h", "contact_b", "e1"))
    raw = r133["State"](tuple((*row, link) for row, link in zip(r133["initial"], (x, y, z))),
                        r133["B"], e1, port)
    # A, B, C, right daughter, and external port have their own chosen frames.
    ka, kb, kc, kr, kp = y, z, x, h, port
    frames = (ka, kb, kc)
    new_rows = tuple((n, l, change(frames[i], link, frames[(i+1) % 3]))
                     for i, (n, l, link) in enumerate(raw.rows))
    gauged = r133["State"](new_rows, raw.mark, mul(kb, e1), change(kb, port, kp))
    expected = r133["reference"]["forward"](r133["initial"], (1, -1))
    checks = {}
    finals = []
    for order in ("MS", "SM"):
        _, state = r133["history"](raw, h, order)
        _, moved = r133["history"](gauged, change(kc, h, kr), order)
        finals.append(state)
        p, m = r133["readings"](state, e1, e1)
        probe = mul(ka, e1)
        moved_p, moved_m = r133["readings"](moved, probe, mul(kp, e1))
        expected_mark = r133["join"](r133["B"], r133["left"](r133["left"](r133["C"])))
        names = tuple(row[:2] for row in state.rows)
        checks[order + "_named_step"] = (r133["reference"]["equal"](names, expected)
                                          and state.rows[0][0] == state.mark == expected_mark
                                          and tuple(row[:2] for row in moved.rows) == names
                                          and moved.mark == state.mark)
        checks[order + "_based_holonomy"] = (holonomy(state) == holonomy(raw)
                                               and holonomy(moved) == change(ka, holonomy(state), ka))
        checks[order + "_matter_covariance"] = (moved_p == change(ka, p, ka) and moved_m == m
                and mul(adj(probe), mul(moved_p, probe)) == mul(adj(e1), mul(p, e1))
                and moved.psi == mul(ka, state.psi) and moved.contact == change(ka, state.contact, kp))
    a, b = finals
    checks["same_full_decorated_endpoint"] = a == b
    p, m = r133["readings"](a, e1, e1)
    h_final = holonomy(a)
    controls = {}
    for defect in ("omit", "sign"):
        _, bad = r133["history"](raw, h, "SM", defect)
        bad_p, bad_m = r133["readings"](bad, e1, e1)
        controls[defect] = dict(same_graph_and_links=bad.rows == a.rows,
                                projector_distance=str(r133["projector_distance"](p, bad_p)),
                                coherent_contact=bad_m.data())
    checks["wrong_material_transport"] = (controls["omit"]["same_graph_and_links"]
            and controls["omit"]["projector_distance"] == "4/5"
            and controls["omit"]["coherent_contact"] != m.data())
    checks["relative_centre_sign"] = (controls["sign"]["same_graph_and_links"]
            and controls["sign"]["projector_distance"] == "0" and m.norm2() > 0
            and controls["sign"]["coherent_contact"] == [str(-m.re), str(-m.im)])
    checks["port_quadratures_nonzero"] = m.re != 0 and m.im != 0
    p_probe = mul(adj(e1), mul(p, e1))[0][0]
    checks["observable_domains"] = p_probe.im == 0 and 0 <= p_probe.re <= 1
    record = dict(producer="Q-02", recipient="Q10", interface="IF-Q02-Q10-TRANSPORT",
                  preparation=dict(model="R133", initial_ring=r133["initial"], initial_mark=raw.mark,
                                   histories=["MSQ", "SMQ"], group="SU(2)", probe="q_A=eta_port=e1",
                                   phase_reference="common coherent port", units="dimensionless"),
                  final_ring=[row[:2] for row in a.rows], base=a.mark,
                  frame="inherited from A", matrix_encoding="entries are [Re, Im] as rational strings",
                  covariant=dict(based_holonomy=data(h_final), matter_projector=data(p)),
                  invariant=dict(wilson_trace_half=str(trace_half(h_final)),
                                 probe_probability=str(p_probe.re), coherent_contact=m.data()),
                  scope="One named full F from (1,2,12); the declared links, port and two histories.")
    return record, controls, checks


def run():
    q8, checks = q8_test()
    record, controls, material_checks = material_test()
    checks.update(material_checks)
    result = dict(assertions=checks, q8=q8, material_controls=controls, outputs={})
    if all(checks.values()):
        result["outputs"]["q02_frame_transport"] = record
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    parser.parse_args()  # Both profiles exhaust the same finite domain.
    result = run()
    print(json.dumps(result, ensure_ascii=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
