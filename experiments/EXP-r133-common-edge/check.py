"""Named admission before material readout, exact rational arithmetic."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import runpy

base = runpy.run_path(str(Path(__file__).resolve().parents[1] / "EXP-r133-marked-spinor/check.py"))
ref = base["reference"]
A, B, C, J = (base[k] for k in ("A", "B", "C", "J"))
left, right, join = (ref[k] for k in ("left", "right", "join"))
mul, adj, data = (base[k] for k in ("mul", "adj", "matrix_data"))
identity, e1, zero = base["identity"], base["e1"], base["Gaussian"]()
D = ("cut", "D")
fresh = ("atom", 3)
anchor = join(right(J), left(left(C)))
eps = (1, -1)


@dataclass(frozen=True)
class Stage:
    rows: tuple  # (name, physical label or None for D, expression for the outgoing link)
    mark: tuple

    def active(self):
        return tuple((n, l) for n, l, _ in self.rows if l is not None)


def leaves(term):
    if isinstance(term, str):
        return (term,)
    return leaves(term[0]) + leaves(term[1])


def snapshot(stage):
    return {"mark": stage.mark, "ring": stage.rows}


def split_c(stage):
    c, *rest = base["rotate"](stage.rows, C)
    assert c[:2] == (C, 12) and stage.mark == B
    rows = ((left(C), 8, "h"), (right(C), 4, ("h_inv", c[2])), *rest)
    return Stage(base["rotate"](rows, A), stage.mark)


def erase_cut(stage):
    rows = list(stage.rows)
    i = next(i for i, row in enumerate(rows) if row[:2] == (D, None))
    previous = (i - 1) % len(rows)
    n, label, link = rows[previous]
    rows[previous] = (n, label, (link, rows[i][2]))
    del rows[i]
    return Stage(tuple(rows), stage.mark)


def fuse_mark(stage):
    rows = list(base["rotate"](stage.rows, A))
    assert tuple(row[:2] for row in rows if row[1] is not None)[:2] == ((A, 1), (B, 2))
    assert stage.mark == B
    i = next(i for i, row in enumerate(rows) if row[0] == B)
    assert all(row[:2] == (D, None) for row in rows[1:i])
    segments = tuple(row[2] for row in rows[:i])  # A to B in graph order
    n, label, prev = rows[i-1]
    rows[i-1] = (n, label, (prev, rows[i][2]))
    del rows[i]
    rows[0] = (J, 3, rows[0][2])
    return Stage(tuple(rows), J), segments


def shift(stage):
    assert all(label is not None for _, label, _ in stage.rows)
    names = ref["transport"](stage.active(), 2)
    rows = tuple((*node, old[2]) for node, old in zip(names, stage.rows))
    pos = next(i for i, row in enumerate(stage.rows) if row[0] == stage.mark)
    mark = rows[pos][0]
    return Stage(base["rotate"](rows, mark), mark)


def passive_admission():
    start = Stage(((A, 1, "a"), (D, None, "b"), (B, 2, "y"), (C, 12, "z")), B)
    split = split_c(start)
    early = erase_cut(split)
    merged_early, path1 = fuse_mark(early)
    merged_late, path2 = fuse_mark(split)
    late = erase_cut(merged_late)
    out1, out2 = shift(merged_early), shift(late)
    coarse = ref["named"]((1, 2, 12))
    expected = ref["forward"](coarse, eps)
    def signature(stage):
        return tuple((n, l, leaves(edge)) for n, l, edge in stage.rows)
    trails = ((start, split, early, merged_early, out1), (start, split, merged_late, late, out2))
    checks = {
        "each_mark_is_present": all(any(n == s.mark and l is not None for n, l, _ in s.rows)
                                    for trail in trails for s in trail),
        "early_mark_trace": [s.mark for s in trails[0]] == [B, B, B, J, anchor],
        "late_mark_trace": [s.mark for s in trails[1]] == [B, B, J, J, anchor],
        "cut_lies_on_new_edge_only_in_late_route": merged_late.rows[:2] == ((J, 3, "a"), (D, None, ("b", "y")))
            and all(n != D for n, _, _ in merged_early.rows),
        "archival_interaction": all(ref["equal"](s.active(), ref["interact"](coarse, eps))
                                    for s in (merged_early, merged_late, late)),
        "physical_end_with_directed_edges": all(ref["equal"](s.active(), expected) for s in (out1, out2)),
        "oriented_words_and_mark": signature(out1) == signature(out2) and out1.mark == out2.mark == anchor
            and [w for _, _, w in signature(out1)] == [("a", "b", "y"), ("h",), ("h_inv", "z")],
        "different_segment_schedules": (path1, path2) == ((("a", "b"),), ("a", "b")),
    }
    return checks, trails, (path1, path2)


def active_search():
    coarse = ref["named"]((1, 2, 12))
    final = base["rotate"](ref["forward"](coarse, eps), anchor)
    before_q = ((J, 3), (left(C), 8), (right(C), 4))
    def insert_d(rows, label):
        return (rows[0], (fresh, label), *rows[1:])
    canon = ref["canonical"]
    intermediate_targets = {canon(insert_d(before_q, l)) for l in range(16)}
    shifted_targets = {canon(ref["transport"](insert_d(before_q, l), 2)) for l in range(16)}
    outgoing_targets = {canon(insert_d(final, l)) for l in range(16)}
    counts = dict(coarse=0, before_Q=0, common_Q=0, retained_on_final_edge=0)
    window = {k: [] for k in range(-8, 9)}
    rotation_ok = True
    for label in range(16):
        start = ((A, 1), (fresh, label), (B, 2), (C, 12))
        intermediate = ref["interact"](start, eps)
        end = ref["forward"](start, eps)
        for name, _ in start:
            end_rotated = ref["forward"](base["rotate"](start, name), eps)
            rotation_ok &= ref["equal"](end_rotated, end)
        counts["coarse"] += ref["equal"](end, final)
        counts["before_Q"] += canon(intermediate) in intermediate_targets
        counts["common_Q"] += canon(end) in shifted_targets
        counts["retained_on_final_edge"] += canon(end) in outgoing_targets
        if canon(start) in outgoing_targets:
            window[0].append(label)
        for sign, step in ((-1, ref["backward"]), (1, ref["forward"])):
            state = start
            for k in range(1, 9):
                state = step(state, eps)
                if canon(state) in outgoing_targets:
                    window[sign*k].append(label)
    return {"input_labels": 16, "fine_output_labels_each": 16, "rotations_each": 4,
            "rotation_check": rotation_ok, "one_step_input_matches": counts, "window_input_matches": window,
            "unique_preimage_of_literal_target_is_ABC": ref["equal"](ref["backward"](final, eps), coarse)}


def evaluate(expr, values):
    if isinstance(expr, str):
        return values[expr]
    return mul(evaluate(expr[0], values), evaluate(expr[1], values))


def carry(segments, values, value):
    for segment in reversed(segments):
        value = mul(evaluate(segment, values), value)
    return value


def observed(segments, values, psi, w, q, eta):
    u = carry(segments, values, identity)
    state = carry(segments, values, psi)
    w_out = carry(segments, values, w)
    return u, mul(state, adj(state)), w_out, mul(adj(q), mul(w_out, eta))[0][0]


def numerical(trails, paths):
    x, y, z, h, w = (base[k] for k in ("x", "y", "z", "h", "contact_b"))
    a = y
    v = dict(a=a, b=mul(adj(a), x), y=y, z=z, h=h, h_inv=adj(h))
    def fields(stage, values):
        return tuple(evaluate(expr, values) for _, _, expr in stage.rows)
    first, second = (observed(p, v, e1, w, e1, e1) for p in paths)
    u, p, out_w, m = first
    u2, p2, w2, m2 = second
    distance = base["projector_distance"]
    def changed(k_left, g, k_right):
        return mul(k_left, mul(g, adj(k_right)))
    ka, kd, kb, kc, kr, kp = y, h, z, x, h, w
    gauge_ok = True
    for A0, D0, B0, C0, R0, P0 in [(identity, kd, identity, identity, identity, identity),
                                      (ka, kd, kb, kc, kr, kp)]:
        hv = changed(C0, h, R0)
        vg = dict(a=changed(A0,a,D0), b=changed(D0,v["b"],B0), y=changed(B0,y,C0),
                  z=changed(C0,z,A0), h=hv, h_inv=adj(hv))
        end_frames = (A0, C0, R0)
        for trail, path in zip(trails, paths):
            up, pp, wp, mp = observed(path, vg, mul(B0,e1), changed(B0,w,P0), mul(A0,e1), mul(P0,e1))
            gauge_ok &= (up, pp, wp, mp) == (changed(A0,u,B0), changed(A0,p,A0), changed(A0,out_w,P0), m)
            for i, (g, gp) in enumerate(zip(fields(trail[-1],v), fields(trail[-1],vg))):
                gauge_ok &= gp == changed(end_frames[i], g, end_frames[(i+1) % 3])
    wrong = observed(tuple(reversed(paths[1])), v, e1, w, e1, e1)
    minus = observed(paths[1], v | {"a": mul(base["minus_identity"],a)}, e1, w, e1, e1)
    checks = {"noncommuting_segments": mul(a,v["b"]) != mul(v["b"],a),
              "relative_full_map_identity": mul(adj(u2),u) == identity and u == u2 == x,
              "both_raw_outputs_and_contact_blocks": first == second and m.re != 0 and m.im != 0,
              "both_final_connections": fields(trails[0][-1],v) == fields(trails[1][-1],v),
              "internal_and_external_frames": gauge_ok, "order_control": wrong[0] != u and wrong[1] != p and wrong[3] != m,
              "central_sign_control": minus[1] == p and minus[3] == zero-m}
    output = {"format": "matrix entries are exact [real, imaginary] pairs",
              "relative_U2_dagger_U1": data(mul(adj(u2),u)), "projector_norm": str(distance(p,p2)),
              "delta_m": (m-m2).data(), "routes": [], "defective_second": {}}
    for trial, result in zip(trails,(first,second)):
        ui, pi, wi, mi = result
        output["routes"].append({"U": data(ui), "P": data(pi), "W": data(wi), "m": mi.data(),
                                 "links": [data(g) for g in fields(trial[-1],v)]})
    for name, result in (("reverse",wrong),("minus",minus)):
        output["defective_second"][name] = {"projector_norm": str(distance(p,result[1])), "m": result[3].data()}
    return checks, output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("deep","fast"), default="fast")
    parser.parse_args()
    checks, trails, paths = passive_admission()
    active = active_search()
    report = {"assertions": dict(checks), "passive_stages": [[snapshot(s) for s in t] for t in trails],
              "active_search": active, "active_material_readout": None}
    if all(checks.values()):
        extra, report["material"] = numerical(trails, paths)
        report["assertions"].update(extra)
    report["assertions"]["active_search_controls"] = active["rotation_check"] and active["unique_preimage_of_literal_target_is_ABC"]
    report["assertions"]["no_native_candidate_in_declared_one_step_family"] = not any(active["one_step_input_matches"].values())
    print(json.dumps(report, ensure_ascii=False))
    return all(report["assertions"].values())


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
