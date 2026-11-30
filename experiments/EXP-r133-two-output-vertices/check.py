"""Apply the published protocol, with a named-graph gate before material computation."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import runpy

import geometry as g

previous = runpy.run_path(str(Path(__file__).resolve().parents[1] / "EXP-r133-marked-spinor/check.py"))
mul, adj, data = (previous[k] for k in ("mul", "adj", "matrix_data"))
identity, e1, zero = previous["identity"], previous["e1"], previous["Gaussian"]()


@dataclass(frozen=True)
class Matter:
    u: tuple
    psi: tuple
    w: tuple

    def moved(self, link):
        return Matter(mul(link, self.u), mul(link, self.psi), mul(link, self.w))


@dataclass(frozen=True)
class Output:
    fields: dict
    mark: tuple
    matter: Matter


def field_step(trace, incoming, split_link, matter, *, marked_daughter=None):
    """Carry links and matter through I,Q, with an explicit owner on a marked split."""
    rows = trace.graph
    fields = {}
    mark = trace.initial_mark
    for i, (u, s) in enumerate(rows):
        v, t = rows[(i+1) % len(rows)]
        prev_label = rows[i-1][1]
        if (prev_label, s) in g.MERGES:
            continue  # consumed together with its left neighbour
        if (s, t) in g.MERGES:
            dest = g.join(u, v)
            fields[dest] = mul(incoming[u], incoming[v])
            if mark == v:
                matter = matter.moved(incoming[u])
                mark = dest
            elif mark == u:
                # The merged vertex inherits the left participant's frame.
                mark = dest
        elif s in g.SPLITS:
            fields[g.left(u)] = split_link
            fields[g.right(u)] = mul(adj(split_link), incoming[u])
            if mark == u:
                if marked_daughter == "left":
                    mark = g.left(u)
                elif marked_daughter == "right":
                    mark = g.right(u)
                    matter = matter.moved(adj(split_link))
                else:
                    raise ValueError("Marked split requires a declared daughter")
        else:
            fields[u] = incoming[u]
    if mark != trace.between_mark or set(fields) != {name for name, _ in trace.between}:
        raise ValueError("Field rewrite differs from named interaction")
    targets = {row[0]: shifted[0] for row, shifted in zip(trace.between, trace.final)}
    return Output({targets[u]: link for u, link in fields.items()}, targets[mark], matter)


def standardize(actual, target, standard):
    # Only the right-hand frame changes; the adjacent outgoing and incoming links both change.
    bridge = actual.fields[target.middle]
    frame = mul(adj(standard), bridge)
    fields = dict(actual.fields)
    fields[target.middle] = mul(bridge, adj(frame))
    fields[target.mark] = mul(frame, fields[target.mark])
    return Output(fields, actual.mark, actual.matter.moved(frame)), frame


def read(matter, probe, port):
    projector = mul(matter.psi, adj(matter.psi))
    amplitude = mul(adj(probe), mul(matter.w, port))[0][0]
    return projector, amplitude


def changed(k, link, h):
    return mul(k, mul(link, adj(h)))


def frames(rotated):
    if not rotated:
        return (identity,) * 7
    return tuple(previous[k] for k in ("y", "z", "x", "h", "contact_b", "x", "y"))


def compare(coarse_trace, fine_trace, target, rotated):
    a0, b0, c0, r_input, r_output, r_c, port0 = frames(rotated)
    x = changed(a0, previous["x"], b0)
    y = changed(b0, previous["y"], c0)
    z = changed(c0, previous["z"], a0)
    h = changed(c0, previous["h"], r_c)
    a = changed(b0, previous["y"], r_input)
    standard = changed(a0, previous["z"], r_output)
    start = Matter(identity, mul(b0,e1), changed(b0,previous["contact_b"],port0))
    probe, port = mul(a0,e1), mul(port0,e1)

    coarse = field_step(coarse_trace, {g.A:x, g.B:y, g.C:z}, h, start)
    fine_input = {g.A:x, g.left(g.B):a, g.right(g.B):mul(adj(a),y), g.C:z}
    actual = field_step(fine_trace, fine_input, h, start.moved(adj(a)))
    if actual.mark != target.mark:
        raise ValueError("Unadmitted carrier reached the matrix comparison")

    # Encode the post-Q state by a local replacement of the coarse p,q field data.
    encoded_fields = dict(coarse.fields)
    outer_in = encoded_fields.pop(target.previous)
    outer_out = encoded_fields.pop(coarse.mark)
    encoded_fields.update({target.first:outer_in, target.middle:standard, target.mark:mul(adj(standard),outer_out)})
    encoded = Output(encoded_fields, target.mark, coarse.matter.moved(adj(standard)))
    aligned, frame = standardize(actual, target, standard)

    # A physical probe in the middle frame can read the spinor directly across the actual link.
    actual_logical = actual.matter.moved(actual.fields[target.middle])
    expected_logical = encoded.matter.moved(encoded.fields[target.middle])
    p1, m1 = read(actual_logical, probe, port)
    p2, m2 = read(expected_logical, probe, port)
    gap = previous["projector_distance"](p1,p2)
    relative = mul(adj(expected_logical.u), actual_logical.u)
    checks = {"same_named_fields_in_standard_frame": aligned.fields == encoded.fields,
              "full_right_carrier_map_spinor_contact": aligned == encoded,
              "logical_map": actual_logical.u == expected_logical.u == x and relative == identity,
              "projector_and_amplitude": gap == 0 and m1 == m2 and m1.re != 0 and m1.im != 0,
              "independent_frames_match_original_observables": (p1,m1) == (changed(a0,mul(mul(previous["x"],e1),adj(mul(previous["x"],e1))),a0),
                    mul(adj(e1),mul(mul(previous["x"],previous["contact_b"]),e1))[0][0])}
    def field_list(fields):
        return [[name, data(fields[name])] for name, _ in target.graph]
    info = {"logical_U_actual":data(actual_logical.u), "logical_U_encoded":data(expected_logical.u),
            "relative_U_encoded_dagger_actual":data(relative), "projectors":[data(p1),data(p2)],
            "projector_distance":str(gap), "m_actual":m1.data(), "m_encoded":m2.data(),
            "field_actual_raw":field_list(actual.fields), "field_encoded":field_list(encoded.fields),
            "field_actual_standardized":field_list(aligned.fields), "frame_change_right":data(frame),
            "U_at_right_raw":data(actual.matter.u), "U_at_right_encoded":data(encoded.matter.u),
            "U_at_right_after_frame_change":data(aligned.matter.u),
            "W_logical_actual":data(actual_logical.w), "W_logical_encoded":data(expected_logical.w)}
    return checks, info, (actual.matter, actual_logical, probe, port)


def defects(states):
    raw, logical, probe, port = states
    p, m = read(logical, probe, port)
    wrong = {"omit_output_bridge": raw, "central_sign_in_material_route":logical.moved(previous["minus_identity"])}
    controls = {}
    for k, value in wrong.items():
        proj, amp = read(value, probe, port)
        controls[k] = {"projector_distance":str(previous["projector_distance"](p,proj)), "m":amp.data()}
    detected = (controls["omit_output_bridge"]["projector_distance"] != "0"
                and controls["omit_output_bridge"]["m"] != m.data()
                and controls["central_sign_in_material_route"] == {"projector_distance":"0", "m":(zero-m).data()})
    return detected, controls


def trace_data(trace):
    return {"start":trace.graph, "start_mark":trace.initial_mark, "interact":trace.between,
            "interact_mark":trace.between_mark, "final":trace.final, "final_mark":trace.mark}


def run():
    single = g.one_vertex_control()
    checks = {"previous_single_site_control": single["I"] == dict(inputs=512,targets=768,forward=4,backward=4)
               and single["F"] == dict(inputs=512,targets=768,forward=0,backward=0)}
    rows = []
    material_checks = {}
    main = None
    total_graph = total_matter = 0
    for pair in g.MERGES:
        for c in range(16):
            ok_graph, ok_matter, rejected_mark = [], [], []
            for t in range(16):
                graph_ok, mark_ok, coarse, actual, target = g.admission(pair, c, t)
                if not graph_ok:
                    continue
                ok_graph.append(t)
                if not mark_ok:
                    rejected_mark.append(t)
                    continue
                ok_matter.append(t)
                for rotated in (False,True):
                    results, info, states = compare(coarse, actual, target, rotated)
                    for k, passed in results.items():
                        material_checks[k] = material_checks.get(k,True) and passed
                    if (pair, c, t, rotated) == ((1,2),12,1,False):
                        detected, controls = defects(states)
                        checks["negative_controls"] = detected
                        main = {"coarse":trace_data(coarse), "fine":trace_data(actual), "encoded_end":target.graph,
                                "reading_pair":[target.middle,target.mark], "numerics":info, "controls":controls}
            total_graph += len(ok_graph)
            total_matter += len(ok_matter)
            rows.append({"pair":pair,"spectator":c,"tags_named":ok_graph,"tags_measured":ok_matter,
                         "tags_with_graph_but_wrong_mark":rejected_mark})
    checks["registered_main_preparation_admitted"] = main is not None
    checks.update(material_checks)
    return {"assertions":checks, "one_vertex_baseline":single, "configurations":len(rows)*16,
            "named_pass":total_graph,"matter_admitted":total_matter,"untested_material_rows":len(rows)*16-total_matter,
            "contexts":rows,"main":main, "format":"Each matrix entry is [Re,Im] as exact rational strings. A,B,C are atom indices 0,1,2."}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","deep"), default="fast")
    p.parse_args()
    report = run()
    print(json.dumps(report,ensure_ascii=False))
    raise SystemExit(0 if all(report["assertions"].values()) else 1)
