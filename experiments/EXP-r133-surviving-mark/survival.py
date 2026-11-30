"""Coarse prediction and independent native two-slice comparison, without fields."""
from dataclasses import dataclass
from pathlib import Path
import sys

FIRST = Path(__file__).resolve().parents[1] / "EXP-r133-two-output-vertices"
sys.path.insert(0, str(FIRST))
import geometry as g

same = g.ref["equal"]
native_i = g.ref["interact"]
native_q = g.ref["transport"]
native_f = g.ref["forward"]


def event(graph, name):
    rows = g.rotate(graph, name)
    (u, s), (prev, t) = rows[0], rows[-1]
    nxt, k = rows[1 % len(rows)]
    if len(rows) > 1 and (t, s) in g.MERGES:
        return "merge_right", (g.join(prev, u),)
    if len(rows) > 1 and (s, k) in g.MERGES:
        return "merge_left", (g.join(u, nxt),)
    if s in g.SPLITS:
        return "split", (g.left(u), g.right(u))
    return "keep", (u,)


def shift_names(mid, end):
    return {a[0]: b[0] for a, b in zip(mid, end, strict=True)}


def native_trace(graph, owner):
    kind, children = event(graph, owner)
    assert kind != "split"  # All selected owners have the old q label e.
    mid = native_i(graph, g.EPS)
    end = native_q(mid, 2)
    assert same(end, native_f(graph, g.EPS))
    mark = children[0]
    return g.Trace(graph, owner, mid, mark, end, shift_names(mid,end)[mark], kind == "merge_right")


def q_formula(mid):
    pairs = zip(mid, mid[1:] + mid[:1])
    return tuple((g.join(g.right(u), g.left(a)), (s & 10) | (t & 5))
                 for (u, s), (a, t) in pairs)


@dataclass
class Prediction:
    mid: tuple
    end: tuple
    block: tuple
    path: tuple
    coarse_to_mid: dict


def predict(coarse, tag):
    """Transform descendants of p and replace q in the actual coarse I output."""
    q = coarse.initial_mark
    enc = g.encode_output(coarse.graph, q, tag)
    p, P, m, qr = enc.previous, enc.first, enc.middle, enc.mark
    labels = dict(enc.graph)
    f, v, e = (labels[name] for name in (P, m, qr))
    assert dict(coarse.graph)[q] == e and coarse.between_mark == q
    if (v, e) in g.MERGES:
        rows = ((g.join(m, qr), g.MERGES[v,e]),)
    elif v in g.SPLITS:
        l, r = g.SPLITS[v]
        rows = ((g.left(m),l), (g.right(m),r), (qr,e))
    else:
        rows = ((m,v), (qr,e))

    role, old = event(coarse.graph, p)
    if role == "split":
        renamed = (g.left(P), g.right(P))
    elif role == "merge_right":
        prev = g.rotate(coarse.graph, p)[-1][0]
        renamed = (g.join(prev, P),)
    else:
        assert role == "keep"
        renamed = (P,)
    mapping = dict(zip(old, renamed, strict=True))
    predicted, external = [], {}
    for u, s in coarse.between:
        if u == q:
            predicted.extend(rows)
        else:
            n = mapping.get(u, u)
            predicted.append((n, f if u == p else s))
            external[u] = n
    mid = tuple(predicted)
    end = q_formula(mid)
    after = shift_names(mid, end)
    block = tuple(n for n, _ in rows)
    return Prediction(mid, end, block, tuple(after[n] for n in block), external)


def signature(graph):
    return {(u, s, graph[(i+1) % len(graph)][0]) for i, (u, s) in enumerate(graph)}


def admission(co1, fi1, enc, tag, *, predict_graph=predict):
    co = native_trace(co1.final, co1.mark)
    fi = native_trace(fi1.final, fi1.mark)
    pred = predict_graph(co, tag)
    assert event(co.graph, co.initial_mark)[0] == "keep"
    assert same(native_q(pred.mid, 2), pred.end)
    for rot in g.rotations(co.graph):
        p = predict_graph(native_trace(rot, co.initial_mark), tag)
        assert same(p.mid, pred.mid) and same(p.end, pred.end) and p.path == pred.path
    for rot in g.rotations(fi.graph):
        other = native_trace(rot, fi.initial_mark)
        assert same(other.final, fi.final) and other.mark == fi.mark
    assert same(g.ref["backward"](fi.final, g.EPS), fi.graph)
    assert same(g.ref["backward"](co.final, g.EPS), co.graph)
    # The first descendant of m inherits its frame on splitting.
    probe_role, probe_children = event(fi.graph, enc.middle)
    reader = shift_names(fi.between, fi.final)[probe_children[0]]
    actual_path = tuple(n for n, _ in g.rotate(fi.final, reader)[:len(pred.path)])
    mid_ok = same(pred.mid, fi.between)
    end_ok = same(pred.end, fi.final)
    assert end_ok == same(g.ref["backward"](pred.end, g.EPS), fi.graph)
    altered = ((pred.end[0][0], pred.end[0][1] ^ 1), *pred.end[1:])
    assert not same(altered, pred.end)
    if end_ok:
        assert not same(altered, fi.final)
    gate = (("I", mid_ok), ("Q", end_ok), ("owner_I", fi.between_mark == pred.block[-1]),
            ("reader_I", probe_children[0] == pred.block[0]), ("owner_Q", fi.mark == pred.path[-1]),
            ("reader_path", reader == pred.path[0] and actual_path == pred.path))
    failed = next((name for name, ok in gate if not ok), None)
    return co, fi, pred, reader, probe_role, failed
