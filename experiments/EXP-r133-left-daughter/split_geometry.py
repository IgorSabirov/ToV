"""Predict a coded split from the coarse transition and compare the native fine step."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys

PREVIOUS = Path(__file__).resolve().parents[1] / "EXP-r133-surviving-mark"
sys.path.insert(0, str(PREVIOUS))
import survival as s
from survival import g, shift_names


def trace(graph, parent):
    mid = s.native_i(graph, g.EPS)
    end = s.native_q(mid, 2)
    left, right = g.left(parent), g.right(parent)
    rows = g.rotate(mid, left)
    assert rows[1][0] == right
    assert (rows[0][1], rows[1][1]) == g.SPLITS[dict(graph)[parent]]
    assert s.same(end, s.native_f(graph, g.EPS))
    assert s.same(g.ref["backward"](end, g.EPS), graph)
    return g.Trace(graph, parent, mid, left, end, shift_names(mid,end)[left], False)


def right_trace(tr):
    right = g.right(tr.initial_mark)
    return replace(tr, between_mark=right, mark=shift_names(tr.between,tr.final)[right])


@dataclass
class Prediction:
    mid: tuple
    end: tuple
    path: tuple
    daughters: tuple
    reader_mid: tuple
    external: dict


def predict(co, tag):
    q = co.initial_mark
    enc = g.encode_output(co.graph, q, tag)
    p, P, m, qr = enc.previous, enc.first, enc.middle, enc.mark
    labels = dict(enc.graph)
    f, v, e = (labels[n] for n in (P,m,qr))
    assert dict(co.graph)[q] == e
    if v in g.SPLITS:
        prefix = tuple(zip((g.left(m),g.right(m)),g.SPLITS[v],strict=True))
    else:
        prefix = ((m,v),)
    left, right = g.left(qr), g.right(qr)
    daughter_rows = tuple(zip((left,right),g.SPLITS[e],strict=True))
    body = list(prefix + daughter_rows)
    old = g.rotate(co.between, g.left(q))
    assert old[1][0] == g.right(q)
    p_role, p_children = s.event(co.graph,p)
    if p_role == "split":
        successors = dict(zip(p_children,zip((g.left(P),g.right(P)),g.SPLITS[f],strict=True),strict=True))
    else:
        assert p_role == "keep"
        successors = {p:(P,f)}
    external = {}
    for u, val in old[2:]:
        node, lab = successors.get(u,(u,val))
        external[u] = node
        body.append((node,lab))
    mid = tuple(body)
    end = s.q_formula(mid)
    move = shift_names(mid,end)
    path = tuple(move[n] for n,_ in prefix) + (move[left],)
    return Prediction(mid,end,path,(move[left],move[right]),prefix[0][0],external)


def admit(co1, fi1, enc, tag):
    co = trace(co1.final,co1.mark)
    fi = trace(fi1.final,fi1.mark)
    pred = predict(co,tag)
    for rot in g.rotations(co.graph):
        other = predict(trace(rot,co.initial_mark),tag)
        assert s.same(pred.mid,other.mid) and s.same(pred.end,other.end)
        assert pred.path == other.path and pred.daughters == other.daughters
    for rot in g.rotations(fi.graph):
        other = trace(rot,fi.initial_mark)
        assert s.same(other.final,fi.final) and other.mark == fi.mark
    probe_role, descendants = s.event(fi.graph, enc.middle)
    assert probe_role in ("keep","split")
    reader_mid = descendants[0]
    move = shift_names(fi.between,fi.final)
    reader = move[reader_mid]
    view = g.rotate(fi.final,reader)
    path = tuple(n for n,_ in view[:len(pred.path)])
    daughters = (fi.mark, move[g.right(fi.initial_mark)])
    ok_end = s.same(pred.end,fi.final)
    assert ok_end == s.same(g.ref["backward"](pred.end,g.EPS), fi.graph)
    checks = (("I",s.same(pred.mid,fi.between)),("Q",ok_end),
              ("daughters_I",fi.between_mark==g.left(enc.mark) and
               g.rotate(pred.mid,g.left(enc.mark))[1][0]==g.right(fi.initial_mark)),
              ("reader_I",pred.reader_mid==reader_mid),("daughters_Q",pred.daughters==daughters),
              ("reader_and_path",pred.path==path and path[-1]==fi.mark))
    return co,fi,pred,reader,next((label for label,ok in checks if not ok),None)
