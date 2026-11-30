"""Second-step admission. This module performs no SU(2) calculation."""
from dataclasses import dataclass
from pathlib import Path
import sys

FIRST = Path(__file__).resolve().parents[1] / "EXP-r133-two-output-vertices"
sys.path.insert(0, str(FIRST))
import geometry as g


def step(graph):
    return g.ref["forward"](graph, g.EPS)


def same(first, second):
    return g.ref["equal"](first, second)


def replacement(K, j, tag):
    """Recover the children of the coarse merger using only its name and native label."""
    p, q = g.left(K), g.right(K)
    d, e = g.SPLITS[j]
    s = (d & 5) | (e & 10)
    P = g.join(g.left(p), g.left(g.right(p)))
    m = g.join(g.right(g.right(p)), g.left(g.left(q)))
    qr = g.join(g.right(g.left(q)), g.right(q))
    f, v, w = (d & 10) | (tag & 5), (tag & 10) | (s & 5), (s & 10) | (e & 5)
    return (P, f), (g.join(m, qr), g.MERGES[v, w])


@dataclass(frozen=True)
class Local:
    graph: tuple
    middle: tuple
    mark: tuple
    incoming: tuple | None
    first: tuple | None


def from_final(graph, mark, tag):
    """Encode the coarse final rows without evaluating a fine history."""
    right_view = g.rotate(graph, mark)
    (o, eo), (i, di) = right_view[0], right_view[-1]
    K = g.join(g.right(i), g.left(o))
    (P, f), (H, k) = replacement(K, (di & 5) | (eo & 10), tag)
    middle = g.join(g.right(P), g.left(H))
    mid_row = (middle, (f & 10) | (k & 5))
    if len(graph) == 1:
        n = g.join(g.right(H), g.left(P))
        return Local((mid_row, (n,(k & 10) | (f & 5))), middle, n, None, None)
    start = g.join(g.left(i), g.left(P))
    n = g.join(g.right(H), g.right(o))
    rest = g.rotate(graph,i)[2:]
    rows = ((start,(di & 10) | (f & 5)),mid_row,(n,(k & 10) | (eo & 5)),*rest)
    return Local(rows,middle,n,i,start)


def unchanged_vertex(graph, name):
    rows = g.rotate(graph, name)
    s = rows[0][1]
    return (s not in g.SPLITS and (s,rows[1][1]) not in g.MERGES
            and (rows[-1][1],s) not in g.MERGES)


def old_baseline(coarse_final, fine_final, fine_first):
    count = hits = names = 0
    if len(coarse_final) >= 2:
        for anchor, _ in coarse_final:
            for t in range(16):
                candidate = g.encode_output(coarse_final,anchor,t).graph
                ok = same(candidate, fine_final)
                if ok != same(g.ref["backward"](candidate,g.EPS), fine_first):
                    raise ValueError("Old-code inverse disagreement")
                count += 1
                hits += ok
                names += same(tuple((n,0) for n,_ in candidate),tuple((n,0) for n,_ in fine_final))
    return {"defined":len(coarse_final)>=2,"candidates":count,"hits":hits,"names_only_hits":names}


def inspect(pair, c, tag):
    graph_ok, mark_ok, co1, fi1, target1 = g.admission(pair,c,tag)
    assert graph_ok and mark_ok
    coarse, fine = co1.final, fi1.final
    gc, gf = step(coarse), step(fine)
    assert all(same(step(rot),expected) for graph,expected in ((coarse,gc),(fine,gf)) for rot in g.rotations(graph))
    pview = g.rotate(coarse,target1.previous)
    fview = g.rotate(fine,target1.first)
    d,e = pview[0][1],pview[1][1]
    f,v,w = (row[1] for row in fview[:3])
    flags = {"coarse_right_merge": (d,e) in g.MERGES, "fine_right_merge": (v,w) in g.MERGES,
             "P_survives":unchanged_vertex(fine,target1.first)}
    row = {"initial_pair":pair,"C":c,"t":tag,"coarse_labels_pq":[d,e],"fine_labels_Pmq":[f,v,w],
           "local_conditions":flags,"second_lengths":[len(gc),len(gf)],"material":None}
    old = old_baseline(gc,gf,fine)
    for key, passed in flags.items():
        if not passed:
            row["outcome"] = key + "_absent"
            return row, old, None

    co2, fi2 = g.follow(coarse,co1.mark),g.follow(fine,fi1.mark)
    assert co2.consumed_on_right and fi2.consumed_on_right
    mid = g.rotate(co2.between,co2.between_mark)
    pair_rows = replacement(*mid[0],tag)
    proposed_mid = (*pair_rows,*mid[1:])
    local = from_final(gc,co2.mark,tag)
    checks = {
        "intermediate":same(proposed_mid,fi2.between),
        "Q_reference":same(g.ref["transport"](proposed_mid,2),local.graph),
        "final":same(local.graph,gf),
        "native_mark":fi2.between_mark==pair_rows[1][0] and fi2.mark==local.mark
            and g.rotate(gf,fi2.mark)[-1][0]==local.middle,
        "backward":same(g.ref["backward"](local.graph,g.EPS),fine),
        "cyclic_local_rule":all(from_final(rot,co2.mark,tag)==local for rot in g.rotations(gc))
    }
    row["named_checks"] = checks
    if not all(checks.values()):
        row["outcome"]="named_or_mark_mismatch"
        return row,old,None
    row["outcome"]="admitted"
    return row,old,(co1,fi1,target1,co2,fi2,local,pair_rows,proposed_mid)
