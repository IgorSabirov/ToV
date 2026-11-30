"""Read the certified second outputs; the four formats describe the same state."""
from dataclasses import dataclass
from fractions import Fraction
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiments"
SURV = EXP / "EXP-r133-surviving-mark"
sys.path.insert(0, str(SURV))
import survival as s

old = runpy.run_path(str(SURV / "check.py"))
g, first, model = s.g, old["first"], old["model"]
Matter, mul, adj, e1, h, w, identity = (old[k] for k in ("Matter","mul","adj","e1","h","w","identity"))
RUNS = ("fb8072672b8d","9c4622f965e3","29c09869aea5","a26851e42c0e")


def saved(run):
    return json.loads((ROOT / "results" / ("RUN-20261130-" + run) / "stdout.txt").read_text())


def freeze(item):
    return tuple(map(freeze, item)) if isinstance(item, list) else item


def matrix(raw):
    return tuple(tuple(model["Gaussian"](Fraction(a), Fraction(b)) for a,b in row) for row in raw)


@dataclass
class Input:
    key: tuple
    source: str
    coarse: tuple
    encoded: tuple
    actual: tuple
    coarse_owner: tuple
    owner: tuple
    path: tuple
    coarse_fields: dict
    fine_fields: dict
    coarse_matter: Matter
    fine_matter: Matter
    probes: tuple


def raw_fields(entries):
    return {freeze(n):matrix(a) for n,a in entries}


def indexed(run, doc, row):
    names = [freeze(n) for n in doc["names"]]
    matrices = [matrix(a) for a in doc["matrices"]]
    mat = row["material"].get("left", row["material"])
    def graph(k):
        return tuple((names[i],j) for i,j in row["graphs"][k])
    def fields(k):
        return {names[i]:matrices[j] for i,j in mat[k]}
    def state(k):
        return Matter(*(matrices[mat[k][v]] for v in ("u","psi","w")))
    survivor = run == RUNS[1]
    path = tuple(names[i] for i in row["predicted_path"])
    assert path[0] == names[row["reader_actual"]]
    return Input((*row["pair"],row["C"],row["t"]), run, graph("coarse_F"),graph("predicted_F"),
                 graph("actual_F"),names[row["coarse_marks"][-1]],names[row["fine_marks"][-1]],path,
                 fields("coarse_fields"),fields("raw_fine_fields" if survivor else "raw_fields"),
                 state("coarse_final" if survivor else "coarse_raw"),
                 state("raw_fine_final" if survivor else "fine_raw"),(e1,e1))


def unindexed(run, row):
    mat = row["material"]
    if run == RUNS[0]:
        key = (*row["initial_pair"],row["C"],row["t"])
        named = mat["geometry"]
        co, fi = named["coarse_second"],named["fine_second"]
        prediction, path = freeze(named["encoded_final"]), freeze(named["reader_M_N"])
        coarse, cm = freeze(co["final"]), freeze(co["final_mark"])
        # Invert the second-step field encoder in the same archived standard frame.
        standard = matrix(mat["final_standard"])
        coded = raw_fields(mat["encoded_coarse_final_fields"])
        co_fields = {n:coded[n] for n,_ in coarse if n in coded}
        co_fields[cm] = mul(standard,coded[path[-1]])
        if len(coarse) > 1:
            predecessor = g.rotate(coarse,cm)[-1][0]
            co_fields[predecessor] = coded[g.rotate(prediction,path[0])[-1][0]]
        cu = matrix(mat["coarse_U"])
        cmatter = Matter(cu,mul(cu,e1),mul(cu,w))
        fmatter = Matter(*(matrix(mat["fine_right_raw"][v]) for v in ("U","psi","W")))
        ff = raw_fields(mat["native_fine_final_fields"])
    else:
        key = tuple(row["key"])
        named = row["named"]
        co, fi = named["coarse"], named["fine"]
        prediction = freeze(named["predicted_end"])
        coarse, cm = freeze(co["final"]), freeze(co["final_mark"])
        co_fields = {cm:matrix(mat["H"])}
        ff = {freeze(edge["from"]):matrix(edge["observed"]) for edge in mat["four_edges"]}
        reader, owner = freeze(named["reader"]), freeze(fi["final_mark"])
        ordered = [n for n,_ in g.rotate(prediction,reader)]
        path = tuple(ordered[:ordered.index(owner)+1])
        cmatter, fmatter = (Matter(*(matrix(mat[key][v]) for v in ("u","psi","w")))
                            for key in ("coarse","fine_raw"))
    return Input(key,run,coarse,prediction,freeze(fi["final"]),cm,freeze(fi["final_mark"]),path,
                 co_fields,ff,cmatter,fmatter,tuple(map(matrix,mat["probes"])))


def inputs():
    entries = []
    for source in RUNS:
        doc = saved(source)
        for r in doc["rows"]:
            if r["outcome"] in ("admitted","agreement"):
                entries.append(indexed(source,doc,r) if "names" in doc else unindexed(source,r))
    initial = {(*r["pair"],r["spectator"],t) for r in saved("7c6f1336a05f")["contexts"]
               for t in r["tags_measured"]}
    assert len(initial) == len(entries) == 32 and {v.key for v in entries} == initial
    for v in entries:
        assert s.same(v.encoded,v.actual) and v.path[-1] == v.owner
        assert set(v.coarse_fields) == set(dict(v.coarse)) and set(v.fine_fields) == set(dict(v.actual))
        assert tuple(n for n,_ in g.rotate(v.actual,v.path[0])[:len(v.path)]) == v.path
        assert v.fine_matter.moved(old["path_link"](v.fine_fields,v.path)) == v.coarse_matter
        assert v.probes[0] == v.probes[1]
    return sorted(entries,key=lambda v:v.key)
