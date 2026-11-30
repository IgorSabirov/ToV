"""An exact coarse-to-fine contraction, tested against the native fine dynamics."""
import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
import json
from pathlib import Path
import runpy
import sys

PREVIOUS = Path(__file__).resolve().parents[1] / "EXP-r133-surviving-mark"
sys.path.insert(0, str(PREVIOUS))
import survival
from survival import g, shift_names

prior = runpy.run_path(str(PREVIOUS / "check.py"))
mul, adj, data = (prior[k] for k in ("mul", "adj", "data"))
archive_path = PREVIOUS.parents[1] / "results/RUN-20261130-41ce17206b37/stdout.txt"


@dataclass
class Contracted(survival.Prediction):
    coarse_children: tuple
    representative: tuple


def predict(coarse, tag):
    old = survival.predict(coarse, tag)
    enc = g.encode_output(coarse.graph, coarse.initial_mark, tag)
    p, P = enc.previous, enc.first
    role, children = survival.event(coarse.graph, p)
    if role != "split" or survival.event(enc.graph, P)[0] != "keep":
        return old
    left, right = children
    ordered = g.rotate(coarse.between, left)
    assert ordered[1][0] == right and g.join(left, right) == p
    assert tuple(s for _, s in ordered[:2]) == g.SPLITS[dict(coarse.graph)[p]]
    assert P == g.join(g.left(p), g.left(g.right(p)))
    # The baseline already encoded q's block. Contract only the two rows for p.
    left_P, right_P = old.coarse_to_mid[left], old.coarse_to_mid[right]
    template = g.rotate(old.mid, left_P)
    assert template[1][0] == right_P and g.join(left_P, right_P) == P
    mid = ((P, dict(enc.graph)[P]), *template[2:])
    end = survival.q_formula(mid)
    after = shift_names(mid, end)
    mapping = dict(old.coarse_to_mid)
    mapping[left] = P
    del mapping[right]
    return Contracted(mid, end, old.block, tuple(after[u] for u in old.block),
                      mapping, children, P)


def daughter_fields(coarse_trace, pred, coarse):
    if isinstance(pred, Contracted):
        after = shift_names(coarse_trace.between, coarse_trace.final)
        left, right = (after[u] for u in pred.coarse_children)
        fields = dict(coarse.fields)
        fields[left] = mul(fields[left], fields.pop(right))
        coarse = prior["Output"](fields, coarse.mark, coarse.matter)
    return prior["encoded_fields"](coarse_trace, pred, coarse)


def archive_index(saved):
    """Rehydrate the archived dictionaries. Equal IDs then mean equal exact data."""
    index = prior["Index"]()
    def term(value):
        return tuple(term(item) for item in value) if isinstance(value, list) else value
    for pos, name in enumerate(saved["names"]):
        assert index.name(term(name)) == pos
    gaussian = prior["model"]["Gaussian"]
    for pos, elements in enumerate(saved["matrices"]):
        matrix = tuple(tuple(gaussian(Fraction(re), Fraction(im)) for re, im in row) for row in elements)
        assert data(matrix) == elements and index.matrix(matrix) == pos
    return index


def contraction_evidence(index, co, pred, m):
    matrices = list(index.matrices)
    coarse_fields = dict(m["coarse_fields"])
    fine_fields = dict(m["raw_fine_fields"])
    after = shift_names(co.between, co.final)
    left, right = (after[u] for u in pred.coarse_children)
    a, b = (matrices[coarse_fields[index.name(u)]] for u in (left, right))
    rep = shift_names(pred.mid, pred.end)[pred.representative]
    observed = matrices[fine_fields[index.name(rep)]]
    ab, ba = mul(a,b), mul(b,a)
    k0,k1,k2 = (prior[k] for k in ("y","x","h"))
    transform = prior["first"]["changed"]
    rotated = mul(transform(k0,a,k1), transform(k1,b,k2))
    assert rotated == transform(k0,ab,k2)
    return {"coarse_children":[index.name(u) for u in pred.coarse_children],
            "P":index.name(pred.representative), "P_after_Q":index.name(rep),
            "a":index.matrix(a),"b":index.matrix(b),"ab":index.matrix(ab),"ba":index.matrix(ba),
            "observed":index.matrix(observed),"ab_matches":ab==observed,
            "rotated_ab_matches":rotated==transform(k0,observed,k2),
            "ba_matches":ba==observed,"edge_used_by_probe":rep in pred.path[:-1]}


def run():
    baseline = json.loads(archive_path.read_text())
    first_archive = json.loads(prior["archive"].read_text())
    old_rows = {(tuple(r["pair"]),r["C"],r["t"]):r for r in baseline["rows"]}
    index = archive_index(baseline)
    results, seen = [], set()
    outcomes = Counter()
    for context in first_archive["contexts"]:
        pair, c = tuple(context["pair"]), context["spectator"]
        for tag in context["tags_measured"]:
            ok, marked, co1, fi1, enc = g.admission(pair,c,tag)
            assert ok and marked
            if survival.event(co1.final,co1.mark)[0] != "keep":
                continue
            key = (pair,c,tag)
            assert key not in seen
            seen.add(key)
            archived = old_rows[key]
            # Run an independent native second step on each actual first-step output.
            co,fi,pred,reader,probe_role,failed = survival.admission(
                co1,fi1,enc,tag,predict_graph=predict)
            record = prior["named_row"](index,co,fi,pred,reader,failed)
            neighbor = g.rotate(co.graph, co.initial_mark)[1][0]
            record.update(pair=list(pair),C=c,t=tag,probe_event=probe_role,
                          right_neighbor_event=survival.event(co.graph,neighbor)[0])
            if failed is None:
                record["material"] = prior["material"](
                    index,co1,fi1,co,fi,pred,probe_role,field_encoder=daughter_fields)
            # Compare all archive fields including named graphs, paths, matrices and controls.
            old_positive = archived["first_failed_check"] is None
            regression = (record == archived) if old_positive else None
            assert record["graphs"]["actual_I"] == archived["graphs"]["actual_I"]
            assert record["graphs"]["actual_F"] == archived["graphs"]["actual_F"]
            evidence = None
            if isinstance(pred, Contracted) and record["material"] is not None:
                evidence = contraction_evidence(index,co,pred,record["material"])
            positive = failed is None and all(record["material"]["comparison"].values())
            group = "previously_admitted" if old_positive else "previously_rejected"
            result = "agreement" if positive else ("named_refusal" if failed else "field_or_material_difference")
            outcomes[group+"/"+result] += 1
            record.update(baseline_group=group, baseline_failed_at=archived["first_failed_check"],
                          baseline_reproduced_at_all_recorded_fields=regression,
                          rule="contract_daughters" if isinstance(pred,Contracted) else "unchanged_rule",
                          contraction=evidence,outcome=result)
            results.append(record)
    checks = {"same_22":seen==set(old_rows) and len(results)==22,
              "both_groups_evaluated":sum(r["baseline_group"]=="previously_rejected" for r in results)==3,
              "material_gated":all((r["first_failed_check"] is None)==(r["material"] is not None) for r in results)}
    return {"assertions":checks,"counts":dict(outcomes),"rows":results,"names":list(index.names),
            "matrices":[data(m) for m in index.matrices],"format":baseline["format"]}


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),required=True)
    parser.parse_args()
    report=run()
    print(json.dumps(report,ensure_ascii=False,separators=(",",":")))
    raise SystemExit(0 if all(report["assertions"].values()) else 1)
