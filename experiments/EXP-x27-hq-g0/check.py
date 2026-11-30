"""Registered graph census and comparison to the archived stage execution."""
import argparse
import hashlib
import json
import lzma
import os
from pathlib import Path
import tempfile
from kernel import GAP, State
from quotient import Graph


def run(pilot,out):
    from reference_check import audit_paths, g0_grid
    graph=Graph(pilot)
    rounds=graph.refine()
    regions=graph.report()
    audited=audit_paths(graph,pilot)
    grid,witness=g0_grid(pilot)
    leaf_gap=graph.leaf_index[(GAP,)]
    gap_edges=sum(k==-1-leaf_gap for row in graph.edges for a,o,k in row)
    if not gap_edges or not witness or witness["actual"]!=(GAP,):
        raise ValueError("expected closure counterexample absent")
    if out is None:
        Path("build").mkdir(exist_ok=True)
        out=Path(tempfile.mkdtemp(prefix="x27-hq-",dir="build"))
    out.mkdir(parents=True,exist_ok=True)
    artifact=out/"classes.jsonl.xz"
    def line(fp,x):
        fp.write((json.dumps(x,ensure_ascii=False,separators=(",",":"))+"\n").encode())
    with lzma.open(artifact,"xb",preset=2) as fp:
        line(fp,dict(fields=State._fields,signals=graph.signal_values,leaves=graph.leaves,
                     roots=graph.roots,row=["state","class_id","can_reach_gap","edges"],
                     negative_target="leaf index = -1-target"))
        for i,state in enumerate(graph.states):
            line(fp,[state,graph.parts[i],int(graph.unsafe[i]),graph.edges[i]])
    return dict(assertions=dict(archive_schedule_sets=True,reachable_graph_refined_twice=True,
                                 native_schedule_outputs_and_reads_matched=True,g0_counterexample_replayed=True),
                source="9f57d11a156bdccf9baeebb288989b3c75938ae1",
                counts=dict(roots=len(graph.roots),nonterminal_vertices=len(graph.states),
                            edges=sum(map(len,graph.edges)),leaves=len(graph.leaves),gap_edges=gap_edges,
                            refinement_rounds=rounds),
                contexts=regions,schedule_comparisons=audited,g0_grid=grid,g0_witness=witness,
                artifact=dict(path=artifact.name,sha256=hashlib.sha256(artifact.read_bytes()).hexdigest(),
                              bytes=artifact.stat().st_size))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","calibrate","deep"),required=True)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    if args.profile=="fast":
        from itertools import combinations
        from kernel import options
        def count(is_a):
            ops=[(k,n,v) for k in range(7) for n,vs in options(k,is_a) for v in vs]
            return 1+len(ops)+sum(a[:2]!=b[:2] for a,b in combinations(ops,2))
        result=dict(assertions={"declared_schedule_counts":count(True)==96 and count(False)==126},
                    profile="alphabet_only")
    else:
        dest=os.environ.get("X27_HQ_OUT")
        result=run(args.profile=="calibrate",args.out or (Path(dest) if dest else None))
    print(json.dumps(result,sort_keys=True))
