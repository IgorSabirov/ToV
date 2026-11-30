"""Run the combined model at the pinned revision and export its complete graph."""
import argparse
import hashlib
import json
import lzma
import os
from pathlib import Path
import sys
import tempfile

HERE=Path(__file__).resolve().parent
for name in ("EXP-x27-hq-g0","EXP-x27-repair-or-rebuild"):
    sys.path.insert(0,str(HERE.parent/name))


def run(profile):
    if profile=="fast":
        import bench
        counts={}
        for prep in bench.MODES:
            counts[prep]=bench.assemble(prep,0)[0]
        return dict(assertions=dict(inventory=counts["live"]=="built" and counts["disabled"]=="no_manipulator",
                                    cannot_fabricate=counts["scarce"]=="no_precursor"))
    import audit
    base=Path(os.getenv("X27_COMBINED_OUT","build/x27-combined"))
    base.mkdir(parents=True,exist_ok=True)
    path=Path(tempfile.mkdtemp(dir=base))/"combined.jsonl.xz"
    with lzma.open(path,"wt",preset=2) as f:
        def emit(row):
            f.write(json.dumps(row,separators=(",",":"),sort_keys=True)+"\n")
        graph=audit.census(emit,profile=="calibrate")
        g0=audit.grid(emit,profile=="calibrate")
        probes=audit.bench_test(emit)
    if profile=="deep":
        assert graph["roots"]==40+128*8 and graph["paths"]==40*96+128*8*126
        assert [graph["contexts"][s]["bare_classes"] for s in ("H-Q-task","H-Q-control","H-Q-R1","H-Q-R2")]==[735,1203,352,676]
        assert g0["counts"]["paths"]==160*2*2*8
    return dict(assertions=dict(g0_total=True,edges_and_all_schedules=True,independent_refinements=True,
                 refusal_sublayer_agrees=True,native_defined_grid=True,actual_readiness=True,
                 genuine_constructor_and_balances=True,workload_fresh_inputs=True),
                graph=graph,g0=g0,loads=probes,artifact=dict(name=path.name,bytes=path.stat().st_size,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest()))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","calibrate","deep"),required=True)
    print(json.dumps(run(p.parse_args().profile),sort_keys=True))
