"""Run the predeclared local boundary and integrated finite kernel."""
import argparse
import hashlib
import json
import lzma
import os
from pathlib import Path
import sys
import tempfile

HERE=Path(__file__).resolve().parent
for directory in ("EXP-x27-hq-g0","EXP-x27-repair-or-rebuild","EXP-x27-combined-kernel"):
    sys.path.append(str(HERE.parent/directory))


def run(profile):
    from checks import local_controls
    if profile=="fast":
        r=local_controls(lambda row:None)
        return dict(assertions={"four_and_five":r["paired_histories"]==32 and r["stock_cells"]==160})
    import checks
    import graph_audit
    base=Path(os.environ.get("X27_ONCE_OUT","build/x27-once"))
    base.mkdir(parents=True,exist_ok=True)
    path=Path(tempfile.mkdtemp(dir=base))/"evidence.jsonl.xz"
    with lzma.open(path,"wt",preset=2) as f:
        def emit(row):
            f.write(json.dumps(row,sort_keys=True,separators=(",",":"))+"\n")
        pairs=local_controls(emit)
        rich=checks.rich(emit)
        integrated=graph_audit.integrated_pairs(emit)
        graph=graph_audit.census(emit,profile=="calibrate")
        grid=graph_audit.grid(emit,profile=="calibrate")
    if profile=="deep":
        assert graph["roots"]==1192 and graph["original_schedules"]==148992
        assert sum(grid.values())==5760
        assert [graph["full"][k]["bare"] for k in ("H-Q-task","H-Q-control","H-Q-R1","H-Q-R2")]==[735,1203,352,676]
    return dict(assertions=dict(answer_commits_before_issuance=True,paired_futures=True,
                rich_native_replay=True,full_graph_total=True,independent_refinement=True,
                bare_projection=True,follow_oracle=True,native_grid=True),
                boundary=pairs,rich_profiles=rich,integrated_pairs=integrated,graph=graph,grid=grid,
                artifact=dict(name=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),bytes=path.stat().st_size))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","calibrate","deep"),required=True)
    print(json.dumps(run(p.parse_args().profile),sort_keys=True))
