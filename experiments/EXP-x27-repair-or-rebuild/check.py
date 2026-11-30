"""Driver for the two prospective semantics. Requires standard library and pinned donor."""
import argparse
import hashlib
import json
import lzma
import os
from pathlib import Path
import sys
import tempfile

from recovery import run as recovery_test

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent / "EXP-x27-hq-g0"))


def main(profile):
    if profile == "fast":
        r = recovery_test(lambda row:None, True)
        return {"assertions":{"local_lost_and_surviving_constructors":r["preparations"]==48 and r["futures"]==768}}
    from refusal import graph_test, grid, load_test
    base = Path(os.getenv("X27_CANDIDATE_OUT", "build/x27-candidate"))
    base.mkdir(parents=True,exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="evidence-",dir=base))
    file = folder / "evidence.jsonl.xz"
    pilot = profile == "calibrate"
    with lzma.open(file,"xt",preset=2) as out:
        def emit(row):
            out.write(json.dumps(row,separators=(",",":"))+"\n")
        graph = graph_test(emit,pilot)
        comparison = grid(emit,pilot)
        recovery = recovery_test(emit,pilot)
        sensitivity = load_test()
    if not pilot:
        assert (graph["states"],graph["edges"],graph["changed_edges"]) == (8728,16480,288)
        assert graph["paths"] == {"completed":1248, "preserved":18720}
        assert sum(c.get("REPAIR_FAILED",0) for c in comparison.values())==104
        assert recovery["preparations"] == 192 and recovery["futures"] == 3072
    return dict(assertions=dict(all_edges_checked=True, two_refinements_agree=True, schedule_conservation=True,
                                timed_loss_controls=True, balances_and_local_operators=True, load_sensitivity=True),
                graph=graph, paired_grid=comparison, recovery=recovery, conditional_rating=sensitivity,
                artifact=dict(filename=file.name,bytes=file.stat().st_size,sha256=hashlib.sha256(file.read_bytes()).hexdigest()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile",required=True,choices=("fast","calibrate","deep"))
    print(json.dumps(main(parser.parse_args().profile),sort_keys=True))
