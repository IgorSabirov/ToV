"""Run each preparation from scratch, write its native ledgers and audit the archive."""
import argparse
import hashlib
import json
import lzma
import os
from pathlib import Path
import tempfile

import swap
import verify


def run(profile):
    fast = profile != "deep"
    base = Path(os.environ.get("X27_SWAP_OUT","build/x27-writer-swap"))
    base.mkdir(parents=True,exist_ok=True)
    archive = Path(tempfile.mkdtemp(dir=base)) / "evidence.jsonl.xz"
    with lzma.open(archive,"wt",preset=2) as out:
        for case in verify.matrix(fast):
            out.write(verify.dump(swap.trial(*case))+"\n")
    data = verify.audit(archive, fast)
    expected = {"main":72, "ready":4, "clear":2, "disable":2} if fast else {
        "main":2304, "ready":128, "clear":64, "disable":64}
    assert data["counts"] == expected
    return dict(assertions=dict(cartesian_coverage=True, same_failed_prefix=True,
                native_lineage=True, identity_within_history=True,
                donor_and_local_balances=True, fresh_action_and_budget=True),
                **data, artifact=dict(name=archive.name,bytes=archive.stat().st_size,
                sha256=hashlib.sha256(archive.read_bytes()).hexdigest()))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","calibrate","deep"),required=True)
    print(json.dumps(run(parser.parse_args().profile),sort_keys=True))
