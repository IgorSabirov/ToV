"""Join a local JSONL journal and a GitHub sample job log by run, attempt and event."""
import argparse
import json
from pathlib import Path


def join(run, attempt, job, local_path, github_log):
    local = {}
    for line in local_path.read_text().splitlines():
        row = json.loads(line)
        if row["run"] != run or row["attempt"] != attempt:
            raise ValueError("Mixed local attempts")
        key = (row["event"], row["kind"])
        if key in local:
            raise ValueError(f"Duplicate local record {key}")
        local[key] = row
    readings = {}
    metadata = []
    for line in github_log.read_text(encoding="utf-8-sig").splitlines():
        if " TIME03_META {" in line:
            metadata.append(json.loads(line.split(" TIME03_META ", 1)[1]))
        if " TIME03_READ {" in line:
            row = json.loads(line.split(" TIME03_READ ", 1)[1])
            if int(row["run"]) != run or int(row["attempt"]) != attempt or row["event"] in readings:
                raise ValueError("Mixed or repeated remote record")
            readings[row["event"]] = row
    ids = set(range(1, 13))
    if set(readings) != ids or len(metadata) != 1 or set(local) != {(i,k) for i in ids for k in ("send","ack")}:
        raise ValueError("Incomplete journals")
    events = []
    for i in sorted(ids):
        send, ack, b = local[i, "send"], local[i, "ack"], readings[i]
        if ack["cue"] != b["cue"]:
            raise ValueError(f"Marker disagreement at event {i}")
        events.append(dict(event=i, send_ns=send["raw_ns"], github_ns=b["raw_ns"], ack_ns=ack["raw_ns"],
                           cue=b["cue"], github_polls=b["polls"]))
    return dict(run=run,attempt=attempt,github_job=job,github_clock=metadata[0],events=events)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=int)
    p.add_argument("attempt",type=int)
    p.add_argument("job",type=int)
    p.add_argument("local",type=Path)
    p.add_argument("github_log",type=Path)
    args = p.parse_args()
    print(json.dumps(join(args.run,args.attempt,args.job,args.local,args.github_log),indent=2))
