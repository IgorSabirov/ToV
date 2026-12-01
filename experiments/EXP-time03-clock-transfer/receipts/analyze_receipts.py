"""Validate both journals and apply the preregistered engineering and scientific gates."""
import argparse
import json
from pathlib import Path
import statistics
import sys

from common import blob_id, payload, receipt
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analyze import summarize


def analyze(local, remote, gate):
    if len(local) < 2 or local[0]["kind"] != "ready" or not remote:
        raise ValueError("Missing readiness information")
    run, attempt = local[0]["run"], local[0]["attempt"]
    if any((r["run"],r["attempt"]) != (run,attempt) for r in local+remote):
        raise ValueError("Mixed run or attempt")
    if remote[0].get("clock") != "CLOCK_MONOTONIC_RAW" or local[0].get("clock") != "CLOCK_MONOTONIC_RAW":
        raise ValueError("Clock identity missing")
    eng = [f"E{i:02d}" for i in range(1,6)]
    main = [f"M{i:02d}" for i in range(1,13)] if gate=="GO" else []
    if gate not in ("STOP", "GO") or [r["event"] for r in remote[1:]] != eng + main:
        raise ValueError("Incomplete or out-of-order runner journal")
    pattern = ["ready"] + ["send","ack"]*5 + ["gate"] + ["send","ack"]*len(main)
    if [r["kind"] for r in local] != pattern:
        raise ValueError("Incomplete or out-of-order local journal")
    data = [r for r in local if r["kind"] in ("send","ack")]
    joined = []
    for n,(event,send,ack,b) in enumerate(zip(eng+main,data[::2],data[1::2],remote[1:])):
        cue = blob_id(payload(run,attempt,event))
        if any(r["event"] != event or r["cue"] != cue for r in (send,ack,b)):
            raise ValueError("Cue mismatch")
        item=receipt([dict(id=ack["artifact_id"],name=ack["name"])],run,attempt,event,cue)
        if not item or item["github_ns"] != b["github_ns"] or b["github_ns"] != ack["github_ns"]:
            raise ValueError("Artifact does not match the runner log")
        if ack["raw_ns"] < send["raw_ns"] or (n and (send["raw_ns"] <= joined[-1]["ack_ns"] or b["github_ns"] <= joined[-1]["github_ns"])):
            raise ValueError("Nonmonotonic events")
        joined.append(dict(event=event,cue=cue,send_ns=send["raw_ns"],ack_ns=ack["raw_ns"],
                           github_ns=b["github_ns"],artifact_id=item["artifact_id"],github_polls=b["polls"]))
    if len({r["artifact_id"] for r in joined}) != len(joined):
        raise ValueError("Reused artifact")
    widths=[r["ack_ns"]-r["send_ns"] for r in joined[:5]]
    inferred="GO" if max(widths)<=2_000_000_000 else "STOP"
    decision=local[11]
    if gate!=inferred or decision["decision"]!=gate or widths!=decision["widths_ns"]:
        raise ValueError("Engineering gate mismatch")
    count=sum(w<=2_000_000_000 for w in widths)
    result=dict(run=run,attempt=attempt,engineering="PASS" if gate=="GO" else "FAIL",
                main="NOT_RUN",within_limit=count,widths_ns=widths,median_s=statistics.median(widths)/1e9,
                events=joined)
    if main:
        series=[dict(row,event=int(row["event"][1:])) for row in joined[5:]]
        result["scientific"]=summarize(dict(run=run,attempt=attempt,events=series))
        result["main"]=result["scientific"]["result"]
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("journal",type=Path)
    bundle=json.loads(p.parse_args().journal.read_text())
    print(json.dumps(analyze(bundle["local"],bundle["runner"],bundle["runner_gate"]),indent=2,allow_nan=False))
