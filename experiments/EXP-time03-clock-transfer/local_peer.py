"""Register the local half of TIME-03 during a fresh Actions run or rerun.

Usage: python3 local_peer.py RUN_ID LOCAL.jsonl
Requires gh authenticated to IgorSabirov/ToV with permission to create Git blobs.
"""
import json
from pathlib import Path
import subprocess
import sys
import time


REPO = "repos/IgorSabirov/ToV"
RAW = time.CLOCK_MONOTONIC_RAW


def api(path, body=None):
    args = ["gh", "api", f"{REPO}/{path}"]
    if body is not None:
        args += ["--method", "POST", "--input", "-"]
    result = subprocess.run(args, input=json.dumps(body) if body is not None else None,
                            text=True, capture_output=True, check=True, timeout=30)
    return json.loads(result.stdout)


def collect(run, path):
    info = api(f"actions/runs/{run}")
    if info["name"] != "TIME-03 two-VM pilot" or info["status"] == "completed":
        raise ValueError("Select an active TIME-03 pilot run")
    attempt = info["run_attempt"]
    jobs_url = f"actions/runs/{run}/attempts/{attempt}/jobs"
    deadline = time.monotonic() + 120
    while time.monotonic() < deadline:
        jobs = api(jobs_url)["jobs"]
        job = next((j for j in jobs if j["name"] == "sample" and j["status"] == "in_progress"), None)
        if job:
            break
        time.sleep(1)
    else:
        raise TimeoutError("No running sample job")
    job_id = job["id"]
    with path.open("x") as journal:
        def stamp(i, kind, cue="-"):
            ns = time.clock_gettime_ns(RAW)
            row = dict(run=run, attempt=attempt, event=i, kind=kind, cue=cue, raw_ns=ns)
            print(json.dumps(row), file=journal, flush=True)
            return ns

        previous_ack = None
        for i in range(1, 13):
            if previous_ack is not None:
                while (remaining := previous_ack + 8_100_000_000 - time.clock_gettime_ns(RAW)) > 0:
                    time.sleep(remaining / 1e9)
            payload = f"ToV TIME-03 VM pilot v1 {run} {attempt} {i:02d}\n"
            stamp(i, "send")
            sha = api("git/blobs", {"content": payload, "encoding": "utf-8"})["sha"]
            deadline = time.monotonic() + 100
            while time.monotonic() < deadline:
                steps = api(f"actions/jobs/{job_id}")["steps"]
                step = next((s for s in steps if s["name"] == f"TIME03 event {i:02d}"), None)
                if step and step["status"] == "completed":
                    if step["conclusion"] != "success":
                        raise RuntimeError(f"Event {i} ended with {step['conclusion']}")
                    previous_ack = stamp(i, "ack", sha)
                    break
                time.sleep(1)
            else:
                raise TimeoutError(f"No acknowledgment for event {i}")


if __name__ == "__main__":
    collect(int(sys.argv[1]), Path(sys.argv[2]))
