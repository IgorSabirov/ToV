"""Capture a verified cue on the runner and prepare the immutable receipt."""
import base64
import http.client
import json
import os
from pathlib import Path
import sys
import time

from common import blob_id, payload, prefix


def wait_for(run, attempt, events):
    auth = {"Authorization": "Bearer " + os.environ["GH_TOKEN"],
            "User-Agent": "ToV-TIME03-receipts", "Cache-Control": "no-cache"}
    repo = os.environ["GITHUB_REPOSITORY"]
    cues = [(event, payload(run, attempt, event)) for event in events]
    conn = http.client.HTTPSConnection("api.github.com", timeout=5)
    deadline = time.monotonic() + 150
    polls = 0
    try:
        while time.monotonic() < deadline:
            for event, text in cues:
                sha = blob_id(text)
                polls += 1
                try:
                    conn.request("GET", f"/repos/{repo}/git/blobs/{sha}?probe={polls}", headers=auth)
                    response = conn.getresponse()
                    body = response.read()
                except (OSError, http.client.HTTPException):
                    conn.close()
                    continue
                if response.status == 200:
                    data = json.loads(body)
                    if data["sha"] != sha or base64.b64decode(data["content"]) != text.encode():
                        raise ValueError("The returned Git blob does not match the cue")
                    reading = time.clock_gettime_ns(time.CLOCK_MONOTONIC_RAW)
                    return dict(run=run, attempt=attempt, event=event, cue=sha, github_ns=reading, polls=polls)
                if response.status != 404 and not 500 <= response.status <= 599:
                    raise RuntimeError(f"GitHub returned HTTP {response.status}")
            time.sleep(0.20)
    finally:
        conn.close()
    raise TimeoutError(f"Missing cue from {events}")


def output(name, value):
    with open(os.environ["GITHUB_OUTPUT"], "a") as handle:
        print(f"{name}={value}", file=handle)


if __name__ == "__main__":
    run = int(os.environ["GITHUB_RUN_ID"])
    attempt = int(os.environ["GITHUB_RUN_ATTEMPT"])
    event = sys.argv[1]
    if event == "gate":
        decision = wait_for(run, attempt, ["STOP", "GO"])["event"]
        output("decision", decision)
        print("TIME03_GATE " + decision)
    else:
        if event == "READY":
            f = Path("/sys/devices/system/clocksource/clocksource0/current_clocksource")
            row = dict(run=run, attempt=attempt, clock="CLOCK_MONOTONIC_RAW",
                       clocksource=f.read_text().strip() if f.exists() else None,
                       resolution_s=time.clock_getres(time.CLOCK_MONOTONIC_RAW))
            name = f"time03r-{run}-{attempt}-READY"
        else:
            row = wait_for(run, attempt, [event])
            name = prefix(run, attempt, event, row["cue"]) + str(row["github_ns"])
        path = Path(os.environ["RUNNER_TEMP"]) / f"time03-{event}.json"
        path.write_text(json.dumps(row) + "\n")
        print("TIME03_RECEIPT " + json.dumps(row))
        output("name", name)
        output("path", path)
