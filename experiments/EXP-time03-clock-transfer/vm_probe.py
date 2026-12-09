"""GitHub half of the two-VM TIME-03 pilot (read-only access)."""
import base64
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import urllib.error
import urllib.request


def read_marker(event):
    run = os.environ["GITHUB_RUN_ID"]
    attempt = os.environ["GITHUB_RUN_ATTEMPT"]
    payload = f"ToV TIME-03 VM pilot v1 {run} {attempt} {event:02d}\n".encode("ascii")
    header = f"blob {len(payload)}\0".encode("ascii")
    oid = hashlib.sha1(header + payload).hexdigest()
    endpoint = f"https://api.github.com/repos/{os.environ['GITHUB_REPOSITORY']}/git/blobs/{oid}"
    deadline = time.monotonic() + 100
    polls = 0
    while time.monotonic() < deadline:
        polls += 1
        request = urllib.request.Request(
            f"{endpoint}?time03={polls}", headers={
                "Authorization": "Bearer " + os.environ["GH_TOKEN"],
                "User-Agent": "ToV-TIME-03-VM-pilot",
                "Cache-Control": "no-cache",
            },
        )
        try:
            with urllib.request.urlopen(request, timeout=8) as response:
                data = json.load(response)
        except urllib.error.HTTPError as error:
            if error.code != 404 and not 500 <= error.code <= 599:
                raise
        except (urllib.error.URLError, TimeoutError):
            pass
        else:
            if data.get("sha") != oid or base64.b64decode(data["content"]) != payload:
                raise ValueError("Unexpected cue payload")
            reading = time.clock_gettime_ns(time.CLOCK_MONOTONIC_RAW)
            record = dict(event=event, raw_ns=reading, cue=oid, polls=polls,
                          run=run, attempt=attempt)
            print("TIME03_READ " + json.dumps(record), flush=True)
            return
        time.sleep(1)
    raise TimeoutError(f"No verified marker for event {event}")


if __name__ == "__main__":
    if sys.argv[1] == "describe":
        source = Path("/sys/devices/system/clocksource/clocksource0/current_clocksource")
        print("TIME03_META " + json.dumps({
            "clock": "CLOCK_MONOTONIC_RAW",
            "resolution_s": time.clock_getres(time.CLOCK_MONOTONIC_RAW),
            "clocksource": source.read_text().strip() if source.exists() else None,
            "machine": os.uname().machine,
        }))
    else:
        read_marker(int(sys.argv[1]))
