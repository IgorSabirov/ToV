"""Run the local clock and save its original readings. See PROTOCOL.md."""
import argparse
import concurrent.futures
import json
from pathlib import Path
import subprocess
import sys
import time

from common import blob_id, payload, receipt


REPO = "repos/IgorSabirov/ToV"
RAW = time.CLOCK_MONOTONIC_RAW


def gh(path, body=None):
    args = ["gh", "api", f"{REPO}/{path}"]
    if body is not None:
        args += ["--method", "POST", "--input", "-"]
    p = subprocess.run(args, input=json.dumps(body) if body is not None else None,
                       text=True, capture_output=True, timeout=30, check=True)
    return json.loads(p.stdout)


class Transport:
    """The bridge implements the same API operations via the connected GitHub account."""
    def __init__(self, bridged):
        self.bridged = bridged
        self.pool = concurrent.futures.ThreadPoolExecutor(max_workers=1)
        self.post = None

    def call(self, op, **args):
        if self.bridged:
            print(json.dumps(dict(op=op, **args)), flush=True)
            reply = json.loads(sys.stdin.readline())
            if "error" in reply:
                raise RuntimeError(reply["error"])
            return reply["value"]
        if op == "pause":
            time.sleep(args["seconds"])
            return True
        if op == "confirm":
            return self.post.result()["sha"]
        if op in ("exchange", "gate"):
            body = dict(content=args["text"], encoding="utf-8")
            self.post = self.pool.submit(gh, "git/blobs", body)
            if op == "gate":
                return self.post.result()["sha"]
        deadline = time.monotonic() + (150 if op == "ready" else 50)
        while time.monotonic() < deadline:
            if op == "exchange" and self.post.done():
                self.post.result()
            artifacts = gh(f"actions/runs/{args['run']}/artifacts?per_page=50")["artifacts"]
            if op == "ready":
                if any(a["name"] == args["name"] and not a["expired"] for a in artifacts):
                    return True
            else:
                match = receipt(artifacts, args["run"], args["attempt"], args["event"], args["cue"])
                if match:
                    return match
            time.sleep(0.15)
        raise TimeoutError(f"No artifact for {op}")


def collect(run, attempt, output, transport):
    ready = f"time03r-{run}-{attempt}-READY"
    transport.call("ready", run=run, name=ready)
    with output.open("x", buffering=1) as log:
        def record(kind, **values):
            print(json.dumps(dict(run=run, attempt=attempt, kind=kind, **values)), file=log)

        record("ready", clock="CLOCK_MONOTONIC_RAW", resolution_s=time.clock_getres(RAW))
        def exchange(event):
            text = payload(run, attempt, event)
            cue = blob_id(text)
            start = time.clock_gettime_ns(RAW)
            # Keep the send stamp even if the transport or process fails.
            record("send", event=event, cue=cue, raw_ns=start)
            result = transport.call("exchange", run=run, attempt=attempt, event=event, cue=cue, text=text)
            # Validate the fresh, run-scoped receipt name, independently of the adapter.
            artifact = dict(id=result["artifact_id"], name=result["name"])
            checked = receipt([artifact], run, attempt, event, cue)
            if checked is None or checked != result:
                raise ValueError("Receipt verification failed")
            end = time.clock_gettime_ns(RAW)
            record("ack", event=event, cue=cue, raw_ns=end, **checked)
            if transport.call("confirm") != cue:
                raise ValueError("The posted blob differs from the requested cue")
            return end - start

        widths = []
        for i in range(1,6):
            if i > 1:
                transport.call("pause", seconds=2.0)
            widths.append(exchange(f"E{i:02d}"))
        decision = "GO" if all(0 <= w <= 2_000_000_000 for w in widths) else "STOP"
        decision_text = payload(run, attempt, decision)
        record("gate", decision=decision, widths_ns=widths)
        if transport.call("gate", text=decision_text) != blob_id(decision_text):
            raise ValueError("Control blob mismatch")
        if decision == "GO":
            for i in range(1,13):
                transport.call("pause", seconds=8.15)
                exchange(f"M{i:02d}")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=int)
    p.add_argument("attempt", type=int)
    p.add_argument("journal", type=Path)
    p.add_argument("--bridge", action="store_true")
    args=p.parse_args()
    if args.bridge and sys.stdin.isatty():
        import termios
        flags=termios.tcgetattr(sys.stdin)
        flags[3] &= ~termios.ECHO
        termios.tcsetattr(sys.stdin, termios.TCSANOW, flags)
    collect(args.run, args.attempt, args.journal, Transport(args.bridge))
