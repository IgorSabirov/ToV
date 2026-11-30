"""Device and recovery process for two sequential generations on the same lines."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-x27-addressed-output"))
from instruments import LINES, MARK, ask, charge, save_state, say


def device():
    with ExitStack() as stack:
        files = {}
        for raw in sys.stdin:
            op, *args = json.loads(raw)
            if op == "open":
                directory, mode = args
                assert not files and mode in ("sticky", "toggle")
                files = {line: stack.enter_context(open(Path(directory) / line, "xb", buffering=0))
                         for line in LINES}
                bits = dict.fromkeys(LINES, 0)
                say("ready")
            elif op == "pulse":
                line, = args
                assert files[line].write(MARK) == 1
                os.fsync(files[line].fileno())
                bits[line] = 1 if mode == "sticky" else 1 - bits[line]
                say("emitted")
            elif op == "read_bit":
                line, = args
                say(bits[line])
            else:
                assert op == "close" and files
                stack.close()
                files = {}
                say("closed")


def recover(rule):
    state = json.loads(Path("D.json").read_bytes())
    assert state["generation"] == 2 and state["done"] == []
    jobs = state["jobs"]
    bits = {}
    for line in LINES:
        charge(state)
        bits[line] = ask(["read_bit", line])
        assert bits[line] in (0, 1)
    if rule == "marked":
        todo = [job for job in jobs if bits[job["line"]] == 1]
        inferred = [job for job in jobs if bits[job["line"]] == 0]
    else:
        todo = {"none": [], "first": jobs[:1], "second": jobs[1:], "both": jobs}[rule]
        inferred = []
    ids = lambda rows: [job["ticket"][1] for job in rows]
    assert ask(["plan", ids(inferred), ids(todo)]) == "go"
    for job in todo:
        charge(state)
        assert ask(["pulse", job["line"]]) == "emitted"
    completed = set(ids(inferred + todo))
    state["done"] = [i for i in ids(jobs) if i in completed]
    save_state(state)
    say(["done", state["done"]])


if __name__ == "__main__":
    if sys.argv[1:] == ["device"]:
        device()
    else:
        assert sys.argv[1] == "recover" and len(sys.argv) == 3
        recover(sys.argv[2])
