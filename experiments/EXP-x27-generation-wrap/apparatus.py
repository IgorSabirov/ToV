"""Isolated controller, equality gate and read-only provenance meter."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-x27-addressed-output"))
from instruments import LINES, MARK, ask, save_state, say


def device():
    with ExitStack() as handles:
        lines = {}
        for raw in sys.stdin:
            op, *args = json.loads(raw)
            if op == "open":
                directory, modulus = args
                assert not lines and modulus in (2, 3)
                lines = {l: handles.enter_context(open(Path(directory)/l, "xb", buffering=0)) for l in LINES}
                epoch, fuel = 0, 21
                bits = dict.fromkeys(LINES, 0)
                say("ready")
            elif op == "deliver":
                packet, = args
                assert isinstance(packet, str) and len(packet) == 2 and fuel >= 1
                tag, line = packet
                assert int(tag) in range(modulus) and line in lines
                fuel -= 1
                if int(tag) != epoch:
                    say("rejected")
                    continue
                assert fuel >= 1 and lines[line].write(MARK) == 1
                os.fsync(lines[line].fileno())
                bits[line] ^= 1
                fuel -= 1
                say("emitted")
            elif op == "advance":
                assert not args and fuel >= 1
                epoch = (epoch + 1) % modulus
                fuel -= 1
                say("opened")
            elif op == "read":
                line, = args
                assert fuel >= 1
                fuel -= 1
                say(bits[line])
            else:
                assert op == "close"
                handles.close()
                lines = {}
                say(dict(epoch=epoch, bits=bits, fuel=fuel))


def observer():
    with ExitStack() as handles:
        streams = {}
        for raw in sys.stdin:
            op, *args = json.loads(raw)
            if op == "open":
                assert not streams
                streams = {n: handles.enter_context(open(Path(args[0])/n, "rb", buffering=0))
                           for n in (*LINES, "issued", "held", "arrival")}
                say("ready")
            elif op == "sample":
                traced = {n: streams[n].read().decode("ascii") for n in ("issued", "held", "arrival")}
                delta = {}
                for line in LINES:
                    markers = streams[line].read()
                    assert markers == MARK * len(markers)
                    delta[line] = len(markers)
                say(dict(**traced, delta=delta))
            else:
                assert op == "close"
                handles.close()
                streams = {}
                say("closed")


def controller(prefix=None):
    state = json.loads(Path("D.json").read_bytes())
    jobs = state["jobs"]

    def issue(job):
        tag = (state["generation"] - 1) % state["modulus"]
        assert ask(["send", str(tag) + job["line"]]) == "emitted"

    def ids(generation, selected):
        return [job["parent"] + "@" + str(generation) for job in selected]

    if prefix is not None:
        for generation in (1, 2):
            assert state["generation"] == generation and not state["done"]
            for job in jobs:
                issue(job)
            state["done"] = ids(generation, jobs)
            save_state(state)
            assert ask(["handoff", state["done"]]) == "opened"
            state["completed"].extend(state["done"])
            state.update(generation=generation + 1, done=[])
            for job in jobs:
                job["D_fuel"] -= 1
            save_state(state)
        for job in jobs:
            if job["role"] == prefix:
                issue(job)
        ask(["barrier"])
        raise RuntimeError("controller survived the barrier")
    assert state["generation"] == 3 and not state["done"]
    bits = {line: ask(["read", line]) for line in LINES}
    todo = [job for job in jobs if bits[job["line"]] == 0]
    assert ask(["plan", ids(3, todo)]) == "go"
    for job in todo:
        issue(job)
    state["done"] = ids(3, jobs)
    save_state(state)
    say(["done", state["done"]])


if __name__ == "__main__":
    if sys.argv[1] == "device":
        device()
    elif sys.argv[1] == "meter":
        observer()
    elif sys.argv[1] == "first":
        controller(sys.argv[2])
    else:
        assert sys.argv[1:] == ["resume"]
        controller()
