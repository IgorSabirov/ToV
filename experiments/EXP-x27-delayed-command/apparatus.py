"""Three isolated instruments. The controller receives only acknowledgements and line bits."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-x27-addressed-output"))
from instruments import LINES, MARK, ask, save_state, say


def output():
    with ExitStack() as handles:
        files = {}
        for raw in sys.stdin:
            op, *args = json.loads(raw)
            if op == "open":
                directory, mode = args
                assert not files and mode in ("plain", "guard")
                files = {line: handles.enter_context(open(Path(directory) / line, "xb", buffering=0))
                         for line in LINES}
                epoch, fuel = 0, 16
                bits = dict.fromkeys(LINES, 0)
                say("ready")
            elif op == "deliver":
                packet, = args
                assert packet in ("0X", "0Y", "1X", "1Y") and fuel >= 1
                fuel -= 1
                token, line = packet
                if mode == "guard" and int(token) != epoch:
                    say("rejected")
                    continue
                assert fuel >= 1 and files[line].write(MARK) == 1
                os.fsync(files[line].fileno())
                fuel -= 1
                bits[line] ^= 1
                say("emitted")
            elif op == "advance":
                assert epoch == 0 and fuel >= 1
                fuel -= 1
                epoch = 1
                say("opened")
            elif op == "read":
                line, = args
                assert fuel >= 1
                fuel -= 1
                say(bits[line])
            elif op == "close":
                handles.close()
                files = {}
                say(dict(epoch=epoch, bits=bits, fuel=fuel))
            else:
                raise ValueError(op)


def observer():
    with ExitStack() as handles:
        streams = {}
        for raw in sys.stdin:
            op, *args = json.loads(raw)
            if op == "open":
                directory = Path(args[0])
                streams = {name: handles.enter_context(open(directory / name, "rb", buffering=0))
                           for name in (*LINES, "ingress")}
                say("ready")
            elif op == "sample":
                packet = streams["ingress"].read().decode("ascii")
                delta = {}
                for line in LINES:
                    markers = streams[line].read()
                    assert markers == MARK * len(markers)
                    delta[line] = len(markers)
                say([packet, delta])
            else:
                assert op == "close"
                handles.close()
                streams = {}
                say("closed")


def controller(prefix=None):
    state = json.loads(Path("D.json").read_bytes())
    jobs = state["jobs"]

    def issue(job):
        packet = str(state["epoch"]) + job["line"]
        assert ask(["send", packet]) == "emitted"

    if prefix is not None:
        assert state["epoch"] == 0 and state["done"] == []
        for job in jobs:
            issue(job)
        state["done"] = [j["parent"] + "@1" for j in jobs]
        save_state(state)
        assert ask(["handoff", state["done"]]) == "opened"
        state["previous_done"] = state["done"]
        state.update(done=[], epoch=1)
        for job in jobs:
            job["D_fuel"] -= 1
        save_state(state)
        for job in jobs:
            if job["role"] == prefix:
                issue(job)
        ask(["barrier"])
        raise RuntimeError("old controller survived the barrier")
    assert state["epoch"] == 1 and state["done"] == []
    bits = {line: ask(["read", line]) for line in LINES}
    todo = [j for j in jobs if bits[j["line"]] == 1]
    assert ask(["plan", [j["parent"] + "@2" for j in todo]]) == "go"
    for job in todo:
        issue(job)
    state["done"] = [j["parent"] + "@2" for j in jobs]
    save_state(state)
    say(["done", state["done"]])


if __name__ == "__main__":
    if sys.argv[1] == "device":
        output()
    elif sys.argv[1] == "meter":
        observer()
    elif sys.argv[1] == "first":
        controller(sys.argv[2])
    else:
        assert sys.argv[1:] == ["resume"]
        controller()
