"""A serial inlet with one reusable record, and two writers using inherited descriptors."""
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "EXP-x27-receiver-restart"))
from station import exchange, process, wire, worker


def say(value):
    print(wire(value), flush=True)


def writer(fd, tap):
    saved = None
    for raw in sys.stdin:
        op, *args = json.loads(raw)
        if op == "send":
            packet, retain = args
            data = packet.encode("ascii")
            assert packet in ("0X", "0Y") and os.write(fd, data) == 2
            if retain:
                assert saved is None
                saved = data
                if tap >= 0:
                    assert os.write(tap, saved) == 2
            say("sent")
        else:
            assert op == "replay" and saved is not None and os.write(fd, saved) == 2
            say(saved.decode("ascii"))
            saved = None


def holder(fd, feed):
    saved = None
    for raw in sys.stdin:
        op, = json.loads(raw)
        if op == "arm":
            saved = os.read(feed, 2)
            assert saved in (b"0X", b"0Y")
            say(saved.decode("ascii"))
        else:
            assert op == "release" and os.write(fd, saved) == 2
            os.close(fd)
            say(saved.decode("ascii"))
            return


def serve(fd):
    phase, eof, pending = "free", False, None
    inode = os.fstat(fd).st_ino
    with process(".", "device") as core:
        for raw in sys.stdin:
            op, *args = json.loads(raw)
            if op == "bind":
                assert phase == "free" and not eof and pending is None
                phase = "active"
                result = ["active", os.fstat(fd).st_ino == inode]
            elif op == "seal":
                assert phase == "active"
                phase = "sealed"
                result = phase
            elif op == "pump":
                assert phase != "free"
                try:
                    data = os.read(fd, 2)
                except BlockingIOError:
                    result = ["again"]
                else:
                    if not data:
                        assert phase == "sealed"
                        eof = True
                        result = ["eof"]
                    elif phase == "sealed":
                        result = ["discard", data.decode("ascii")]
                    else:
                        assert pending is None and data in (b"0X", b"0Y")
                        pending = data.decode("ascii")
                        result = ["accepted", pending]
            elif op == "apply":
                assert pending is not None
                result = [pending, exchange(core, ["deliver", pending])]
                pending = None
            elif op == "forget":
                policy, = args
                assert phase == "sealed" and policy in ("drain", "immediate")
                if pending or (policy == "drain" and not eof):
                    result = "wait"
                else:
                    phase, eof = "free", False
                    result = "free"
            elif op == "state":
                result = [phase, eof, pending]
            else:
                assert op in ("open", "read", "close")
                result = exchange(core, [op, *args])
            say(result)


if __name__ == "__main__":
    role, *args = sys.argv[1:]
    if role == "slot":
        serve(int(args[0]))
    elif role == "writer":
        writer(*map(int, args))
    else:
        assert role == "holder"
        holder(*map(int, args))
