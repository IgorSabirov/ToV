"""The delivery port and its serial registration service outlive the FIFO receiver."""
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "EXP-x27-receiver-restart"))
from station import exchange, process, wire, worker

OLD = dict(channel="old", closing="c2", tag=0)


def receiver(fifo, ingress):
    packet = os.read(fifo, 2)
    assert packet in (b"0X", b"0Y")
    print(wire(["extracted", packet.decode("ascii")]), flush=True)
    for raw in sys.stdin:
        assert json.loads(raw) == ["forward"]
        assert os.write(ingress, packet) == 2
        print(wire(["forwarded", packet.decode("ascii")]), flush=True)


def inlet(fd):
    # The kernel endpoint fixes the retirement identity for its entire lifetime.
    # All registrations on this endpoint and its retirement share one event loop.
    sealed = False
    pending = None
    completed = False
    with process(".", "device") as core:
        for raw in sys.stdin:
            op, *args = json.loads(raw)
            if op == "pump":
                packet = os.read(fd, 2).decode("ascii")
                if not packet:
                    result = ["eof"]
                elif sealed:
                    result = ["discarded", packet]
                else:
                    assert pending is None and not completed
                    pending = packet
                    result = ["registered", packet]
            elif op == "apply":
                assert pending and not sealed
                decision = exchange(core, ["deliver", pending])
                result = [pending, decision]
                completed, pending = True, None
            elif op == "status":
                result = "pending" if pending else ("final" if completed else "absent")
            elif op == "retire":
                if pending:
                    result = "wait"
                else:
                    sealed = True
                    result = "sealed"
            elif op == "proof":
                result = OLD if sealed else None
            else:
                assert op in ("open", "read", "advance", "deliver", "close")
                result = exchange(core, [op, *args])
            print(wire(result), flush=True)


def coordinator():
    for raw in sys.stdin:
        mode, view, proof = json.loads(raw)
        barrier = view["writer_joined"] and view["sigkill"] and view["fifo_eof"]
        if mode == "snapshot":
            allowed = barrier and view["registration"] == "absent"
        else:
            assert mode == "fence"
            allowed = barrier and proof == OLD
        print(wire("reuse" if allowed else "wait"), flush=True)


if __name__ == "__main__":
    kind, *args = sys.argv[1:]
    if kind == "inlet":
        inlet(int(args[0]))
    elif kind == "receiver":
        receiver(*map(int, args))
    else:
        assert kind == "coordinator"
        coordinator()
