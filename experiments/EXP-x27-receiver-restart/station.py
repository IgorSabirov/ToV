"""Receiver, outstanding-device queue and reuse coordinator have separate lifetimes."""
from contextlib import contextmanager
import json
from multiprocessing.connection import Connection
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "EXP-x27-generation-wrap"))
from run_wrap import exchange, process, wire


def send(port, data):
    port.send_bytes(wire(data).encode())


def receive(port):
    return json.loads(port.recv_bytes())


def rpc(port, *request):
    send(port, request)
    return receive(port)


@contextmanager
def worker(directory, script, argv, fds=()):
    with subprocess.Popen([sys.executable, "-I", "-B", str(script), *map(str, argv)],
                          cwd=directory, pass_fds=fds, stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as child:
        try:
            yield child
        finally:
            child.stdin.close()
            try:
                child.wait(timeout=3)
            except subprocess.TimeoutExpired:
                child.kill()
                child.wait()
            if child.returncode not in (0, -9):
                raise RuntimeError(child.stderr.read())


def serve(port):
    slots = {}
    with process(".", "device") as core:
        while True:
            op, *args = receive(port)
            if op == "stop":
                send(port, "stopped")
                return
            if op == "open":
                slots.clear()
                result = exchange(core, [op, *args])
            elif op == "submit":
                key, packet = args
                assert key not in slots and packet in ("0X", "0Y")
                slots[key] = [packet, "pending"]
                result = "pending"
            elif op == "query":
                result = slots.get(args[0], [None, "unknown"])[1]
            elif op == "apply":
                slot = slots[args[0]]
                assert slot[1] == "pending"
                slot[1] = exchange(core, ["deliver", slot[0]])
                result = list(slot)
            else:
                assert op in ("deliver", "read", "advance", "close")
                result = exchange(core, [op, *args])
            send(port, result)


def receipt(key):
    return dict(channel="old", tag=0, closing=key)


def receiver(key, fifo, port):
    path = Path("receipt-" + key + ".json")
    ready = None
    for raw in sys.stdin:
        op, = json.loads(raw)
        if op == "take":
            packet = os.read(fifo, 2).decode("ascii")
            result = ["submitted", packet, rpc(port, "submit", key, packet)]
        elif op == "assess":
            if path.exists():
                ready = json.loads(path.read_bytes())
                assert ready == receipt(key)
                result = ["loaded", key]
            else:
                assert os.read(fifo, 2) == b""
                state = rpc(port, "query", key)
                if state == "rejected":
                    ready = receipt(key)
                    tmp = path.with_suffix(".tmp")
                    with tmp.open("xb") as output:
                        output.write(wire(ready).encode())
                        output.flush()
                        os.fsync(output.fileno())
                    tmp.replace(path)
                    directory = os.open(".", os.O_RDONLY | os.O_DIRECTORY)
                    try:
                        os.fsync(directory)
                    finally:
                        os.close(directory)
                result = ["eof", state, "written" if ready else "wait"]
        else:
            assert op == "ack" and ready == receipt(key)
            result = ready
        print(wire(result), flush=True)


def gate():
    for raw in sys.stdin:
        key, joined, proof, exact = json.loads(raw)
        accepted = (joined and isinstance(proof, dict) and proof.get("channel") == "old"
                    and proof.get("tag") == 0 and (not exact or proof.get("closing") == key))
        print(wire("open" if accepted else "wait"), flush=True)


if __name__ == "__main__":
    kind, *args = sys.argv[1:]
    if kind == "service":
        serve(Connection(int(args[0])))
    elif kind == "receiver":
        key, fifo, sock = args
        receiver(key, int(fifo), Connection(int(sock)))
    else:
        assert kind == "gate"
        gate()
