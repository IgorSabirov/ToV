"""Exercise the same old FIFO, device and coordinator across receiver replacement."""
import argparse
from contextlib import ExitStack
import lzma
from multiprocessing import Pipe
import os
from pathlib import Path
import signal
import tempfile

from station import HERE, exchange, rpc, wire, worker
from run_address import process as meter_process
import verify_receiver as audit

STATION = HERE / "station.py"
WRITER = HERE.parent / "EXP-x27-channel-drain" / "old_writer.py"


def trial(root, spec, port, gate, meter):
    parents, mapping, order, stale, variant = spec
    lines = dict(zip("AB", mapping))
    events = []
    def record(*fields):
        events.append(list(fields))
        return fields[-1]

    def effect(source, command):
        status = rpc(port, *command)
        record("effect", source, command, status, exchange(meter, ["sample"]))
        return status

    def command(child, name, *args):
        return record(name, list(args), exchange(child, list(args)))

    def admit(proof):
        args = ["c2", joined, proof, variant != "unscoped"]
        return record("gate", args, exchange(gate, args))

    def rx(key, fifo):
        return worker(root, STATION, ["receiver", key, fifo, port.fileno()], (fifo, port.fileno()))

    def advance():
        record("advance", rpc(port, "advance"))

    def pipe(stack):
        r, w = os.pipe()
        stack.callback(os.close, r)
        return r, w

    with ExitStack() as stack:
        assert rpc(port, "open", str(root), 2) == "ready"
        assert exchange(meter, ["open", str(root)]) == "ready"
        lane, w = pipe(stack)
        try:
            writer = stack.enter_context(worker(root, WRITER, [w], (w,)))
        finally:
            os.close(w)
        for role in order:
            packet = "0" + lines[role]
            command(writer, "writer", "send", packet, role == stale)
            original = os.read(lane, 2).decode("ascii")
            if role == stale:
                captured = original
            effect("first-" + role, ["deliver", original])
        advance()
        for role in order:
            effect("second-" + role, ["deliver", "1" + lines[role]])

        prior, w = pipe(stack)
        try:
            assert os.write(w, captured.encode()) == 2
        finally:
            os.close(w)
        with rx("c1", prior) as first:
            command(first, "prior", "take")
            effect("prior", ["apply", "c1"])
            command(first, "prior", "assess")
            previous = command(first, "prior", "ack")

        command(writer, "writer", "seal")
        command(writer, "writer", "finish")
        joined = writer.wait() == 0
        record("joined", joined)
        with rx("c2", lane) as initial:
            command(initial, "original", "take")
            if variant == "durable":
                effect("old", ["apply", "c2"])
                command(initial, "original", "assess")
            initial.kill()
            assert initial.wait() == -signal.SIGKILL
            record("sigkill", initial.returncode, (root/"receipt-c2.json").exists())
        assert admit(None) == "wait"
        with rx("c2", lane) as replacement:
            if variant in ("foreign", "unscoped"):
                decision = admit(previous)
                if decision == "open":
                    advance()
            if variant != "durable":
                command(replacement, "replacement", "assess")
                effect("old", ["apply", "c2"])
            if variant != "unscoped":
                command(replacement, "replacement", "assess")
                current = command(replacement, "replacement", "ack")
                assert admit(current) == "open"
                advance()

        bits = {l: rpc(port, "read", l) for l in "XY"}
        record("read", bits)
        for role in order:
            if not bits[lines[role]]:
                effect("third-" + role, ["deliver", "0" + lines[role]])
        record("closed_ids", [parents["AB".index(r)] + "@3" for r in order])
        record("end", exchange(meter, ["sample"]), rpc(port, "close"))
        assert exchange(meter, ["close"]) == "closed"
    return dict(spec=spec, events=events)


def run(profile):
    raw = Path(os.environ.get("X27_RECEIVER_OUT", "build/x27-receiver"))
    raw.mkdir(parents=True, exist_ok=True)
    archive = Path(tempfile.mkdtemp(dir=raw)) / "evidence.jsonl.xz"
    with tempfile.TemporaryDirectory() as tmp, ExitStack() as stack:
        client, server = Pipe()
        stack.enter_context(client)
        stack.enter_context(server)
        service = stack.enter_context(worker(tmp, STATION, ["service", server.fileno()], (server.fileno(),)))
        gate = stack.enter_context(worker(tmp, STATION, ["gate"]))
        meter = stack.enter_context(meter_process(tmp, "observer"))
        try:
            with lzma.open(archive, "wt", preset=3) as output:
                for spec in audit.cases(profile):
                    with tempfile.TemporaryDirectory(dir=tmp) as root:
                        row = trial(Path(root), spec, client, gate, meter)
                        output.write(wire(row) + "\n")
        finally:
            if service.poll() is None:
                rpc(client, "stop")
    print(wire(audit.verify(archive, profile)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", required=True, choices=("fast", "deep"))
    run(parser.parse_args().profile)
