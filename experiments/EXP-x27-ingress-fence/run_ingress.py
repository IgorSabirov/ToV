"""Observe identical crash snapshots with a lost packet or a real queued handoff."""
import argparse
from contextlib import ExitStack
import lzma
import os
from pathlib import Path
import signal
import tempfile

from inlet import HERE, exchange, wire, worker
from run_address import process as meter_process, read
import verify_ingress as audit

STATION = HERE / "inlet.py"
WRITER = HERE.parent / "EXP-x27-channel-drain" / "old_writer.py"


def trial(root, spec, gate, meter):
    parents, mapping, order, stale, mode, placement = spec
    lines = dict(zip("AB", mapping))
    events = []
    def record(*items):
        events.append(list(items))
        return items[-1]

    def request(child, name, *args):
        return record(name, list(args), exchange(child, list(args)))

    with ExitStack() as stack:
        # The only duplicate kept by the test supervisor for the first FIFO is a
        # read end. The second pipe has one reader (inlet) and one writer (receiver).
        fifo, first_w = os.pipe()
        stack.callback(os.close, fifo)
        try:
            producer = stack.enter_context(worker(root, WRITER, [first_w], (first_w,)))
        finally:
            os.close(first_w)
        inlet_r, inlet_w = os.pipe()
        try:
            plant = stack.enter_context(worker(root, STATION, ["inlet", inlet_r], (inlet_r,)))
        finally:
            os.close(inlet_r)

        def plant_op(*args):
            return request(plant, "inlet", *args)

        def effect(source, *args):
            result = exchange(plant, list(args))
            record("effect", source, list(args), result, exchange(meter, ["sample"]))
            return result

        def decide(proof):
            return request(gate, "coordinator", mode, view, proof)

        assert exchange(plant, ["open", str(root), 2]) == "ready"
        assert exchange(meter, ["open", str(root)]) == "ready"
        for role in order:
            packet = "0" + lines[role]
            request(producer, "producer", "send", packet, role == stale)
            original = os.read(fifo, 2).decode("ascii")
            effect("first-" + role, "deliver", original)
        plant_op("advance")
        for role in order:
            effect("second-" + role, "deliver", "1" + lines[role])
        request(producer, "producer", "seal")
        request(producer, "producer", "finish")
        joined = producer.wait() == 0
        try:
            child = stack.enter_context(worker(root, STATION, ["receiver", fifo, inlet_w], (fifo, inlet_w)))
        finally:
            os.close(inlet_w)
        record("receiver", read(child))
        if placement != "local":
            request(child, "receiver", "forward")
        child.kill()
        code = child.wait()
        record("killed", code)
        eof = os.read(fifo, 2) == b""
        view = dict(writer_joined=joined, sigkill=code == -signal.SIGKILL,
                    fifo_eof=eof, registration=plant_op("status"))
        record("snapshot", view)
        if mode == "fence":
            assert decide(plant_op("proof")) == "wait"
            if placement == "first":
                effect("old-port", "pump")
                assert plant_op("retire") == "wait"
                assert decide(plant_op("proof")) == "wait"
                effect("old", "apply")
            assert plant_op("retire") == "sealed"
            proof = plant_op("proof")
            assert decide(proof) == "reuse"
        else:
            assert decide(None) == "reuse"
        plant_op("advance")
        result = effect("old-port", "pump")
        if result[0] == "registered":
            effect("old", "apply")
        if result[0] != "eof":
            effect("old-port", "pump")
        if mode == "fence":
            assert plant_op("proof") == proof

        bits = {line: exchange(plant, ["read", line]) for line in "XY"}
        record("read", bits)
        for role in order:
            if bits[lines[role]] == 0:
                effect("third-" + role, "deliver", "0" + lines[role])
        record("closed_ids", [parents["AB".index(role)] + "@3" for role in order])
        record("end", exchange(meter, ["sample"]), exchange(plant, ["close"]))
        assert exchange(meter, ["close"]) == "closed"
    return dict(spec=spec, events=events)


def run(profile):
    output = Path(os.environ.get("X27_INGRESS_OUT", "build/x27-ingress"))
    output.mkdir(parents=True, exist_ok=True)
    archive = Path(tempfile.mkdtemp(dir=output)) / "evidence.jsonl.xz"
    with tempfile.TemporaryDirectory() as tmp, worker(tmp, STATION, ["coordinator"]) as gate, \
            meter_process(tmp, "observer") as meter, lzma.open(archive, "wt", preset=3) as stream:
        for spec in audit.cases(profile):
            with tempfile.TemporaryDirectory(dir=tmp) as root:
                stream.write(wire(trial(Path(root), spec, gate, meter)) + "\n")
    print(wire(audit.verify(archive, profile)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", required=True, choices=("fast", "deep"))
    run(parser.parse_args().profile)
