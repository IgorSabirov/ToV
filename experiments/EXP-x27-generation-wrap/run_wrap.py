"""Run two handoffs, tap transport slots independently of the device, and kill the first controller."""
import argparse
from contextlib import contextmanager
import json
import lzma
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "EXP-x27-addressed-output"))
from run_address import exchange, read, reply, wire
import verify_wrap as audit


@contextmanager
def process(cwd, *args):
    with subprocess.Popen([sys.executable, "-I", "-B", str(HERE / "apparatus.py"), *args],
                          cwd=cwd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True) as child:
        try:
            yield child
        finally:
            if child.poll() is None:
                child.stdin.close()
                child.wait(timeout=5)
            if child.returncode not in (0, -signal.SIGKILL):
                raise RuntimeError(child.stderr.read())


def trial(work, pair, mapping, queue, modulus, source, role, prefix, device, meter):
    parents = [pair[i]["ticket"][1] for i in (0, 1)]
    jobs = {r: dict(role=r, parent=parents[i], line=mapping[i], D_fuel=pair[i]["fuel"] - 1)
            for i, r in enumerate("AB")}
    with tempfile.TemporaryDirectory(dir=work) as directory:
        cwd = Path(directory) / "controller"
        lines = Path(directory) / "lines"
        cwd.mkdir()
        lines.mkdir()
        state = cwd / "D.json"
        state.write_text(wire(dict(generation=1, modulus=modulus, jobs=[jobs[r] for r in queue],
                                   completed=[], done=[])))
        issued, held, arrival = (lines / n for n in ("issued", "held", "arrival"))
        for path in (issued, held, arrival):
            path.touch()
        assert exchange(device, ["open", str(lines), modulus]) == "ready"
        assert exchange(meter, ["open", str(lines)]) == "ready"
        generation = 1
        events = []

        def emit(frame):
            assert len(frame) == 4
            with arrival.open("ab") as port:
                port.write(frame)
            packet = frame[2:].decode("ascii")
            ack = exchange(device, ["deliver", packet])
            events.append(["delivery", packet, ack, exchange(meter, ["sample"])])
            return ack

        def issue(packet):
            slot = issued.stat().st_size // 4
            frame = (f"{slot:02x}" + packet).encode("ascii")
            with issued.open("ab") as out:
                out.write(frame)
            if generation == source and packet[1] == jobs[role]["line"]:
                assert not held.stat().st_size
                held.write_bytes(frame)
            return emit(frame)

        with process(cwd, "first", prefix) as child:
            while True:
                msg = read(child)
                if msg[0] == "send":
                    reply(child, issue(msg[1]))
                elif msg[0] == "handoff":
                    registered = json.loads(state.read_bytes())
                    assert registered["done"] == msg[1] == [jobs[r]["parent"] + "@" + str(generation) for r in queue]
                    ack = exchange(device, ["advance"])
                    events.append(["handoff", registered, ack, exchange(meter, ["sample"])])
                    generation += 1
                    reply(child, ack)
                else:
                    assert msg == ["barrier"] and generation == 3
                    if source:
                        emit(held.read_bytes())
                    else:
                        assert held.read_bytes() == b""
                    child.kill()
                    assert child.wait() == -signal.SIGKILL
                    break
        boundary = state.read_text()
        events.append(["killed", child.returncode, exchange(meter, ["sample"])])
        with process(cwd, "resume") as fresh:
            while True:
                msg = read(fresh)
                if msg[0] == "done":
                    assert fresh.wait() == 0
                    break
                if msg[0] == "send":
                    ack = issue(msg[1])
                elif msg[0] == "read":
                    ack = exchange(device, msg)
                    events.append(["read", msg[1], ack])
                else:
                    assert msg[0] == "plan"
                    events.append(msg)
                    ack = "go"
                reply(fresh, ack)
        final = state.read_text()
        events.append(["finished", fresh.returncode, exchange(meter, ["sample"])])
        ledger = exchange(device, ["close"])
        assert exchange(meter, ["close"]) == "closed"
    return dict(parents=parents, mapping=mapping, queue=queue, modulus=modulus, source=source,
                role=role, prefix=prefix, events=events, boundary=boundary, final=final, output=ledger)


def run(profile):
    output = Path(os.environ.get("X27_WRAP_OUT", "build/x27-wrap"))
    output.mkdir(parents=True, exist_ok=True)
    archive = Path(tempfile.mkdtemp(dir=output)) / "evidence.jsonl.xz"
    with tempfile.TemporaryDirectory() as work, process(work, "device") as device, \
            process(work, "meter") as meter, lzma.open(archive, "wt", preset=3) as f:
        for spec in audit.cases(profile):
            f.write(wire(trial(work, *spec, device, meter)) + "\n")
    print(wire(audit.verify(archive, profile)))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--profile", choices=("fast", "deep"), required=True)
    run(p.parse_args().profile)
