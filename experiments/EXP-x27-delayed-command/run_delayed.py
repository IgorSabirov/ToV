"""Hardware-in-software trial with serialized deliveries, tapped packets and two controllers."""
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
import verify_delayed as audit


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


def trial(work, pair, mapping, queue, mode, stale, prefix, device, meter):
    parents = [pair[i]["ticket"][1] for i in (0, 1)]
    jobs = {r: dict(role=r, parent=parents[i], line=mapping[i], D_fuel=pair[i]["fuel"] - 1)
            for i, r in enumerate("AB")}
    with tempfile.TemporaryDirectory(dir=work) as directory:
        cwd = Path(directory) / "controller"
        lines = Path(directory) / "lines"
        cwd.mkdir()
        lines.mkdir()
        state = cwd / "D.json"
        state.write_text(wire(dict(epoch=0, jobs=[jobs[r] for r in queue], done=[])))
        tap = lines / "ingress"
        tap.touch()
        assert exchange(device, ["open", str(lines), mode]) == "ready"
        assert exchange(meter, ["open", str(lines)]) == "ready"
        events = []
        held = None

        def deliver(origin, packet):
            with tap.open("ab", buffering=0) as port:
                assert port.write(packet.encode("ascii")) == 2
            ack = exchange(device, ["deliver", packet])
            observation = exchange(meter, ["sample"])
            events.append([origin, packet, ack, observation])
            return ack

        with process(cwd, "first", prefix) as child:
            while True:
                msg = read(child)
                if msg[0] == "send":
                    packet = msg[1]
                    if stale != "none" and packet == "0" + jobs[stale]["line"]:
                        assert held is None
                        held = packet
                    reply(child, deliver("send", packet))
                elif msg[0] == "handoff":
                    registered = json.loads(state.read_bytes())
                    assert registered["done"] == msg[1] == [jobs[r]["parent"] + "@1" for r in queue]
                    ack = exchange(device, ["advance"])
                    events.append(["handoff", registered, ack, exchange(meter, ["sample"])])
                    reply(child, ack)
                else:
                    assert msg == ["barrier"]
                    if stale != "none":
                        assert held is not None
                        deliver("replay", held)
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
                    ack = deliver("resume", msg[1])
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
    return dict(parents=parents, mapping=mapping, queue=queue, mode=mode, stale=stale, prefix=prefix,
                events=events, boundary=boundary, final=final, output=ledger)


def run(profile):
    output = Path(os.environ.get("X27_DELAYED_OUT", "build/x27-delayed"))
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
