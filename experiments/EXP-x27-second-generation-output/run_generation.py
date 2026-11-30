"""Run two real generations per fixture, preserving the output device across SIGKILL."""
import argparse
from contextlib import contextmanager
import json
import lzma
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "EXP-x27-addressed-output"))
import run_address as previous
import verify_generation as audit


@contextmanager
def instrument(work, *args):
    with subprocess.Popen([sys.executable, "-I", "-B", str(HERE / "generation_device.py"), *args],
                          cwd=work, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True) as proc:
        try:
            yield proc
        finally:
            if proc.poll() is None:
                proc.stdin.close()
                try:
                    proc.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()
            if proc.returncode != 0:
                raise RuntimeError(proc.stderr.read())


def resume(cwd, rule, device, sample):
    path = cwd / "D.json"
    entry = path.read_text()
    events = []
    with instrument(cwd, "recover", rule) as proc:
        while True:
            msg = previous.read(proc)
            op = msg[0]
            if op == "done":
                assert proc.wait() == 0
                events.append([msg, None])
                break
            if op == "plan":
                reply = "go"
            else:
                assert op in ("read_bit", "pulse")
                reply = previous.exchange(device, msg)
                if op == "pulse":
                    sample("pulse")
            events.append([msg, reply])
            previous.reply(proc, reply)
    return dict(entry=entry, events=events, stored=path.read_text(), exit=proc.returncode)


def trial(root, spec, pair, device, observer):
    mapping, queue, initial, mode, rule = spec
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        cwd = Path(tmp) / "controller"
        lines = Path(tmp) / "lines"
        cwd.mkdir()
        lines.mkdir()
        statefile = cwd / "D.json"
        jobs = {}
        for index, role in enumerate("AB"):
            source = pair[index]
            label, parent, *tail = source["ticket"]
            assert source["fuel"] == 8
            jobs[role] = dict(role=role, line=mapping[index], parent=parent,
                              ticket=[label, parent + "@1", *tail], D_fuel=source["fuel"] - 1)
        state = dict(generation=1, jobs=[jobs[r] for r in queue], fuel=8, done=[])
        statefile.write_text(previous.wire(state))
        assert previous.exchange(device, ["open", str(lines), mode]) == "ready"
        assert previous.exchange(observer, ["open", str(lines)]) == "ready"
        samples = []

        def sample(tag):
            samples.append([tag, previous.exchange(observer, ["sample"])])

        sample("start")
        first = previous.execute(cwd, "first", "both", False, device, sample)
        state = json.loads(statefile.read_bytes())
        assert state["done"] == [job["ticket"][1] for job in state["jobs"]]
        state["previous_done"] = state["done"]
        state.update(generation=2, done=[])
        for job in state["jobs"]:
            job["D_fuel"] -= 1
            job["ticket"][1] = job["parent"] + "@2"
        statefile.write_text(previous.wire(state))
        sample("generation2")
        cut = rule != "uncut"
        second = previous.execute(cwd, "first", initial, cut, device, sample)
        recovery = resume(cwd, rule, device, sample) if cut else None
        sample("final")
        assert previous.exchange(observer, ["close"]) == "closed"
        assert previous.exchange(device, ["close"]) == "closed"
    return dict(parents=[pair[i]["ticket"][1] for i in (0, 1)], mapping=mapping, queue=queue,
                initial=initial, mode=mode, rule=rule, steps=[first, second, recovery], samples=samples)


def run(profile, root=None):
    out = Path(root or os.environ.get("X27_GENERATION_OUT", "build/x27-second-generation"))
    out.mkdir(parents=True, exist_ok=True)
    path = Path(tempfile.mkdtemp(dir=out)) / "evidence.jsonl.xz"
    fixtures = audit.fixtures(profile)
    with tempfile.TemporaryDirectory() as work, lzma.open(path, "wt", preset=3) as archive, \
            instrument(work, "device") as device, previous.process(work, "observer") as observer:
        for mode, combinations in audit.STAGES:
            for pair in fixtures:
                for mapping in ("XY", "YX"):
                    for queue in ("AB", "BA"):
                        for initial, rule in combinations:
                            spec = mapping, queue, initial, mode, rule
                            row = trial(work, spec, pair, device, observer)
                            archive.write(previous.wire(row) + "\n")
    return audit.verify(path, profile)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    parser.add_argument("--out")
    args = parser.parse_args()
    print(previous.wire(run(args.profile, args.out)))
