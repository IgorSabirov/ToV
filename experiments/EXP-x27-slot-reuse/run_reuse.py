"""Exercise two retirements of one physical input without allocating another slot."""
import argparse
from contextlib import ExitStack
import lzma
import os
from pathlib import Path
import signal
import tempfile

from slot import HERE, exchange, wire, worker
from run_address import process as meter_process
import verify_reuse as audit

SCRIPT = HERE / "slot.py"


def trial(root, spec, meter):
    parents, mapping, order, stale, policy, placement = spec
    lines = dict(zip("AB",mapping))
    path = root/"bus"
    os.mkfifo(path)
    inode = path.stat().st_ino
    events = []

    def call(child, name, *cmd):
        result = exchange(child,list(cmd))
        events.append([name,list(cmd),result])
        return result

    with ExitStack() as stack:
        reader = os.open(path, os.O_RDONLY | os.O_NONBLOCK)
        try:
            device = stack.enter_context(worker(root, SCRIPT, ["slot",reader], (reader,)))
        finally:
            os.close(reader)
        assert exchange(device, ["open",str(root),2]) == "ready"
        assert exchange(meter, ["open",str(root)]) == "ready"

        def op(*cmd):
            return call(device, "slot", *cmd)

        def apply():
            op("apply")
            events.append(["measure", exchange(meter,["sample"])])

        def open_writer(with_holder):
            with ExitStack() as fds:
                fd = os.open(path, os.O_WRONLY | os.O_NONBLOCK)
                fds.callback(os.close,fd)
                same = os.fstat(fd).st_ino == inode
                assert same
                events.append(["attach",same])
                tap, old_holder = -1, None
                if with_holder:
                    feed,tap = os.pipe()
                    fds.callback(os.close,feed)
                    fds.callback(os.close,tap)
                    old_holder = stack.enter_context(worker(root,SCRIPT,["holder",fd,feed],(fd,feed)))
                passed = (fd,tap) if with_holder else (fd,)
                source = stack.enter_context(worker(root,SCRIPT,["writer",fd,tap],passed))
                return source, old_holder

        def release(peer):
            call(peer, "holder", "release")
            assert peer.wait() == 0
            events.append(["holder_exit",peer.returncode])

        previous_holder = None
        parity = 0
        for stage in range(3):
            events.append(["stage",stage])
            assert op("state") == ["free",False,None]
            op("bind")
            retiring = stage < 2
            source,peer = open_writer(retiring and placement == "held")
            # Only the weak rule allows old bytes to reach a newly active binding.
            if stage and policy == "immediate":
                if placement == "held":
                    release(previous_holder)
                assert op("pump")[0] == "accepted"
                apply()
            todo = list(order)
            if stage:
                bits = {l:op("read",l) for l in "XY"}
                todo = [r for r in order if bits[lines[r]] == parity]
            capture_role = stale if stage == 0 else ({"A":"B","B":"A"}[stale])
            for role in todo:
                capture = retiring and placement in ("queued","held") and role == capture_role
                call(source,"writer","send","0"+lines[role],capture)
                if capture and peer is not None:
                    call(peer,"holder","arm")
                assert op("pump")[0] == "accepted"
                if not (retiring and placement == "pending" and role == todo[-1]):
                    apply()
            if retiring:
                if placement == "queued":
                    call(source,"writer","replay")
                source.kill()
                assert source.wait() == -signal.SIGKILL
                events.append(["sigkill",source.returncode])
                op("seal")
                if policy == "drain":
                    if placement == "held":
                        for _ in range(2):
                            assert op("pump") == ["again"]
                            assert op("forget",policy) == "wait"
                        release(peer)
                    if placement in ("queued","held"):
                        assert op("pump")[0] == "discard"
                        assert op("forget",policy) == "wait"
                    assert op("pump") == ["eof"]
                    if placement == "pending":
                        assert op("forget",policy) == "wait"
                        apply()
                assert op("forget",policy) == "free"
                assert op("state") == ["free",False,None]
            events.append(["done",[parents["AB".index(r)] for r in order]])
            previous_holder = peer
            parity ^= 1
        events.append(["end",exchange(meter,["sample"]),exchange(device,["close"])])
        assert exchange(meter,["close"]) == "closed"
    return dict(spec=spec,events=events)


def run(profile):
    out = Path(os.environ.get("X27_REUSE_OUT","build/x27-slot-reuse"))
    out.mkdir(parents=True,exist_ok=True)
    archive=Path(tempfile.mkdtemp(dir=out))/"evidence.jsonl.xz"
    with tempfile.TemporaryDirectory() as tmp, meter_process(tmp,"observer") as meter, \
            lzma.open(archive,"wt",preset=3) as stream:
        for spec in audit.cases(profile):
            with tempfile.TemporaryDirectory(dir=tmp) as root:
                stream.write(wire(trial(Path(root),spec,meter))+"\n")
    print(wire(audit.verify(archive,profile)))


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",required=True,choices=("fast","deep"))
    run(p.parse_args().profile)
