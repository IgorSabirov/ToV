"""Test label reuse with a kernel pipe, a held copy and an explicit receiver acknowledgement."""
import argparse
from array import array
from contextlib import ExitStack
import fcntl
import json
import lzma
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import termios

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "EXP-x27-generation-wrap"))
from run_wrap import exchange, process, read, reply, wire
from run_address import process as original_process
import verify_drain as audit


class OldLane:
    def __init__(self, stack, events, probe, extra_writer):
        self.events = events
        self.probe = probe
        reader, writer = os.pipe()
        self.reader = stack.enter_context(os.fdopen(reader, "rb", buffering=0))
        ack_r, ack_w = os.pipe()
        self.ack_in = stack.enter_context(os.fdopen(ack_r, "rb", buffering=0))
        self.ack_out = stack.enter_context(os.fdopen(ack_w, "wb", buffering=0))
        os.set_blocking(reader, False)
        os.set_blocking(ack_r, False)
        self.extra = stack.enter_context(os.fdopen(os.dup(writer), "wb", buffering=0)) if extra_writer else None
        try:
            self.worker = stack.enter_context(subprocess.Popen(
                [sys.executable, "-I", "-B", str(HERE / "old_writer.py"), str(writer)],
                pass_fds=(writer,), stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                stderr=subprocess.PIPE, text=True))
        finally:
            os.close(writer)
        stack.callback(self.terminate)
        self.pending = None
        self.eof = False
        self.joined = False
        self.acked = False
        self.confirmed = False

    def terminate(self):
        if self.worker.poll() is None:
            self.worker.kill()
            self.worker.wait()

    def command(self, *args):
        answer = exchange(self.worker, list(args))
        self.events.append(["writer", list(args), answer])
        return answer

    def finish(self):
        if not self.joined:
            self.command("finish")
            assert self.worker.wait() == 0
            self.joined = True
            self.events.append(["joined"])

    def take(self):
        assert self.pending is None and not self.eof
        data = self.reader.read(2)
        if data is None:
            status = "would_block"
        elif not data:
            self.eof = True
            status = "eof"
        else:
            assert len(data) == 2
            self.pending = data.decode("ascii")
            status = self.pending
        self.events.append(["take", status])

    def apply(self):
        assert self.pending is not None
        self.probe("old", self.pending)
        self.pending = None

    def drain(self):
        while not self.eof:
            if self.pending is not None:
                self.apply()
            self.take()
            if self.pending is None and not self.eof:
                break

    def acknowledge(self):
        assert self.eof and self.pending is None and not self.acked
        assert self.ack_out.write(b"D") == 1
        self.acked = True
        self.events.append(["ack_sent"])

    def try_reuse(self, policy):
        if policy == "empty":
            queued = array("i", [0])
            fcntl.ioctl(self.reader.fileno(), termios.FIONREAD, queued, True)
            evidence = queued[0]
            allowed = evidence == 0
        else:
            if self.ack_in.read(1) == b"D":
                self.confirmed = True
            evidence = [self.joined, self.confirmed]
            allowed = all(evidence)
        self.events.append(["admit", evidence, allowed])
        return allowed


def trial(tmp, pair, mapping, queue, policy, place, role, prefix, device, meter):
    parents = [pair[i]["ticket"][1] for i in (0, 1)]
    line = dict(zip("AB", mapping))
    jobs = {r:dict(role=r,parent=parents[i],line=line[r],D_fuel=pair[i]["fuel"]-1)
            for i,r in enumerate("AB")}
    with tempfile.TemporaryDirectory(dir=tmp) as directory, ExitStack() as stack:
        controller = Path(directory)/"controller"
        controller.mkdir()
        state = controller/"D.json"
        state.write_text(wire(dict(generation=1,modulus=2,jobs=[jobs[r] for r in queue],completed=[],done=[])))
        assert exchange(device, ["open",directory,2]) == "ready"
        assert exchange(meter, ["open",directory]) == "ready"
        events = []
        generation = 1

        def deliver(source, packet):
            ack = exchange(device, ["deliver",packet])
            measured = exchange(meter, ["sample"])
            events.append(["deliver",generation,source,packet,ack,measured])
            return ack

        lane = OldLane(stack, events, deliver, place == "extra_writer")

        def prepare_reuse():
            assert lane.command("seal") == "sealed"
            assert lane.command("send","0X",False) == "sealed"
            if place in ("fifo","pending"):
                assert lane.command("release") == "released"
            if place != "held":
                lane.finish()
            if place == "pending":
                lane.take()
            if policy == "empty":
                if not lane.try_reuse(policy):
                    lane.take()
                    assert lane.try_reuse(policy)
                return
            if place in ("held","fifo","pending"):
                assert not lane.try_reuse(policy)
            lane.finish()
            lane.drain()
            if place == "extra_writer":
                for _ in range(3):
                    assert not lane.try_reuse(policy)
                lane.extra.close()
                events.append(["extra_closed"])
                lane.drain()
            if place == "missing_ack":
                for _ in range(3):
                    assert not lane.try_reuse(policy)
            lane.acknowledge()
            assert lane.try_reuse(policy)

        with process(controller,"first",prefix) as old:
            while True:
                msg = read(old)
                if msg[0] == "send":
                    packet = msg[1]
                    if generation == 1:
                        retain = role != "-" and packet[1] == line[role]
                        assert lane.command("send",packet,retain) == ("captured" if retain else "sent")
                        lane.take()
                        lane.apply()
                        ack = "emitted"
                    else:
                        ack = deliver("current",packet)
                    reply(old,ack)
                elif msg[0] == "handoff":
                    record = json.loads(state.read_bytes())
                    assert record["done"] == msg[1] == [jobs[r]["parent"]+"@"+str(generation) for r in queue]
                    if generation == 2:
                        prepare_reuse()
                    assert exchange(device,["advance"]) == "opened"
                    events.append(["advance",generation,record])
                    generation += 1
                    reply(old,"opened")
                else:
                    assert msg == ["barrier"] and generation == 3
                    if policy == "empty":
                        lane.finish()
                        lane.drain()
                        assert lane.eof and lane.pending is None
                    old.kill()
                    assert old.wait() == -signal.SIGKILL
                    events.append(["killed",old.returncode])
                    break
        boundary = state.read_text()
        with process(controller,"resume") as new:
            while True:
                msg = read(new)
                if msg[0] == "done":
                    assert new.wait() == 0
                    break
                if msg[0] == "send":
                    ack = deliver("current",msg[1])
                elif msg[0] == "read":
                    ack = exchange(device,msg)
                    events.append(["read",msg[1],ack])
                else:
                    assert msg[0] == "plan"
                    events.append(msg)
                    ack = "go"
                reply(new,ack)
        final = state.read_text()
        end = exchange(meter,["sample"])
        ledger = exchange(device,["close"])
        assert exchange(meter,["close"]) == "closed"
    return dict(parents=parents,mapping=mapping,queue=queue,policy=policy,place=place,role=role,prefix=prefix,
                events=events,boundary=boundary,final=final,end=end,output=ledger)


def run(profile):
    output = Path(os.environ.get("X27_DRAIN_OUT","build/x27-drain"))
    output.mkdir(parents=True,exist_ok=True)
    archive = Path(tempfile.mkdtemp(dir=output))/"evidence.jsonl.xz"
    with tempfile.TemporaryDirectory() as tmp, process(tmp,"device") as device, \
            original_process(tmp,"observer") as meter, lzma.open(archive,"wt",preset=3) as f:
        for spec in audit.cases(profile):
            f.write(wire(trial(tmp,*spec,device,meter))+"\n")
    print(wire(audit.verify(archive,profile)))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--profile", required=True, choices=("fast","deep"))
    run(p.parse_args().profile)
