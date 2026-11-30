"""Separate controller, output device and independent read-only observer."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import sys

sys.path.append(str(Path(__file__).resolve().parents[1]/"EXP-x27-external-pulse"))
from devices import wire, save_state

LINES=("X","Y")
MARK=b"\x01"


def say(value):
    print(wire(value),flush=True)


def ask(message):
    say(message)
    raw=sys.stdin.readline()
    if not raw:
        raise RuntimeError("incomplete instrument exchange")
    return json.loads(raw)


def charge(state):
    assert state["fuel"]>0
    state["fuel"]-=1
    save_state(state)


def controller(phase,arg):
    state=json.loads(Path("D.json").read_bytes())
    jobs=state["jobs"]
    assert state["done"]==[] and len(jobs)==2
    seen=[]
    if phase=="resume":
        if arg=="addressed":
            bits={}
            for line in LINES:
                charge(state)
                bits[line]=ask(["read_bit",line])
                assert bits[line] in (0,1)
            seen=[j for j in jobs if bits[j["line"]]==1]
            todo=[j for j in jobs if bits[j["line"]]==0]
        else:
            charge(state)
            total=ask(["read_sum"])
            assert total==1
            todo={"none":[],"first":jobs[:1],"second":jobs[1:],"both":jobs}[arg]
        assert ask(["plan",[j["ticket"][1] for j in seen],[j["ticket"][1] for j in todo]])=="go"
    else:
        assert phase=="first"
        todo=jobs if arg=="both" else [j for j in jobs if j["role"]==arg]
        assert len(todo)=={"both":2,"zero":0,"A":1,"B":1}[arg]
    for job in todo:
        charge(state)
        assert ask(["pulse",job["line"]])=="emitted"
    if phase=="first":
        # The normal path saves all completed IDs after the output batch. SIGKILL
        # at this barrier removes the volatile list of targets before that write.
        assert ask(["before_journal"])=="continue"
    completed={j["ticket"][1] for j in seen+todo}
    state["done"]=[j["ticket"][1] for j in jobs if j["ticket"][1] in completed]
    save_state(state)
    say(["done",state["done"]])


def output_device():
    stack=ExitStack()
    files={}
    try:
        for raw in sys.stdin:
            msg=json.loads(raw)
            op=msg[0]
            if op=="open":
                assert not files
                files={line:stack.enter_context(open(Path(msg[1])/line,"a+b",buffering=0)) for line in LINES}
                say("ready")
            elif op=="pulse":
                line=msg[1]
                assert files[line].write(MARK)==1
                os.fsync(files[line].fileno())
                say("emitted")
            elif op=="read_sum":
                say(sum(os.fstat(f.fileno()).st_size for f in files.values()))
            elif op=="read_bit":
                say(int(bool(os.pread(files[msg[1]].fileno(),1,0))))
            else:
                assert msg==["close"]
                stack.close()
                files={}
                say("closed")
    finally:
        stack.close()


def independent_meter():
    stack=ExitStack()
    files={}
    try:
        for raw in sys.stdin:
            msg=json.loads(raw)
            if msg[0]=="open":
                assert not files
                files={line:stack.enter_context(open(Path(msg[1])/line,"rb",buffering=0)) for line in LINES}
                counts={line:0 for line in LINES}
                say("ready")
            elif msg==["sample"]:
                delta={}
                for line,f in files.items():
                    data=f.read()
                    assert data==MARK*len(data)
                    delta[line]=len(data)
                    counts[line]+=len(data)
                say(dict(counts=counts,delta=delta))
            else:
                assert msg==["close"]
                stack.close()
                files={}
                say("closed")
    finally:
        stack.close()


if __name__=="__main__":
    role=sys.argv[1]
    if role=="controller":
        controller(*sys.argv[2:])
    elif role=="output":
        output_device()
    else:
        assert role=="observer"
        independent_meter()
