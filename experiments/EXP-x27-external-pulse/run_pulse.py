"""Forward or drop messages outside D, without exposing transport decisions to either device."""
import argparse
from contextlib import ExitStack, closing, contextmanager
import hashlib
from itertools import product
import json
import lzma
import os
from pathlib import Path
import signal
import sqlite3
import subprocess
import sys
import tempfile

from devices import initialize,wire
import verify_pulse

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]/"results/RUN-20261130-1f7e4dfd38d6/evidence.jsonl.xz"


def preparations():
    sources={}
    out=[]
    with lzma.open(BASE,"rt") as stream:
        for r in map(json.loads,stream):
            if r["type"]=="source":
                sources[r["serial"]]=r
            elif (r["rule"],r["cut"],r["budget"])==("joint","none",12):
                src=sources[r["serial"]]
                ticket,=r["final"]["observer"]["rows"]
                assert ticket==r["attempts"][-1]["event"]["receipt"]
                assert r["final"]["account"]["used"]==[[ticket[1],ticket[0]]]
                out.append(dict(serial=src["serial"],word=src["word"],first=src["first"],rep=src["rep"],
                                ticket=ticket,fuel=r["final"]["account"]["fuel"]))
    assert len(out)==len({s["ticket"][1] for s in out})==32
    return out


@contextmanager
def device(cwd,role,*args):
    with subprocess.Popen([sys.executable,"-I","-B",str(HERE/"devices.py"),role,*args],cwd=cwd,
                          stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True) as p:
        try:
            yield p
        finally:
            if p.poll() is None:
                p.stdin.close()
                try:
                    p.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    p.kill()
                    p.wait()
            if p.returncode not in (0,-signal.SIGKILL):
                raise RuntimeError(f"{role}: {p.stderr.read()}")


def read(p):
    line=p.stdout.readline()
    if not line:
        raise RuntimeError(p.stderr.read())
    return json.loads(line)


def exchange(p,message):
    p.stdin.write(wire(message)+"\n")
    p.stdin.flush()
    return read(p)


def kill(p):
    assert p.poll() is None
    p.kill()
    code=p.wait()
    assert code==-signal.SIGKILL
    return code


def send(cwd,mode,route,actuator):
    filename=cwd/"D.json"
    entry=filename.read_text()
    with device(cwd,"sender",mode) as p:
        message=read(p)
        reply=None
        done=None
        if message[0]=="done":
            assert mode=="stop"
            done=message
        else:
            assert message[0]=="deliver"
            if route!="drop_command":
                reply=exchange(actuator,message)
            if route=="deliver":
                done=exchange(p,reply)
        code=p.wait() if done is not None else kill(p)
        assert code==(0 if done is not None else -signal.SIGKILL)
    return dict(mode=mode,route=route,entry=entry,local=filename.read_text(),outgoing=message,
                executor_reply=reply,done=done,exit=code)


def account(path):
    with closing(sqlite3.connect(path.as_uri()+"?mode=ro",uri=True)) as db:
        fuel=db.execute("SELECT fuel FROM wallet WHERE id=1").fetchone()[0]
        saved=db.execute("SELECT parent,ticket,reading FROM applied ORDER BY parent").fetchall()
    return dict(fuel=fuel,saved=saved)


def trial(root,meter,materials,kind,act,cut,policy):
    with tempfile.TemporaryDirectory(dir=root) as temp, ExitStack() as stack:
        cwd=Path(temp)
        plant=cwd/"actuator"
        plant.mkdir()
        db=plant/"actuator.sqlite"
        initialize(db)
        origins=[]
        for i,src in enumerate(materials):
            sender=cwd/f"sender-{i}"
            sender.mkdir()
            state=dict(ticket=src["ticket"],initial=src["fuel"],fuel=src["fuel"],
                       sends=0,status="ready",answer=None)
            (sender/"D.json").write_text(wire(state))
            origins.append(sender)
        assert exchange(meter,["open",str(db)])=="ready"
        def activate():
            p=stack.enter_context(device(plant,"actuator",act))
            assert read(p)=="ready"
            return p
        p=activate()
        samples=[]
        attempts=[]
        def sample(stage):
            samples.append([stage,exchange(meter,["sample"])])
        def issue(index,mode,route):
            attempts.append(send(origins[index],mode,route,p))
            sample("attempt")
        sample("start")
        route={"normal":"deliver","before":"drop_command","after":"drop_ack"}[cut]
        for i in range(len(materials)):
            issue(i,"first",route)
        restart=None
        if cut!="normal":
            restart=kill(p)
            sample("killed")
            p=activate()
            sample("reopened")
            for i in range(len(materials)):
                issue(i,policy,"deliver")
        final=account(db)
        assert exchange(meter,["close"])=="closed"
    return dict(type="trial",kind=kind,serials=[s["serial"] for s in materials],actuator=act,
                cut=cut,policy=policy,attempts=attempts,samples=samples,sink_final=final,sink_restart=restart)


def run(profile):
    pilot=profile!="deep"
    sources=preparations()
    if pilot:
        sources=[x for x in sources if x["word"]=="00" and x["first"]=="10"]
    output=Path(os.environ.get("X27_PULSE_OUT","build/x27-external-pulse"))
    output.mkdir(parents=True,exist_ok=True)
    archive=Path(tempfile.mkdtemp(dir=output))/"evidence.jsonl.xz"
    with tempfile.TemporaryDirectory() as work,lzma.open(archive,"wt",preset=2) as out,device(work,"observer") as meter:
        def emit(row):
            out.write(wire(row)+"\n")
        twins={}
        for s in sources:
            twins.setdefault((s["word"],s["first"]),{})[s["rep"]]=s
            emit(dict(type="source",**s))
        for src in sources:
            for act in ("plain","keyed"):
                emit(trial(work,meter,[src],"normal",act,"normal","none"))
                for cut,policy in product(("before","after"),("stop","retry")):
                    emit(trial(work,meter,[src],"paired",act,cut,policy))
        for group in twins.values():
            for order,act in product(((0,1),(1,0)),("plain","keyed")):
                emit(trial(work,meter,[group[k] for k in order],"two",act,"after","retry"))
    result=verify_pulse.verify(archive,pilot,BASE)
    return dict(**result,assertions=dict(full_grid=True,identical_sender_state=True,measured_pulses=True,
                prior_receipts=True,reset_and_replay=True,independent_parents=True,fuel_accounting=True),
                dependencies=dict(sqlite=sqlite3.sqlite_version),
                artifact=dict(name=archive.name,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),bytes=archive.stat().st_size))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("calibrate","fast","deep"),required=True)
    print(wire(run(parser.parse_args().profile)))
