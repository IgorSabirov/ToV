"""Exercise identical queues and external output interfaces across an actual SIGKILL."""
import argparse
from contextlib import contextmanager
import hashlib
from itertools import product
import json
import lzma
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile

from instruments import LINES,wire
import verify_address

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]/"results/RUN-20261130-0f6b510a686d/evidence.jsonl.xz"


@contextmanager
def process(cwd,*args):
    with subprocess.Popen([sys.executable,"-I","-B",str(HERE/"instruments.py"),*args],cwd=cwd,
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
                raise RuntimeError(p.stderr.read())


def read(p):
    line=p.stdout.readline()
    if not line:
        raise RuntimeError("instrument stopped: "+p.stderr.read())
    return json.loads(line)


def reply(p,value):
    p.stdin.write(wire(value)+"\n")
    p.stdin.flush()


def exchange(p,message):
    reply(p,message)
    return read(p)


def source_pairs():
    groups={}
    with lzma.open(BASE,"rt") as f:
        for src in map(json.loads,f):
            if src["type"]=="source":
                groups.setdefault((src["word"],src["first"]),{})[src["rep"]]=src
    assert len(groups)==16
    return groups


def execute(cwd,phase,arg,crash,plant,sample):
    path=cwd/"D.json"
    entry=path.read_text()
    events=[]
    with process(cwd,"controller",phase,arg) as p:
        while True:
            msg=read(p)
            op=msg[0]
            if op=="before_journal":
                sample("barrier")
                if crash:
                    assert p.poll() is None
                    p.kill()
                    assert p.wait()==-signal.SIGKILL
                    events.append([msg,None])
                    sample("killed")
                    break
                result="continue"
            elif op=="done":
                assert p.wait()==0
                events.append([msg,None])
                break
            elif op=="plan":
                assert phase=="resume"
                result="go"
            elif op in ("pulse","read_bit","read_sum"):
                assert phase=="resume" or op=="pulse"
                if op!="pulse":
                    assert (op=="read_bit")==(arg=="addressed")
                result=exchange(plant,msg)
                if op=="pulse":
                    sample("pulse")
            else:
                raise ValueError(msg)
            events.append([msg,result])
            reply(p,result)
        return dict(entry=entry,events=events,exit=p.returncode,stored=path.read_text())


def trial(root,pair,mapping,queue,initial,rule,plant,meter):
    jobs={}
    for i,role in enumerate("AB"):
        src=pair[i]
        assert src["fuel"]==8
        jobs[role]=dict(role=role,line=mapping[i],ticket=src["ticket"],registration_F=1,D_fuel=src["fuel"]-1)
    state=dict(jobs=[jobs[role] for role in queue],fuel=6,done=[])
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        cwd=Path(tmp)/"controller"
        outputs=Path(tmp)/"lines"
        cwd.mkdir()
        outputs.mkdir()
        (cwd/"D.json").write_text(wire(state))
        assert exchange(plant,["open",str(outputs)])=="ready"
        assert exchange(meter,["open",str(outputs)])=="ready"
        samples=[]
        def sample(tag):
            samples.append([tag,exchange(meter,["sample"])])
        sample("start")
        crash=rule!="uncut"
        steps=[execute(cwd,"first",initial,crash,plant,sample)]
        if crash:
            steps.append(execute(cwd,"resume",rule,False,plant,sample))
        sample("final")
        assert exchange(meter,["close"])=="closed" and exchange(plant,["close"])=="closed"
    return dict(type="trial",parents=[jobs[role]["ticket"][1] for role in "AB"],mapping=mapping,
                queue=queue,initial=initial,rule=rule,steps=steps,samples=samples)


def run(profile):
    pilot=profile!="deep"
    out=Path(os.environ.get("X27_ADDRESS_OUT","build/x27-addressed-output"))
    out.mkdir(parents=True,exist_ok=True)
    path=Path(tempfile.mkdtemp(dir=out))/"evidence.jsonl.xz"
    with tempfile.TemporaryDirectory() as work,lzma.open(path,"wt",preset=2) as archive,process(work,"output") as plant,process(work,"observer") as meter:
        def emit(r):
            archive.write(wire(r)+"\n")
        for key,pair in source_pairs().items():
            if pilot and key!=("00","10"):
                continue
            for src in pair.values():
                emit(src)
            for mapping,queue in product(("XY","YX"),("AB","BA")):
                for initial,rule in product("AB",("none","first","second","both","addressed")):
                    emit(trial(work,pair,mapping,queue,initial,rule,plant,meter))
                for initial,rule in (("zero","addressed"),("both","addressed"),("both","uncut")):
                    emit(trial(work,pair,mapping,queue,initial,rule,plant,meter))
    result=verify_address.verify(path,pilot,BASE)
    return dict(**result,assertions=dict(complete=True,independent_byte_counts=True,persistent_spending=True,
                 actual_crashes=True,indistinguishable_sum=True,per_parent_once=True),
                artifact=dict(name=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),bytes=path.stat().st_size))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("calibrate","fast","deep"),required=True)
    print(wire(run(p.parse_args().profile)))
