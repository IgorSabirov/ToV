"""Stop W at live barriers, keep the external reader alive, and start a new interpreter."""
import argparse
from contextlib import closing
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

from store_once import account,connect,initialize,wire
import verify_once

HERE=Path(__file__).resolve().parent
ARCHIVE=HERE.parents[1]/"results/RUN-20261130-cfb17f1d5672/evidence.jsonl.xz"
RULES=("split","joint")
CUTS=("none","before","middle","after")


def sources():
    selected=[]
    with lzma.open(ARCHIVE,"rt") as stream:
        for row in map(json.loads,stream):
            if row["type"]!="producer":
                continue
            p=row["witness"]
            word,first,serial,_,budget=p["input"]
            if budget==6:
                ref,buf=json.loads(row["ref"]),json.loads(row["buf"])
                assert "continuation."+ref["parent_action"]==buf["id"]
                selected.append(dict(word=word,first=first,rep=row["replica"],serial=serial,
                                     state=p["state"],ref=row["ref"],buf=row["buf"]))
    assert len(selected)==32
    return selected


def ask(recipient,command):
    recipient.stdin.write(wire(command)+"\n")
    recipient.stdin.flush()
    response=recipient.stdout.readline()
    if not response:
        raise RuntimeError("recipient stopped")
    return json.loads(response)


def snapshot(dbpath,recipient):
    seen=ask(recipient,["sample"])
    with closing(connect(dbpath,readonly=True)) as db:
        return dict(observer=seen,account=account(db))


def launch(directory,rule,cut,number,dbpath,recipient):
    with subprocess.Popen([sys.executable,"-I","-B",str(HERE/"attempt.py"),rule,cut,str(number)],
                          cwd=directory,stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE,text=True) as proc:
        line=proc.stdout.readline()
        if not line:
            raise RuntimeError(proc.stderr.read())
        event=json.loads(line)
        if event["kind"]=="barrier":
            assert cut!="none" and event["stage"]==cut
            live=snapshot(dbpath,recipient)
            proc.kill()
            proc.communicate()
            assert proc.returncode==-signal.SIGKILL
            dead=snapshot(dbpath,recipient)
            return dict(number=number,event=event,exit=proc.returncode,at_barrier=live,after_kill=dead)
        out,err=proc.communicate()
        assert proc.returncode==0 and not out and not err and event["kind"]=="done"
        return dict(number=number,event=event,exit=0)


def trial(src,rule,cut,budget,recipient,work):
    with tempfile.TemporaryDirectory(dir=work) as path:
        directory=Path(path)
        dbpath=directory/"D.sqlite"
        for role in ("ref","buf"):
            cell=directory/("D."+role)
            cell.write_text(src[role])
            cell.chmod(0o444)
        (directory/"apparatus.json").write_text(wire(dict(state=src["state"],slot=src["word"].count("1")%2)))
        initialize(dbpath,budget)
        assert ask(recipient,["open",str(dbpath)])=="ready"
        start=snapshot(dbpath,recipient)
        first=launch(directory,rule,cut,1,dbpath,recipient)
        attempts=[first]
        if first["exit"]==-signal.SIGKILL:
            attempts.append(launch(directory,rule,"none",2,dbpath,recipient))
        final=snapshot(dbpath,recipient)
        assert ask(recipient,["close"])=="closed"
        return dict(type="trial",serial=src["serial"],rule=rule,cut=cut,budget=budget,
                    start=start,attempts=attempts,final=final)


def run(profile):
    pilot=profile!="deep"
    base=Path(os.environ.get("X27_ONCE_OUT","build/x27-once-restart"))
    base.mkdir(parents=True,exist_ok=True)
    archive=Path(tempfile.mkdtemp(dir=base))/"evidence.jsonl.xz"
    with tempfile.TemporaryDirectory() as work, lzma.open(archive,"wt",preset=2) as out, subprocess.Popen(
            [sys.executable,"-B",str(HERE/"recipient.py")],cwd=work,stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,text=True) as recipient:
        try:
            for src in sources():
                control=src["first"]=="10" and src["rep"]==0 and src["word"] in ("00","01")
                if pilot and not (control and src["word"]=="00"):
                    continue
                out.write(wire(dict(type="source",**src))+"\n")
                budgets=(12,5,6) if pilot else ((12,3,5,6,7) if control else (12,))
                for budget,rule,cut in product(budgets,RULES,CUTS):
                    out.write(wire(trial(src,rule,cut,budget,recipient,work))+"\n")
        finally:
            recipient.stdin.close()
            recipient.wait()
        assert recipient.returncode==0
    result=verify_once.verify(archive,pilot,ARCHIVE)
    return dict(**result,dependencies={"sqlite":sqlite3.sqlite_version},assertions=dict(full_grid=True,external_recipient=True,actual_sigkill=True,
                persistent_fuel=True,visible_before_and_after=True,ack_identity=True),
                artifact=dict(name=archive.name,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
                              bytes=archive.stat().st_size))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","calibrate","deep"),required=True)
    print(wire(run(p.parse_args().profile)))
