"""Run one sender, persistent actuator, or independent read-only meter per process."""
import json
import os
from pathlib import Path
import sqlite3
import sys


def wire(value):
    return json.dumps(value,sort_keys=True,separators=(",",":"))


def say(value):
    print(wire(value),flush=True)


def save_state(state):
    with open("D.next","w") as f:
        f.write(wire(state))
        f.flush()
        os.fsync(f.fileno())
    os.replace("D.next","D.json")
    directory=os.open(".",os.O_RDONLY)
    try:
        os.fsync(directory)
    finally:
        os.close(directory)


def sender(mode):
    state=json.loads(Path("D.json").read_bytes())
    assert state["status"]==("ready" if mode=="first" else "waiting")
    assert state["answer"] is None
    if mode=="stop":
        state["status"]="unconfirmed"
        save_state(state)
        say(["done",state["status"],None])
        return
    assert mode in ("first","retry") and state["fuel"]>0
    state["fuel"]-=1
    state["sends"]+=1
    state["status"]="waiting"
    save_state(state)
    say(["deliver",state["ticket"]])
    line=sys.stdin.readline()
    if not line:
        raise RuntimeError("missing actuator acknowledgement")
    answer=json.loads(line)
    assert set(answer)=={"parent","reading"} and answer["parent"]==state["ticket"][1]
    assert type(answer["reading"]) is int and answer["reading"]>0
    state.update(status="confirmed",answer=answer)
    save_state(state)
    say(["done","confirmed",answer])


def initialize(path):
    db=sqlite3.connect(path)
    try:
        assert db.execute("PRAGMA journal_mode=WAL").fetchone()[0]=="wal"
        db.execute("PRAGMA synchronous=FULL")
        db.executescript("""
            CREATE TABLE meter(id INTEGER PRIMARY KEY CHECK(id=1),value INTEGER NOT NULL);
            CREATE TABLE wallet(id INTEGER PRIMARY KEY CHECK(id=1),fuel INTEGER NOT NULL CHECK(fuel>=0));
            CREATE TABLE applied(parent TEXT PRIMARY KEY, ticket TEXT NOT NULL,reading INTEGER NOT NULL);
            INSERT INTO meter VALUES(1,0);
            INSERT INTO wallet VALUES(1,4);
        """)
        db.commit()
    finally:
        db.close()


def apply(db,keyed,ticket):
    number,parent,version,bits,parity=ticket
    assert number==1 and version=="D.once" and bits in ("00","01","10","11")
    assert parity==bits.count("1")%2
    db.execute("BEGIN IMMEDIATE")
    try:
        old=None
        if keyed:
            old=db.execute("SELECT ticket,reading FROM applied WHERE parent=?",(parent,)).fetchone()
        if old is not None:
            assert old[0]==wire(ticket)
            reading=old[1]
        else:
            if db.execute("UPDATE wallet SET fuel=fuel-1 WHERE id=1 AND fuel>0").rowcount!=1:
                raise RuntimeError("actuator fuel exhausted")
            db.execute("UPDATE meter SET value=value+1 WHERE id=1")
            reading=db.execute("SELECT value FROM meter WHERE id=1").fetchone()[0]
            if keyed:
                db.execute("INSERT INTO applied VALUES(?,?,?)",(parent,wire(ticket),reading))
        db.commit()
    except BaseException:
        db.rollback()
        raise
    return dict(parent=parent,reading=reading)


def actuator(mode):
    assert mode in ("plain","keyed")
    db=sqlite3.connect("actuator.sqlite",isolation_level=None)
    try:
        db.execute("PRAGMA synchronous=FULL")
        say("ready")
        for raw in sys.stdin:
            op,ticket=json.loads(raw)
            assert op=="deliver"
            say(apply(db,mode=="keyed",ticket))
    finally:
        db.close()


def observer():
    db=None
    last=0
    for raw in sys.stdin:
        cmd=json.loads(raw)
        if cmd[0]=="open":
            assert db is None
            db=sqlite3.connect(Path(cmd[1]).as_uri()+"?mode=ro",uri=True,isolation_level=None)
            db.execute("PRAGMA query_only=ON")
            last=0
            say("ready")
        elif cmd[0]=="sample":
            reading=db.execute("SELECT value FROM meter WHERE id=1").fetchone()[0]
            assert reading>=last
            say(dict(value=reading,delta=reading-last))
            last=reading
        else:
            assert cmd==["close"]
            db.close()
            db=None
            say("closed")
    assert db is None


if __name__=="__main__":
    role=sys.argv[1]
    if role=="sender":
        sender(sys.argv[2])
    elif role=="actuator":
        actuator(sys.argv[2])
    else:
        assert role=="observer"
        observer()
