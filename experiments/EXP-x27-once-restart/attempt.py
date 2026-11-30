"""One W process. A barrier is reached with transactions in their actual live state."""
import json
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
sys.path.append(str(HERE.parent/"EXP-x27-d-ref"))
import apparatus
from store_once import charge,connect,fuel,wire

native=apparatus.previous


def attempt(db,world,rule,cut,number):
    def barrier(name,receipt=None):
        if name==cut:
            print(wire(dict(kind="barrier",stage=name,receipt=receipt,
                       local_fuel=fuel(db),in_transaction=db.in_transaction,trace=world.log)),flush=True)
            sys.stdin.buffer.read(1)
            raise RuntimeError("barrier released without process termination")
    def done(status,stage,receipt=None):
        assert not db.in_transaction
        return dict(kind="done",status=status,stage=stage,receipt=receipt,
                    local_fuel=fuel(db),trace=world.log)

    slot=world.slot
    assert world.find("D","W",slot)==apparatus.swap.SPARE and world.find("D","R",slot)==apparatus.swap.READER
    loaded={}
    for tick,role in [(32,"ref"),(33,"buf")]:
        with open("D."+role,"rb") as cell:
            data,stop=apparatus.read_cell(world,tick,role,cell.fileno())
        db.execute("BEGIN IMMEDIATE")
        paid=charge(db,number,"read_"+role)
        db.commit()
        assert paid==(stop!="RESOURCE_EXHAUSTED") and fuel(db)==world.f["D"]
        if stop:
            return done(stop,"read_"+role)
        loaded[role]=data
    parent=loaded["ref"]["parent_action"]
    record=apparatus.u.Record(**loaded["buf"])
    assert record.valid and record.parity==slot
    if record.id!="continuation."+parent:
        return done("PARENT_MISMATCH","match")
    world.event(34,"match",parent=parent)
    used=db.execute("SELECT receipt.* FROM used JOIN receipt USING(number) WHERE used.parent=?",(parent,)).fetchone()
    if used is not None:
        assert used[1]==parent and used[3:]==(record.bits,record.parity)
        return done("REPLAY","ack",list(used))
    barrier("before")
    db.execute("BEGIN IMMEDIATE")
    world.pending=record
    if not world.write(35,slot,"D.once"):
        db.rollback()
        return done("RESOURCE_EXHAUSTED","publish")
    assert charge(db,number,"publish")
    rec=world.memory
    rid=db.execute("INSERT INTO receipt(parent,version,bits,parity) VALUES(?,?,?,?)",
                   (parent,rec.id,rec.bits,rec.parity)).lastrowid
    result=[rid,parent,rec.id,rec.bits,rec.parity]
    if rule=="split":
        db.commit()
    barrier("middle",result)
    if rule=="split":
        db.execute("BEGIN IMMEDIATE")
    if not charge(db,number,"consume"):
        db.rollback()
        return done("RESOURCE_EXHAUSTED","consume")
    db.execute("INSERT INTO used VALUES(?,?)",(parent,rid))
    db.commit()
    barrier("after",result)
    return done("ISSUED","ack",result)


if __name__=="__main__":
    rule,cut,n=sys.argv[1:]
    assert rule in ("split","joint") and cut in ("none","before","middle","after")
    cfg=json.loads(Path("apparatus.json").read_bytes())
    w=native.restore(native.wire(cfg["state"]))
    w.slot=cfg["slot"]
    db=connect("D.sqlite")
    try:
        initial,current=db.execute("SELECT initial,fuel FROM wallet").fetchone()
        # Mount a view of the persisted budget, including prior debits; no restart inflow.
        w.base_f+=initial
        w.f["D"]=current
        w.spent["D"]+=initial-current
        w.event(28,"mount",attempt=int(n),wallet=current)
        response=attempt(db,w,rule,cut,int(n))
        print(wire(response),flush=True)
    finally:
        db.close()
