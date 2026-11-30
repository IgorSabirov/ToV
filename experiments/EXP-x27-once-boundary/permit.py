"""Single-attempt local work and issuance on actual U010 tools and ledgers."""
from copy import deepcopy
from functools import lru_cache
from typing import NamedTuple

import bench

u = bench.u


class Receipt(NamedTuple):
    answer: int | None
    status: str
    reason: str
    issue: str
    memory: str
    fuel: int
    precursor: int


def stock(w, amount, tick):
    if not amount:
        return
    assert w.f["D"] + amount >= 0
    w.f["D"] += amount
    if amount > 0:
        w.base_f += amount
        w.event(tick,"external_inflow",fuel=amount,precursor=0)
    else:
        w.lost -= amount
        w.event(tick,"fixture_loss",loss=-amount)


def receipt(w, answer, status, reason, issue):
    key = w.memory.id if w.memory else None
    label = key if key in ("D.m1","D.once") else ("empty" if key is None else "job")
    return Receipt(answer,status,reason,issue,label,w.f["D"],w.p["D"])


def request(w, slot, load, word, sequence):
    assert load in (1,2) and word in u.WORDS and w.pending is None
    tick=16+sequence*12
    tag=f"req.{sequence}"
    def failure(answer=None):
        why=w.log[-1]["failure"]
        if w.pending is not None:
            w.event(tick+10,"discard_unwritten",record=w.pending.id,reason_code=why)
            w.pending=None
        if answer is not None:
            return receipt(w,answer,"SUCCESS",why,"ISSUE_FAILED")
        status="RESOURCE_EXHAUSTED" if why=="no_fuel" else "REQUEST_REFUSED"
        return receipt(w,None,status,why,"NOT_REACHED")

    valid={"D.m1"} if load==2 else {"D.m1","D.once"}
    basis=w.read(tick,slot,valid)
    if basis is None:
        return failure()
    if basis.record.parity!=slot:
        w.event(tick+1,"address_check","wrong_address",record=basis.record.id)
        return failure()
    w.pending=u.encode(tag+".in",word)
    w.event(tick+2,"offer",record=w.pending.__dict__)
    version=tag+".local"
    if not w.write(tick+3,slot,version):
        return failure()
    reading=w.read(tick+4,slot,{version})
    if reading is None:
        return failure()
    action=w.action(tick+5,slot,reading)
    if action is None:
        return failure()
    answer,event=action
    assert answer==word.count("1")%2 and reading.record.bits==word
    if basis.record.id=="D.once":
        return receipt(w,answer,"SUCCESS","ok","NOT_DUE")
    w.pending=u.encode("continuation."+event,basis.record.bits)
    w.event(tick+6,"prepare_continuation",parent_action=event,parent_record=basis.record.id)
    if not w.write(tick+7,slot,"D.once"):
        return failure(answer)
    return receipt(w,answer,"SUCCESS","ok","ISSUED")


@lru_cache(None)
def factory(prep,slot):
    base="live" if prep=="live5" else prep
    status,parent=bench.assemble(base,slot)
    assert status=="built" and not parent.source_on
    if prep!="live5":
        return parent
    w=deepcopy(parent)
    stock(w,1,14)
    return w


@lru_cache(None)
def first(prep,slot,load,word):
    w=deepcopy(factory(prep,slot))
    return request(w,slot,load,word,0),w


@lru_cache(None)
def continuation(prep,slot,load,word,energy,add,next_load,fresh):
    _,parent=first(prep,slot,load,word)
    w=deepcopy(parent)
    stock(w,add,27)
    if energy<1:
        return receipt(w,None,"RESOURCE_EXHAUSTED","no_bus_energy","NOT_REACHED")
    return request(w,slot,next_load,fresh,1)
