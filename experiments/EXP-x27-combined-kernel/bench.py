"""Local apparatus boundary and instrumented loads. Cached worlds are read-only templates."""
from copy import deepcopy
from functools import lru_cache
from unittest.mock import patch
from recovery import TimedLoss, u

MODES = {
    "early": ("before_W", "none"), "early_import": ("before_W_import", "none"),
    "live": ("after_W","none"), "disabled": ("after_W_disabled","none"),
    "removed": ("after_W_removed","none"), "scarce": ("after_W","D_P1"),
    "boost": ("after_W","none"),
}
PREPS = ("bare", *MODES)


class Boundary(Exception):
    def __init__(self, world):
        self.world = world


@lru_cache(None)
def cut(prep, bit):
    mode, fault = MODES[prep]
    original = u.World.make
    def stop(w,t,owner,role,slot,operator,trigger):
        if owner=="D" and t==(9 if mode.startswith("before") else 10):
            raise Boundary(w)
        return original(w,t,owner,role,slot,operator,trigger)
    case = u.Case("H2", "0"+str(bit), residual="absent", fault=fault)
    with patch.object(u.World,"make",stop), patch.object(u,"World",lambda c:TimedLoss(c,mode)):
        try:
            u.prepare(case)
        except Boundary as event:
            w = event.world
        else:
            raise ValueError("assembly cut missing")
    assert not w.source_on and all(w.tools["C.1."+r][0]=="retired" for r in ("W","R"))
    assert next(e["out"] for e in w.log if e["op"]=="action") == bit
    if prep=="boost":
        w.f["D"] += 3
        w.base_f += 3
        w.event(10,"external_inflow",fuel=3,precursor=0)
    return w


@lru_cache(None)
def assemble(prep, bit):
    w = deepcopy(cut(prep,bit))
    act = next(e for e in w.log if e["op"]=="action")
    operator = w.find("D","W",bit)
    before = w.ledger()
    tool = u.World.make(w,10,"D","R",bit,operator,act["id"])
    event = w.log[-1]
    if not tool:
        assert before==w.ledger()
        return event["failure"],w
    assert tool=="D.1.R" and event["used"]=="D.1.W"
    assert before[1]-w.f["D"]==before[6]-w.p["D"]==1
    assert next(e for e in w.log if e.get("born")=="D.1.W")["used"]=="C.1.W"
    w.retire()
    assert {k for k,t in w.tools.items() if t[0]!="retired"}=={"D.1.W","D.1.R"}
    return "built",w


@lru_cache(None)
def exercise(prep,slot,address,words,fuel_loss=0):
    status,parent = assemble(prep,slot)
    assert status=="built"
    w=deepcopy(parent)
    w.log=[]
    w.first_failure=None
    w.prefix="q"
    loss=min(fuel_loss,w.f["D"])
    w.f["D"]-=loss
    w.lost+=loss
    w.event(14,"begin",address=address,fuel_loss=loss)
    outputs=[]
    for j,word in enumerate(words):
        t=15+4*j
        version=f"fresh.{j}"
        w.pending=u.encode(version,word)
        w.event(t,"offer",record=w.pending.__dict__,address=address)
        if not w.write(t+1,address,version+".local"):
            break
        reading=w.read(t+2,address,{version+".local"})
        if reading is None:
            break
        ans=w.action(t+3,address,reading)
        if ans is None:
            break
        assert ans[0]==word.count("1")%2 and reading.record.bits==word
        assert [e["used"] for e in w.log[-3:]]==["D.1.W","D.1.R","D.1.W"]
        outputs.append(ans[0])
    reason = w.first_failure[1] if w.first_failure else "success"
    return tuple(outputs),reason,w.f["D"],w.p["D"],w.log
