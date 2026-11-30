"""Native producer and fresh-interpreter receiver. Only fd 0 carries D.buf to the latter."""
import fcntl
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch

EXP = Path(__file__).resolve().parents[1]
sys.path.append(str(EXP / "EXP-x27-writer-swap"))
import swap
from recovery import TimedLoss

u, permit = swap.u, swap.permit
COUNTS = ("f", "p", "spent", "lost", "waste", "created", "base_n", "base_f", "base_m")


def wire(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def public_state(w):
    assert w.source_on is False and w.pending is None and w.residual is None
    return dict({k:getattr(w,k) for k in COUNTS}, tools=w.tools, disabled=sorted(w.disabled),
                memory=vars(w.memory), source_on=False)


def restore(blob):
    # The allowlisted operational state contains the first job, never its admission record.
    cfg = json.loads(blob)
    assert set(cfg)==set(COUNTS)|{"tools","disabled","memory","source_on"}
    w = u.World.__new__(u.World)
    for k in COUNTS:
        setattr(w,k,cfg[k])
    w.tools = {k:tuple(v) for k,v in cfg["tools"].items()}
    w.disabled = set(cfg["disabled"])
    w.source_on = cfg["source_on"]
    assert not w.source_on
    w.memory = u.Record(**cfg["memory"])
    assert w.memory.id=="req.0.local" and w.memory.valid
    w.residual = w.pending = w.first_failure = None
    w.log = []
    w.prefix = "new"
    return w


def produce(source, first, label, payment, budget, fd):
    slot = source.count("1")%2
    with patch.object(u,"World",lambda c:TimedLoss(c,"after_W")):
        w = u.prepare(u.Case("H2",source,residual="absent"))
    assert w.memory.bits==source and w.find("D","W",slot)==swap.OLD
    assert w.find("D","R",slot)==swap.READER and w.f["D"]==4
    w.prefix=label
    rack=swap.donor(slot)
    permit.stock(w,budget-4,14)
    ticket = payment=="prepaid"
    if ticket:
        w.debit("D")
        w.event(15,"buy_store",cost=1)
    native_event = w.event
    with os.fdopen(fd,"wb",closefd=False) as cell:
        def during(t, op, *args, **fields):
            nonlocal ticket
            eid = native_event(t,op,*args,**fields)
            if op=="prepare_continuation":
                writer=w.find("D","W",slot)
                assert writer==swap.OLD and w.pending.id=="continuation."+fields["parent_action"]
                if not ticket and not w.f["D"]:
                    native_event(t,"store","no_fuel",used=writer)
                    return eid
                if not ticket:
                    w.debit("D")
                cell.write(wire(vars(w.pending)).encode())
                cell.flush()
                os.fsync(cell.fileno())
                native_event(t,"store",used=writer, record=vars(w.pending),
                             cost=0 if ticket else 1, redeemed=ticket)
                ticket=False
            return eid
        with patch.object(w,"event",during):
            result=permit.request(w,slot,2,first,0)
    swap.exchange(w,rack,slot,swap.OLD,swap.SPARE,27)
    return dict(input=[source,first,label,payment,budget], result=result._asdict(),
                unused_ticket=ticket, state=public_state(w), events=w.log, donor=rack.log)


def receive_case(blob, slot, fresh, add):
    w=restore(blob)
    assert w.find("D","W",slot)==swap.SPARE and w.find("D","R",slot)==swap.READER
    w.event(28,"restore")
    permit.stock(w,add,31)
    w.debit("D")  # all declared supplies have at least 1F
    os.lseek(0,0,os.SEEK_SET)
    with os.fdopen(0,"rb",closefd=False) as cell:
        raw=cell.read()
    if not raw:
        w.event(32,"load_buf","empty",used=swap.SPARE)
        status="EMPTY"
        bit=None
    else:
        record=u.Record(**json.loads(raw))
        assert record.bits in u.WORDS and record.valid and record.parity==slot
        w.pending=record
        w.event(32,"load_buf",used=swap.SPARE,record=vars(record))
        if w.write(33,slot,"D.once"):
            result=permit.request(w,slot,1,fresh,2)
            status,bit=result.status,result.answer
        else:
            status,bit="ISSUE_FAILED",None
    return dict(fresh=fresh,add=add,status=status,bit=bit,fuel=w.f["D"],events=w.log)


def receive(blob):
    cfg=json.loads(blob)
    assert set(cfg)=={"state","slot","fresh","doses"}
    assert fcntl.fcntl(0,fcntl.F_GETFL) & os.O_ACCMODE == os.O_RDONLY
    # After imports and argument decoding, the receiver can open only its inherited
    # carrier fd via fdopen. The public state and all probe inputs are already in memory.
    def audit(event,args):
        if event=="open" and args[0]!=0:
            raise PermissionError("unexpected receiver input")
        if event.startswith(("socket.","subprocess.","os.exec","os.spawn","ctypes.")):
            raise PermissionError("unexpected receiver operation")
    sys.addaudithook(audit)
    public=wire(cfg["state"])
    return [receive_case(public,cfg["slot"],fresh,add)
            for fresh in cfg["fresh"] for add in cfg["doses"]]


if __name__=="__main__":
    if sys.argv[1]=="produce":
        out=produce(*json.load(sys.stdin),int(sys.argv[2]))
    else:
        assert sys.argv[1]=="receive"
        out=receive(sys.argv[2])
    print(wire(out))
