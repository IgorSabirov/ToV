"""Two independent D cells across an actual process boundary; native U010 operations."""
import fcntl
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch

sys.path.append(str(Path(__file__).resolve().parents[1] / "EXP-x27-d-buffer"))
import worker as previous

u, swap, permit = previous.u, previous.swap, previous.permit


def produce(prep, buf_fd, ref_fd):
    source, first, serial, budget = prep
    action = u.World.action
    with os.fdopen(ref_fd, "wb", closefd=False) as ref:
        def with_reference(w, tick, slot, reading):
            result = action(w, tick, slot, reading)
            if tick == 21 and result is not None:
                _, actual_event = result
                writer = w.find("D","W",slot)
                assert writer == swap.OLD and w.pending is None
                if w.f["D"]:
                    w.debit("D")
                    ref.write(previous.wire({"parent_action":actual_event}).encode())
                    ref.flush()
                    os.fsync(ref.fileno())
                    w.event(tick,"store_ref",used=writer,parent_action=actual_event)
                else:
                    w.event(tick,"store_ref","no_fuel",used=writer)
            return result
        with patch.object(u.World,"action",with_reference):
            return previous.produce(source,first,serial,"late",budget,buf_fd)


def read_cell(w, tick, role, fd):
    op = "load_"+role
    if not w.f["D"]:
        w.event(tick,op,"no_fuel",used=swap.SPARE)
        return None, "RESOURCE_EXHAUSTED"
    w.debit("D")
    os.lseek(fd,0,os.SEEK_SET)
    with os.fdopen(fd,"rb",closefd=False) as stream:
        raw = stream.read()
    if not raw:
        w.event(tick,op,"empty",used=swap.SPARE)
        return None, role.upper()+"_EMPTY"
    data = json.loads(raw)
    w.event(tick,op,used=swap.SPARE,data=data)
    return data, None


def resume(w, slot, fresh, ref_fd):
    ref, stop = read_cell(w,32,"ref",ref_fd)
    if stop:
        return stop,None
    buf, stop = read_cell(w,33,"buf",0)
    if stop:
        return stop,None
    assert set(ref)=={"parent_action"}
    record = u.Record(**buf)
    assert record.valid and record.bits in u.WORDS and record.parity==slot
    prefix = "continuation."
    assert record.id.startswith(prefix)
    actual, expected = record.id[len(prefix):], ref["parent_action"]
    if actual != expected:
        w.event(34,"match","parent_mismatch",actual=actual,expected=expected)
        return "PARENT_MISMATCH",None
    w.event(34,"match",actual=actual,expected=expected)
    w.pending = record
    if not w.write(35,slot,"D.once"):
        return "ISSUE_FAILED",None
    result = permit.request(w,slot,1,fresh,2)
    return result.status,result.answer


def receive(config, ref_fd):
    assert set(config)=={"state","slot","fresh","doses"} and ref_fd>2
    for fd in (0,ref_fd):
        assert (fcntl.fcntl(fd,fcntl.F_GETFL) & os.O_ACCMODE)==os.O_RDONLY
    assert os.fstat(0).st_ino != os.fstat(ref_fd).st_ino
    def restrict(event,args):
        if event=="open" and args[0] not in (0,ref_fd):
            raise PermissionError("unregistered receiver input")
        if event.startswith(("socket.","subprocess.","os.exec","os.spawn","ctypes.")):
            raise PermissionError("unregistered receiver operation")
    sys.addaudithook(restrict)
    blob = previous.wire(config["state"])
    rows = []
    for fresh in config["fresh"]:
        for add in config["doses"]:
            w = previous.restore(blob)
            slot=config["slot"]
            assert w.find("D","W",slot)==swap.SPARE and w.find("D","R",slot)==swap.READER
            w.event(28,"restore")
            permit.stock(w,add,31)
            status,bit=resume(w,slot,fresh,ref_fd)
            rows.append(dict(fresh=fresh,add=add,status=status,bit=bit,fuel=w.f["D"],events=w.log))
    return rows


if __name__=="__main__":
    if sys.argv[1]=="produce":
        result=produce(json.load(sys.stdin),int(sys.argv[2]),int(sys.argv[3]))
    else:
        assert sys.argv[1]=="receive"
        result=receive(json.loads(sys.argv[2]),int(sys.argv[3]))
    print(previous.wire(result))
