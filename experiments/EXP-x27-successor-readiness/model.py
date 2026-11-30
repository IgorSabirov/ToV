"""Finite U010 transition rules. The controller receives local records and tools only."""
from dataclasses import dataclass
from itertools import product

WORDS = ("00", "01", "10", "11")
FAULTS = ("write_off", "read_off", "reader_disabled", "erased", "wire_parity",
          "memory_parity", "no_contact", "C_F3", "production_off", "D_F7",
          "D_F8", "D_P1", "timeout")


@dataclass(frozen=True)
class Case:
    arm: str
    word: str
    memory: str = "original"
    residual: str = "original"
    restore: bool = True
    delay: int = 0
    fault: str = "none"

    @property
    def key(self):
        return "/".join(map(str, (self.arm, self.word, self.memory, self.residual,
                                  int(self.restore), self.delay, self.fault)))


def cases():
    for args in product(("H1", "H2"), WORDS, ("original", "flip"),
                        ("original", "flip", "absent"), (False, True), (0, 2)):
        yield Case(*args)
    for fault, word in product(FAULTS, WORDS):
        yield Case("H2", word, delay=6 if fault == "timeout" else 0, fault=fault)


@dataclass(frozen=True)
class Record:
    id: str
    bits: str
    parity: int

    @property
    def valid(self):
        return self.parity == self.bits.count("1") % 2


def encode(id_, bits):
    return Record(id_, bits, bits.count("1") % 2)


def alter(record, mode, version):
    if mode == "flip":
        return encode(version, str(1 - int(record.bits[0])) + record.bits[1])
    return Record(version, record.bits, 1 - record.parity)


@dataclass(frozen=True)
class Reading:
    event: str
    record: Record


class World:
    def __init__(self, case):
        self.f = {"C": 3 if case.fault == "C_F3" else 4,
                  "D": {"D_F7": 7, "D_F8": 8}.get(case.fault, 9)}
        self.p = {"C": 2, "D": 1 if case.fault == "D_P1" else 2}
        self.spent = {"C": 0, "D": 0}
        self.lost = self.waste = 0
        self.tools = {}
        self.created = 0
        self.log = []
        self.prefix = "p"
        self.source_on = True
        self.pending = self.memory = self.residual = None
        self.first_failure = None
        self.disabled = set()
        for who, roles in (("C", ("W", "R", "port")), ("D", ("port",))):
            for role in roles:
                self.tools[f"root.{who}.{role}"] = (who, role, "initial", "root", 0)
        if case.arm == "H1":
            for role in ("W", "R"):
                self.tools[f"root.D.{role}"] = ("D", role, "initial", "root", 0)
        self.base_n = len(self.tools)
        self.base_f = sum(self.f.values())
        self.base_m = sum(self.p.values()) + self.base_n
        self.event(0, "roots", tools=dict(self.tools), record=encode("C.source",case.word).__dict__)

    def ledger(self):
        return [self.f["C"], self.f["D"], self.spent["C"], self.spent["D"], self.lost,
                self.p["C"], self.p["D"], self.waste,
                sum(t[0] != "retired" for t in self.tools.values()), self.created]

    def event(self, t, kind, reason=None, **fields):
        balance = self.ledger()
        fc, fd, sc, sd, lost, pc, pd, waste, live, made = balance
        if (min(balance) < 0 or fc+fd+sc+sd+lost != self.base_f or
                pc+pd+waste+live != self.base_m or self.base_n+made != live+waste):
            raise ArithmeticError((kind, balance))
        eid = f"{self.prefix}:{len(self.log)}"
        row = dict(id=eid, t=t, op=kind, balance=balance, **fields)
        if reason:
            row["failure"] = reason
            if self.first_failure is None:
                self.first_failure = [eid, reason]
        self.log.append(row)
        return eid

    def find(self, owner, role, slot):
        return next((id_ for id_, tool in self.tools.items()
                     if tool[:3] == (owner, role, slot) and id_ not in self.disabled), None)

    def debit(self, owner):
        self.f[owner] -= 1
        self.spent[owner] += 1

    def make(self, t, owner, role, slot, operator, trigger):
        id_ = f"{owner}.1.{role}"
        if not operator or self.tools[operator][:2] != (owner, "W"):
            reason = "no_manipulator"
        elif self.p[owner] < 1 or self.f[owner] < 1:
            reason = "no_precursor" if self.p[owner] < 1 else "no_fuel"
        else:
            if id_ in self.tools:
                raise ValueError("duplicate tool identity")
            self.debit(owner)
            self.p[owner] -= 1
            self.tools[id_] = (owner, role, slot, owner, 1 if owner == "C" else 2)
            self.created += 1
            self.event(t, "make", used=operator, born=id_, tool=self.tools[id_],
                       inputs=[f"{owner}.F", f"{owner}.P"], trigger=trigger)
            return id_
        self.event(t, "make", reason, role=role, used=operator, trigger=trigger)
        return None

    def move(self, ids, old, new):
        for id_ in ids:
            owner, role, slot, creator, generation = self.tools[id_]
            if owner != old:
                raise ValueError("transfer by non-owner")
            self.tools[id_] = (new, role, slot, creator, generation)

    def write(self, t, slot, version, enabled=True):
        tool = self.find("D", "W", slot)
        reason = None
        if not enabled:
            reason = "write_off"
        elif self.pending is None:
            reason = "no_pending"
        elif not self.pending.valid:
            reason = "bad_checksum"
        elif tool is None:
            reason = "no_writer"
        elif self.f["D"] < 1:
            reason = "no_fuel"
        if reason:
            self.event(t, "write", reason, slot=slot)
            return False
        self.debit("D")
        self.memory = Record(version, self.pending.bits, self.pending.parity)
        self.event(t, "write", used=tool, parent=self.pending.id, record=self.memory.__dict__)
        self.pending = None
        return True

    def read(self, t, slot, expected_version, enabled=True):
        tool = self.find("D", "R", slot)
        reason = None
        if not enabled:
            reason = "read_off"
        elif tool is None:
            reason = "no_reader"
        elif self.memory is None or self.memory.id not in expected_version:
            reason = "no_local_record"
        elif not self.memory.valid:
            reason = "bad_checksum"
        elif self.f["D"] < 1:
            reason = "no_fuel"
        if reason:
            self.event(t, "read", reason, slot=slot)
            return None
        self.debit("D")
        eid = self.event(t, "read", used=tool, record=self.memory.__dict__)
        return Reading(eid, self.memory)

    def action(self, t, slot, reading):
        tool = self.find("D", "W", slot)
        if not reading or not tool or self.f["D"] < 1:
            reason = "no_read" if not reading else ("no_writer" if not tool else "no_fuel")
            self.event(t, "action", reason, slot=slot)
            return None
        self.debit("D")
        a, b = map(int, reading.record.bits)
        answer = a ^ b
        eid = self.event(t, "action", used=tool, read=reading.event,
                         record=reading.record.id, operands=[a,b], out=answer)
        return answer, eid

    def retire(self):
        retired = [id_ for id_, tool in self.tools.items() if tool[2] == "initial"]
        for id_ in retired:
            self.move([id_], self.tools[id_][0], "retired")
        self.waste += len(retired)
        self.event(13, "retire", retired=retired)


def prepare(case):
    w = World(case)
    ids = []
    if case.arm == "H2":
        if case.fault == "production_off":
            w.event(0, "production_off", "production_off")
        else:
            for role in ("W","R"):
                tool = w.make(0, "C", role, "initial", w.find("C","W","initial"), "boot_C")
                if tool:
                    ids.append(tool)
    source = encode("C.source", case.word)
    outbound = None
    if w.f["C"] and w.find("C","R","initial"):
        w.debit("C")
        outbound = Record("C.out", source.bits, source.parity)
        w.event(1,"C.read",used="root.C.R",parent=source.id,record=outbound.__dict__)
    else:
        w.event(1,"C.read","no_source_read")
    if case.fault == "no_contact" or not outbound or w.f["C"] < 1:
        reason = "no_contact" if case.fault == "no_contact" else "no_send_budget"
        w.event(2,"send",reason)
    else:
        w.debit("C")
        w.move(ids,"C","transit")
        w.event(2,"send",used="root.C.port",moved=ids,record=outbound.id)
        w.move(ids,"transit","D")
        received = Record("D.received",outbound.bits,outbound.parity)
        if case.fault == "wire_parity":
            received = alter(received,"parity","D.wire_fault")
        valid = received.valid
        w.event(3,"deliver",None if valid else "bad_wire_checksum",used="root.D.port",
                parent=outbound.id,moved=ids,record=received.__dict__,integrity=valid)
        if valid:
            w.pending = w.residual = received
    w.write(4,"initial","D.m1",case.fault != "write_off")
    w.source_on = False
    w.pending = None
    w.event(5,"source_off",source_on=w.source_on,pending=None)
    old = w.memory
    if old and (case.memory == "flip" or case.fault == "memory_parity"):
        w.memory = alter(old, case.memory if case.fault != "memory_parity" else "parity","D.m2")
    if case.fault == "erased":
        w.memory = None
    if case.residual == "absent":
        w.residual = None
    elif case.residual == "flip" and w.residual:
        w.residual = alter(w.residual,"flip","D.payload2")
    if case.fault == "reader_disabled":
        w.disabled.add("C.1.R")
    w.event(6,"intervene",mem_parent=old.id if old else None,
            memory=w.memory.__dict__ if w.memory else None,
            residual=w.residual.__dict__ if w.residual else None,disabled=sorted(w.disabled))
    answer = None
    if 7+case.delay >= 13:
        w.event(12,"deadline","timeout")
    else:
        reading = w.read(7+case.delay,"initial",{"D.m1","D.m2"},case.fault != "read_off")
        answer = w.action(8+case.delay,"initial",reading)
        if case.restore and answer is not None:
            slot, trigger = answer
            for tick, role in [(9,"W"),(10,"R")]:
                w.make(tick+case.delay,"D",role,slot,w.find("D","W","initial"),trigger)
        else:
            w.event(9+case.delay,"assembly_idle",enabled=case.restore)
    w.retire()
    return w


def probe(parent, slot, word, loss):
    from copy import copy
    w = copy(parent)
    w.tools = parent.tools.copy()
    w.f, w.p, w.spent = parent.f.copy(), parent.p.copy(), parent.spent.copy()
    w.log = []
    w.first_failure = None
    w.prefix = f"{slot}.{word}.{loss}"
    w.pending = encode("job."+w.prefix,word)
    removed = min(loss,w.f["D"])
    w.f["D"] -= removed
    w.lost += removed
    w.event(14,"offer",slot=slot,record=w.pending.__dict__,loss=removed,
            parent=parent.log[-1]["id"])
    w.write(15,slot,"D.next")
    r = w.read(16,slot,{"D.next"})
    w.action(17,slot,r)
    return w
