"""Observer only. Reconstruct ownership, record versions, costs and the scoring table."""
from dataclasses import dataclass
from itertools import product

TARGET = {"00": 0, "01": 1, "10": 1, "11": 0}


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass
class Audit:
    ownership: dict
    records: dict
    reads: dict
    outputs: dict
    balance: list

    def branch(self):
        return Audit(self.ownership.copy(), self.records.copy(), {}, {}, self.balance.copy())


def verify(events, audit=None):
    for i, e in enumerate(events):
        k, balance = e["op"], e["balance"]
        if i:
            require(events[i-1]["t"] <= e["t"], "time inversion")
        if k == "roots":
            audit = Audit({id_:v[0] for id_,v in e["tools"].items()}, {}, {}, {}, list(balance))
        require(audit is not None, "missing prefix")
        delta = [0]*10
        who = audit.ownership
        successful = "failure" not in e
        if "used" in e and successful:
            owner = "C" if k in ("C.read","send") or (k=="make" and e["born"].startswith("C.")) else "D"
            require(who[e["used"]] == owner, "unavailable apparatus")
        if successful:
            if k == "make":
                id_ = e["born"]
                owner = e["tool"][0]
                require(id_ not in who and e["tool"][3] == owner, "duplicate or foreign birth")
                if owner == "D":
                    require(audit.outputs[e["trigger"]] == e["tool"][2], "assembly routed by wrong action")
                who[id_] = owner
                delta[5+(owner=="D")] = -1
                delta[8] = delta[9] = 1
            if k in ("send","deliver"):
                old, new = ("C","transit") if k=="send" else ("transit","D")
                for id_ in e["moved"]:
                    require(who[id_] == old, "bad transfer")
                    who[id_] = new
            if k in ("make","C.read","send","write","read","action"):
                is_d = k in ("write","read","action") or (k=="make" and e["tool"][0]=="D")
                delta[int(is_d)] = -1
                delta[2+int(is_d)] = 1
            if k == "retire":
                for id_ in e["retired"]:
                    require(who[id_] != "retired", "second retirement")
                    who[id_] = "retired"
                delta[7] = len(e["retired"])
                delta[8] = -len(e["retired"])
            if k == "offer":
                delta[1], delta[4] = -e["loss"], e["loss"]
        # A rejected packet still delivers its two physical devices.
        elif k == "deliver":
            for id_ in e["moved"]:
                require(who[id_] == "transit", "bad device delivery on checksum rejection")
                who[id_] = "D"
        if k == "intervene" and e["memory"]:
            m = e["memory"]
            require(e["mem_parent"] in audit.records, "replacement without parent")
            audit.records[m["id"]] = m
        if k in ("roots","C.read","deliver","write","offer") and isinstance(e.get("record"),dict):
            m = e["record"]
            if k in ("write","C.read"):
                require(audit.records[e["parent"]]["bits"] == m["bits"], "copy changed content")
            audit.records[m["id"]] = m
        if k == "read" and successful:
            r = e["record"]
            require(r == audit.records[r["id"]] and r["id"] in ("D.m1","D.m2","D.next"),
                    "operand did not come from local memory")
            require(r["bits"].count("1") % 2 == r["parity"], "read corrupt memory")
            audit.reads[e["id"]] = (r["id"],list(map(int,r["bits"])))
        if k == "action" and successful:
            require(audit.reads[e["read"]] == (e["record"],e["operands"]), "broken operand chain")
            require(e["out"] == TARGET["".join(map(str,e["operands"]))], "wrong primitive action")
            audit.outputs[e["id"]] = e["out"]
        require([a+b for a,b in zip(audit.balance,delta)] == balance, f"event accounting {e}")
        require(sum(v!="retired" for v in who.values()) == balance[8], "apparatus ledger")
        audit.balance = list(balance)
    return audit


def observe(case, state, branches):
    base = verify(state.log)
    # Independent scoring from the declared cases; the controller never imports this module.
    task = TARGET[case.word]
    a = next(iter(base.outputs.values()),None)
    allowed = case.fault in ("none","D_F7","D_F8","D_P1")
    expected_a = (task ^ (case.memory=="flip")) if allowed else None
    reach = {}
    for (slot, word, loss), events in branches.items():
        observed = verify(events,base.branch())
        got = next(iter(observed.outputs.values()),None)
        expected = (allowed and case.restore and slot == expected_a and case.fault != "D_P1"
                    and {"D_F7": 7, "D_F8": 8}.get(case.fault,9) >= 8+loss)
        reach[slot,word,loss] = got == TARGET[word]
        require(got is None or got == TARGET[word], "fresh task produced wrong bit")
        require(reach[slot,word,loss] == expected, "independent terminal prediction failed")
    require(a == expected_a, "independent first action prediction failed")
    def ready(slot,losses):
        return all(reach[slot,word,loss] for word,loss in product(TARGET,losses))
    read = next((e for e in state.log if e["op"]=="read" and "failure" not in e),{})
    write = next((e for e in state.log if e["op"]=="write" and "failure" not in e),{})
    return dict(case=case.key,arm=case.arm,word=case.word,memory=case.memory,residual=case.residual,
                restore=int(case.restore),delay=case.delay,fault=case.fault,first_action=a,
                first_correct=(None if a is None else int(a==task)), target=task,
                read_record=read.get("record",{}).get("id"),reader=read.get("used"),writer=write.get("used"),
                write_tick=write.get("t"),read_tick=read.get("t"),
                read_bits=read.get("record",{}).get("bits"), first_failure=state.first_failure,
                D_fuel_t13=state.f["D"],D_precursor_t13=state.p["D"],waste_t13=state.waste,
                ready_nominal=int(ready(task,[0])),ready=int(ready(task,[0,1])),
                ready_other=int(ready(1-task,[0,1])),ready_both=int(all(reach.values())),
                second_correct=sum(reach.values()),second_cases=len(reach))
