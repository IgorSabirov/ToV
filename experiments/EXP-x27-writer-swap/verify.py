"""Read the event archive without importing the simulator. All checks are per trajectory."""
import argparse
from collections import Counter
import hashlib
from itertools import product
import json
import lzma

OLD, SPARE, READER = "D.1.W", "S/D.1.W", "D.1.R"
WORDS = ("00", "01", "10", "11")
POLICIES = ("cancel", "world", "writer")
SWITCHES = ("same", "swap", "return", "handoff")


def dump(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"))


def check_ledgers(log):
    fc, fd, sc, sd, lost, pc, pd, waste, live, made = log[0]["balance"]
    total_f, total_m, tool_roots = fc+fd+sc+sd+lost, pc+pd+waste+live, live+waste-made
    assert len({e["id"] for e in log}) == len(log)
    for e in log:
        if e["op"] == "external_inflow":
            total_f += e["fuel"]
            total_m += e["precursor"]
        fc, fd, sc, sd, lost, pc, pd, waste, live, made = e["balance"]
        assert min(e["balance"]) >= 0 and fc+fd+sc+sd+lost == total_f
        assert pc+pd+waste+live == total_m and live+waste-made == tool_roots


def only(events, op):
    item, = (e for e in events if e["op"] == op)
    return item


def check_row(row):
    kind, policy, switch, add, delay, slot, first, fresh = (
        row[k] for k in ("kind","policy","switch","add","delay","slot","first","fresh"))
    ready = kind == "ready"
    log, donor = row["events"], row["donor"]
    check_ledgers(log)
    check_ledgers(donor)
    made = only(donor, "make")
    assert (made["used"], made["born"], made["tool"]) == ("root.D.W", OLD, ["D","W",slot,"D",2])
    assert [donor[0]["balance"][i]-made["balance"][i] for i in (1,6)] == [1,1]
    assert only(donor,"store_spare")["qualified"] == SPARE
    assert only(log,"source_off")["source_on"] is False
    tools = {e["born"]:e for e in log if e["op"]=="make" and "born" in e}
    assert tools[READER]["used"] == OLD and tools[OLD]["used"] == "C.1.W"
    pre = [e for e in log if 16 <= e["t"] <= 23]
    assert [e["op"] for e in pre] == ["read","offer","write","read","action","prepare_continuation","write"]
    gate, offer, write, read, old_action, prep, issuance = pre
    assert [e["used"] for e in (gate,write,read,old_action)] == [READER,OLD,READER,OLD]
    assert gate["record"]["id"]=="D.m1" and gate["record"]["parity"] == slot
    assert offer["record"]["bits"] == write["record"]["bits"] == read["record"]["bits"] == first
    assert old_action["read"] == read["id"] and old_action["out"] == first.count("1")%2
    assert prep["parent_action"] == old_action["id"] and prep["parent_record"] == "D.m1"
    origin = "continuation."+old_action["id"]
    assert row["pending_id"] == origin and only(log,"prepare_continuation") == prep
    assert issuance["balance"][1] == 0
    changes = [e for e in log if e["op"] == "exchange"]
    expected = [] if switch=="same" else [(OLD,SPARE)]
    if switch=="return":
        expected.append((SPARE,OLD))
    assert [(e["removed"],e["installed"]) for e in changes] == expected
    assert [(e["installed"],e["removed"]) for e in donor if e["op"]=="exchange"] == expected
    for events in (log,donor):
        for i,e in enumerate(events):
            if e["op"]=="exchange":
                assert e["balance"] == events[i-1]["balance"] and e["slot"] == slot
    installed = expected[-1][1] if expected else OLD
    assert row["installed"] == installed
    topup, = (e for e in log if e["op"]=="external_inflow" and e["t"]>=27)
    assert topup["fuel"]==add and topup["t"]==31+delay and topup["balance"][1]==add
    if ready:
        assert issuance["parent"]==origin and issuance["record"]["id"]=="D.once"
    else:
        assert issuance["failure"] == "no_fuel"
        if policy == "cancel":
            assert only(log,"discard_unwritten")["record"] == origin
        else:
            retained=only(log,"retain")
            assert retained["record"] == origin and retained["holder"] == ("D" if policy=="world" else OLD)
    handoff = [e for e in log if e["op"]=="handoff"]
    if policy=="writer" and switch=="handoff":
        e, = handoff
        assert (e["sender"],e["recipient"],e["record"]) == (OLD,SPARE,origin)
    else:
        assert not handoff
    assert row["retained_on_rack"] == (policy=="writer" and switch=="swap")
    if kind=="clear":
        assert only(log,"clear")["record"]==origin
    if kind=="disable":
        assert only(log,"disable")["tool"]==SPARE
    accessible = (not ready and kind!="clear" and
                  (policy=="world" or (policy=="writer" and switch!="swap")))
    retry_events = [e for e in log if e["t"]==32+delay]
    if accessible:
        retry, commit = retry_events
        assert retry["op"]=="retry" and retry["record"]==origin and retry["same_instance"] is True
        assert commit["op"]=="write"
        if kind=="disable":
            assert commit["failure"]=="no_writer" and row["retry"]=="no_writer"
        else:
            assert commit["used"]==installed and commit["parent"]==origin
            assert commit["record"] == dict(gate["record"],id="D.once")
            assert commit["balance"][1]==add-1 and row["retry"]=="written"
    else:
        assert not retry_events and row["retry"]=="absent"
    post = [e for e in log if e["t"]>=40+delay]
    if kind=="disable":
        assert not post
        status, reason, fuel = "WAIT_PENDING","no_writer",add
    elif not (ready or accessible):
        assert len(post)==1 and post[0]["op"]=="read" and post[0]["failure"]=="no_local_record"
        status, reason, fuel = "REQUEST_REFUSED","no_local_record",add
    elif add==1:
        assert len(post)==1 and post[0]["failure"]=="no_fuel" and row["memory"]=="D.once"
        status, reason, fuel = "RESOURCE_EXHAUSTED","no_fuel",0
    else:
        assert [e["op"] for e in post] == ["read","offer","write","read","action"]
        basis, offer, write, read, act = post
        assert basis["used"]==READER and basis["record"] == dict(gate["record"],id="D.once")
        assert write["used"]==installed and read["used"]==READER and read["record"]==write["record"]
        assert write["parent"]==offer["record"]["id"] and read["record"]["bits"]==fresh
        if ready or add==5:
            assert act["used"]==installed and act["read"]==read["id"]
            assert act["operands"]==list(map(int,fresh)) and act["out"]==fresh.count("1")%2
            status, reason, fuel = "SUCCESS","ok",0
        else:
            assert act["failure"]=="no_fuel"
            status, reason, fuel = "RESOURCE_EXHAUSTED","no_fuel",0
    assert (row["status"],row["reason"],row["fuel"]) == (status,reason,fuel)
    assert log[-1]["balance"][1] == fuel
    assert row["bit"] == (fresh.count("1")%2 if status=="SUCCESS" else None)
    return hashlib.sha256(dump(pre).encode()).hexdigest()


def matrix(fast):
    arms = [("main",p,s,a) for p,s,a in product(POLICIES,SWITCHES,(1,4,5))]
    arms += [("ready","cancel",s,4) for s in ("same","swap")]
    arms += [(kind,"world","swap",5) for kind in ("clear","disable")]
    for arm in arms:
        for delay,slot,first,fresh in product((0,) if fast else (0,12),(0,1),
                          ("10",) if fast else WORDS, ("01",) if fast else WORDS):
            yield (*arm,delay,slot,first,fresh)


def audit(path, fast=False):
    keys, prefixes, tally, counts = set(), {}, Counter(), Counter()
    with lzma.open(path, "rt") as stream:
        for line in stream:
            row = json.loads(line)
            key = tuple(row[k] for k in ("kind","policy","switch","add","delay","slot","first","fresh"))
            assert key not in keys
            keys.add(key)
            prefix = check_row(row)
            pkey = (row["kind"]=="ready",row["slot"],row["first"])
            assert prefix == prefixes.setdefault(pkey,prefix)
            counts[row["kind"]]+=1
            tally["/".join(map(str,key[:4]+(row["retry"],row["status"])))]+=1
    assert keys == set(matrix(fast))
    return dict(rows=len(keys), counts=dict(counts), cells=dict(tally), prefix_groups=len(prefixes))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive")
    parser.add_argument("--fast",action="store_true")
    args = parser.parse_args()
    print(dump(audit(args.archive,args.fast)))
