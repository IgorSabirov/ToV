"""Independent accounting and blinded pair audit. Reads only the archived JSON lines."""
import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import product
import json
import lzma

WORDS=("00","01","10","11")
DOSES=(0,1,2,3,6,7)
OLD,NEW,R="D.1.W","S/D.1.W","D.1.R"
ARMS=("own","buf_same","ref_empty","both_same","buf_other","both_other")


def wire(obj):
    return json.dumps(obj,sort_keys=True,separators=(",",":"))


def one(events,op):
    value,=(e for e in events if e["op"]==op)
    return value


def ledger(events):
    first=events[0]["balance"]
    energy,material,roots=sum(first[:5]),sum(first[5:9]),first[7]+first[8]-first[9]
    assert len({e["id"] for e in events})==len(events)
    prev=first
    for e in events:
        v=e["balance"]
        op=e["op"]
        inflow=e["fuel"] if op=="external_inflow" else 0
        energy+=inflow
        if op=="external_inflow":
            material+=e["precursor"]
        assert min(v)>=0 and sum(v[:5])==energy and sum(v[5:9])==material
        assert v[7]+v[8]-v[9]==roots
        cost=0
        if op in ("read","write","action","store_ref","store","make") and "failure" not in e:
            cost=int(op!="make" or e["tool"][0]=="D")
        if op in ("load_ref","load_buf"):
            cost=int(e.get("failure")!="no_fuel")
        assert v[1]-prev[1]==inflow-cost and v[3]-prev[3]==cost
        prev=v


def previous_pairs(path):
    """Count own/cross pairs at +6F with identical full receiver inputs in #47."""
    cells,groups={},defaultdict(Counter)
    with lzma.open(path,"rt") as stream:
        for line in stream:
            row=json.loads(line)
            if row["type"]=="producer":
                cells[tuple(row["witness"]["input"])]=row["cell"]
            elif row["target"][-1]==5 and row["arm"] in ("own","cross"):
                for q in row["outcomes"]:
                    if q["add"]==6:
                        inputs=(row["public"],cells[tuple(row["source"])],q["fresh"],q["add"])
                        groups[inputs][row["arm"]]+=1
    assert len(groups)==256 and all(v=={"own":1,"cross":1} for v in groups.values())
    return len(groups)


def inspect_producer(row):
    p=row["witness"]
    word,first,serial,payment,budget=p["input"]
    assert payment=="late" and serial==row["serial"]
    log=p["events"]
    ledger(log)
    ledger(p["donor"])
    assert one(log,"source_off")["source_on"] is False
    assert one(log,"deliver")["record"]["bits"]==word
    assert one(p["donor"],"make")["used"]=="root.D.W"
    assert (one(log,"exchange")["removed"],one(log,"exchange")["installed"])==(OLD,NEW)
    work=[e for e in log if 16<=e["t"]<=26]
    assert [e["op"] for e in work]==["read","offer","write","read","action","store_ref",
                                     "prepare_continuation","store","write","discard_unwritten"]
    basis,offer,write,read,act,anchor,prep,store,attempt,discard=work
    slot=word.count("1")%2
    assert basis["used"]==R and basis["record"]==dict(id="D.m1",bits=word,parity=slot)
    assert [write["used"],read["used"],act["used"]]==[OLD,R,OLD]
    assert offer["record"]["bits"]==write["record"]["bits"]==read["record"]["bits"]==first
    assert write["parent"]==offer["record"]["id"] and act["read"]==read["id"]
    assert act["out"]==p["result"]["answer"]==first.count("1")%2
    assert act["balance"][1]==budget-4 and p["result"]["issue"]=="ISSUE_FAILED"
    eid=act["id"]
    assert eid.startswith(serial+":") and eid.split(":")[1].isdigit()
    assert anchor["used"]==OLD and anchor["t"]==act["t"]<prep["t"]
    assert prep["parent_action"]==eid and prep["parent_record"]=="D.m1" and store["used"]==OLD
    ref={"parent_action":eid} if budget>=5 else None
    buf=dict(id="continuation."+eid,bits=word,parity=slot) if budget==6 else None
    if ref:
        assert anchor["parent_action"]==eid
    else:
        assert anchor["failure"]=="no_fuel"
    if buf:
        assert store["record"]==buf and store["cost"]==1
    else:
        assert store["failure"]=="no_fuel"
    assert row["ref"]==(wire(ref) if ref else "") and row["buf"]==(wire(buf) if buf else "")
    assert attempt["failure"]=="no_fuel" and discard["record"]=="continuation."+eid
    state=p["state"]
    assert set(state)==set("f p spent lost waste created base_n base_f base_m tools disabled memory source_on".split())
    assert not state["source_on"] and state["f"]["D"]==0 and state["memory"]==write["record"]
    assert state["tools"][R][:3]==["D","R",slot] and state["tools"][NEW][:3]==["D","W",slot]
    return dict(word=word,first=first,slot=slot,rep=row["replica"],budget=budget,
                eid=eid,ref=ref,buf=buf,state=state)


def inspect_probe(q,ref,buf):
    log=q["events"]
    ledger(log)
    add,fresh=q["add"],q["fresh"]
    assert log[0]["op"]=="restore" and log[0]["balance"][1]==0
    if add:
        assert log[1]["op"]=="external_inflow" and log[1]["fuel"]==add
    steps=iter(log[2:] if add else log[1:])
    def event(op):
        e=next(steps)
        assert e["op"]==op
        return e
    status=None
    bit=None
    fuel=add
    for role,cell in (("ref",ref),("buf",buf)):
        e=event("load_"+role)
        assert e["used"]==NEW
        if fuel==0:
            assert e["failure"]=="no_fuel"
            status="RESOURCE_EXHAUSTED"
            break
        fuel-=1
        if cell is None:
            assert e["failure"]=="empty"
            status=role.upper()+"_EMPTY"
            break
        assert e["data"]==cell
    if status is None:
        m=event("match")
        assert m["actual"]==buf["id"].removeprefix("continuation.") and m["expected"]==ref["parent_action"]
        if m["actual"]!=m["expected"]:
            assert m["failure"]=="parent_mismatch"
            status="PARENT_MISMATCH"
        else:
            assert "failure" not in m
    if status is None:
        w=event("write")
        if fuel==0:
            assert w["failure"]=="no_fuel"
            status="ISSUE_FAILED"
        else:
            fuel-=1
            once=dict(buf,id="D.once")
            assert w["parent"]==buf["id"] and w["record"]==once and w["used"]==NEW
            reading=event("read")
            if fuel==0:
                assert reading["failure"]=="no_fuel"
                status="RESOURCE_EXHAUSTED"
            else:
                assert reading["used"]==R and reading["record"]==once
                offer,w,r,act=(event(op) for op in ("offer","write","read","action"))
                assert w["parent"]==offer["record"]["id"] and offer["record"]["bits"]==fresh
                assert w["used"]==NEW and r["used"]==R and r["record"]==w["record"] and r["record"]["bits"]==fresh
                fuel-=3
                if fuel==0:
                    assert act["failure"]=="no_fuel"
                    status="RESOURCE_EXHAUSTED"
                else:
                    bit=fresh.count("1")%2
                    assert act["used"]==NEW and act["read"]==r["id"] and act["out"]==bit
                    status="SUCCESS"
                    fuel-=1
    assert next(steps,None) is None and log[-1]["balance"][1]==fuel
    assert (q["status"],q["bit"],q["fuel"])==(status,bit,fuel)


def verify(path,pilot=False):
    origins,preparations,receivers,public_groups,joint={},{},set(),{},defaultdict(list)
    counts=Counter()
    trajectories=0
    words=("00","11") if pilot else WORDS
    firsts=("10",) if pilot else WORDS
    freshes=["01"] if pilot else list(WORDS)
    with lzma.open(path,"rt") as stream:
        for line in stream:
            row=json.loads(line)
            if row["type"]=="producer":
                serial=row["serial"]
                v=inspect_producer(row)
                key=(v["word"],v["first"],v["rep"],v["budget"])
                assert serial not in origins and key not in preparations
                origins[serial]=v
                preparations[key]=serial
                continue
            assert row["type"]=="receiver"
            target,arm=row["target"],row["arm"]
            assert (target,arm) not in receivers
            receivers.add((target,arm))
            v=origins[target]
            word,first,rep,budget=(v[k] for k in ("word","first","rep","budget"))
            complement="".join("1" if x=="0" else "0" for x in word)
            same=preparations[word,first,1-rep,budget]
            other=preparations[complement,first,rep,budget]
            ports={"own":(target,target),"buf_same":(same,target),"ref_empty":(target,None),
                   "both_same":(same,same),"buf_other":(other,target),"both_other":(other,other)}
            b,r=ports[arm]
            assert (row["buf"],row["ref"])==(b,r)
            buf=origins[b]["buf"]
            ref=origins[r]["ref"] if r else None
            public=row["public"]
            assert public==wire(dict(state=v["state"],slot=v["slot"],fresh=freshes,doses=list(DOSES)))
            g=(v["slot"],first,budget)
            assert public_groups.setdefault(g,public)==public
            assert [(q["fresh"],q["add"]) for q in row["outcomes"]]==list(product(freshes,DOSES))
            for q in row["outcomes"]:
                inspect_probe(q,ref,buf)
                counts[f"{budget}/{arm}/{q['add']}/{q['status']}"]+=1
                trajectories+=1
            if budget==6 and arm in ("own","both_same","both_other"):
                outcomes=hashlib.sha256(wire(row["outcomes"]).encode()).hexdigest()
                joint[(public,wire(ref),wire(buf))].append((arm,outcomes))
    expected=set(product(words,firsts,(0,1),(4,5,6)))
    assert set(preparations)==expected
    assert set(origins)=={f"D{i:04d}" for i in range(1,1+len(expected))}
    assert len({p["eid"] for p in origins.values()})==len(expected)
    assert receivers=={(serial,arm) for serial,p in origins.items() for arm in (ARMS if p["budget"]==6 else ("own",))}
    for triple in joint.values():
        assert sorted(arm for arm,_ in triple)==["both_other","both_same","own"]
        assert len({out for _,out in triple})==1
    assert (len(origins),len(receivers),trajectories,len(joint))==((12,32,192,4) if pilot else (96,256,6144,32))
    return dict(producers=len(origins),receivers=len(receivers),trajectories=trajectories,
                public_groups=len(public_groups),indistinguishable_receiver_triples=len(joint),counts=dict(counts))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive")
    p.add_argument("--pilot",action="store_true")
    a=p.parse_args()
    print(wire(verify(a.archive,a.pilot)))
