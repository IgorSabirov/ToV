"""Audit the archived process inputs and events with no worker or simulator imports."""
import argparse
from collections import Counter
from itertools import product
import json
import lzma

WORDS=("00","01","10","11")
OLD,NEW,R="D.1.W","S/D.1.W","D.1.R"


def wire(obj):
    return json.dumps(obj,sort_keys=True,separators=(",",":"))


def one(events,op):
    val,=(e for e in events if e["op"]==op)
    return val


def balances(events):
    first=events[0]["balance"]
    total=sum(first[:5])
    material=sum(first[5:9])
    roots=first[7]+first[8]-first[9]
    assert len({e["id"] for e in events})==len(events)
    previous=first
    for e in events:
        v=e["balance"]
        if e["op"]=="external_inflow":
            total+=e["fuel"]
            material+=e["precursor"]
        assert min(v)>=0 and sum(v[:5])==total and sum(v[5:9])==material
        assert v[7]+v[8]-v[9]==roots
        op=e["op"]
        used_d=0
        if op in ("read","write","action","make") and "failure" not in e:
            used_d=int(op!="make" or e["tool"][0]=="D")
        elif op=="store":
            used_d=e.get("cost",0)
        elif op in ("buy_store","load_buf"):
            used_d=1
        inflow=e["fuel"] if op=="external_inflow" else 0
        assert v[1]-previous[1]==inflow-used_d and v[3]-previous[3]==used_d
        previous=v


def check_producer(row):
    p=row["witness"]
    word,first,label,pay,budget=p["input"]
    log=p["events"]
    balances(log)
    balances(p["donor"])
    slot=word.count("1")%2
    assert one(log,"deliver")["record"]["bits"]==word
    first_write=next(e for e in log if e["op"]=="write" and e.get("record",{}).get("id")=="D.m1")
    assert first_write["record"]["bits"]==word
    assert one(log,"source_off")["source_on"] is False
    assert one(p["donor"],"make")["used"]=="root.D.W"
    assert one(log,"exchange")["installed"]==NEW and one(log,"exchange")["removed"]==OLD
    before=[e for e in log if 16<=e["t"]<=26]
    gate=before[0]
    assert gate["record"]=={"id":"D.m1","bits":word,"parity":slot} and gate["used"]==R
    assert gate["balance"][1]==budget-1-int(pay=="prepaid")
    first_action=one(before,"action")
    paid=budget==5
    acted=paid or pay=="late"
    f=one(before,"offer")
    w=next(e for e in before if e["op"]=="write" and e["t"]==19)
    read=next(e for e in before if e["op"]=="read" and e["t"]==20)
    assert f["record"]["bits"]==w["record"]["bits"]==read["record"]["bits"]==first
    assert w["used"]==OLD and read["used"]==R
    assert len([e for e in log if e["op"]=="buy_store"])==int(pay=="prepaid")
    stored=None
    if acted:
        assert first_action["read"]==read["id"] and first_action["used"]==OLD
        assert first_action["out"]==p["result"]["answer"]==first.count("1")%2
        prep=one(before,"prepare_continuation")
        assert prep["parent_action"]==first_action["id"] and prep["parent_record"]=="D.m1"
        result=one(before,"store")
        assert result["used"]==OLD and first_action["id"].startswith(label+":")
        if paid:
            stored={"bits":word,"parity":slot,"id":"continuation."+first_action["id"]}
            assert result["record"]==stored and result["cost"]==int(pay=="late")
            assert result["redeemed"]==(pay=="prepaid")
        else:
            assert result["failure"]=="no_fuel"
        assert result["balance"][1]==0
        assert one(before,"discard_unwritten")["record"]=="continuation."+first_action["id"]
        assert before[-2]["op"]=="write" and before[-2]["failure"]=="no_fuel"
        assert p["result"]["issue"]=="ISSUE_FAILED"
    else:
        assert first_action["failure"]=="no_fuel" and p["result"]["answer"] is None
        assert not any(e["op"] in ("store","prepare_continuation") for e in before)
    assert row["cell"]==(wire(stored) if stored else "")
    assert p["unused_ticket"]==(pay=="prepaid" and not acted)
    st=p["state"]
    assert st["f"]["D"]==0 and st["memory"]==w["record"] and not st["source_on"]
    assert st["tools"][NEW][:3]==["D","W",slot] and st["tools"][R][:3]==["D","R",slot]
    assert set(st)==set("f p spent lost waste created base_n base_f base_m tools disabled memory source_on".split())
    return stored


def check_receiver(q, stored):
    add,fresh=q["add"],q["fresh"]
    log=q["events"]
    balances(log)
    assert [e["op"] for e in log[:3]]==["restore","external_inflow","load_buf"]
    assert log[0]["balance"][1]==0 and log[1]["fuel"]==add
    assert log[2]["used"]==NEW and log[2]["balance"][1]==add-1
    if stored is None:
        assert len(log)==3 and log[2]["failure"]=="empty"
        expect=("EMPTY",None,add-1)
    else:
        assert log[2]["record"]==stored and log[3]["op"]=="write"
        if add==1:
            assert len(log)==4 and log[3]["failure"]=="no_fuel"
            expect=("ISSUE_FAILED",None,0)
        else:
            committed=dict(stored,id="D.once")
            assert log[3]["used"]==NEW and log[3]["parent"]==stored["id"]
            assert log[3]["record"]==committed and log[3]["balance"][1]==add-2
            if add==2:
                assert len(log)==5 and log[4]["op"]=="read" and log[4]["failure"]=="no_fuel"
            else:
                basis,offer,write,read,action=log[4:]
                assert [e["op"] for e in log[4:]]==["read","offer","write","read","action"]
                assert basis["used"]==R and basis["record"]==committed
                assert write["used"]==NEW and write["parent"]==offer["record"]["id"]
                assert read["used"]==R and read["record"]==write["record"] and read["record"]["bits"]==fresh
                if add==5:
                    assert action["failure"]=="no_fuel"
                else:
                    assert add==6 and action["used"]==NEW and action["read"]==read["id"]
                    assert action["out"]==fresh.count("1")%2
            expect=("SUCCESS",fresh.count("1")%2,0) if add==6 else ("RESOURCE_EXHAUSTED",None,0)
    assert (q["status"],q["bit"],q["fuel"])==expect and log[-1]["balance"][1]==q["fuel"]
    return q["status"]


def audit(path,pilot=False):
    senders,receivers,views={},set(),{}
    tally=Counter()
    branches=0
    with lzma.open(path,"rt") as stream:
        for line in stream:
            row=json.loads(line)
            if row["type"]=="producer":
                w=row["witness"]
                key=tuple(w["input"])
                assert key not in senders
                senders[key]=(w["state"],check_producer(row))
                continue
            assert row["type"]=="receiver"
            target=tuple(row["target"])
            word,first,label,pay,budget=target
            arm=row["arm"]
            assert (target,arm) not in receivers
            receivers.add((target,arm))
            source=None if row["source"] is None else tuple(row["source"])
            if arm=="cross":
                other="".join("1" if c=="0" else "0" for c in word)
                assert source==(other,first,"B" if label=="A" else "A",pay,budget)
            else:
                assert source==(target if arm=="own" else None)
            public=json.loads(row["public"])
            slot=word.count("1")%2
            freshes=["01"] if pilot else list(WORDS)
            assert public==dict(state=senders[target][0],slot=slot,fresh=freshes,doses=[1,2,5,6])
            view=(slot,first,pay,budget)
            assert row["public"]==views.setdefault(view,row["public"])
            stored=senders[source][1] if source else None
            assert [(q["fresh"],q["add"]) for q in row["outcomes"]]==list(product(freshes,(1,2,5,6)))
            for q in row["outcomes"]:
                status=check_receiver(q,stored)
                tally["/".join(map(str,(pay,budget,arm,q["add"],status)))]+=1
                branches+=1
    all_senders={(word,first,label,pay,budget) for word,first,label,pay,budget in
                  product(WORDS,("10",) if pilot else WORDS,("A","B"),("late","prepaid"),(4,5))
                  if not pilot or label==("A" if word in ("00","01") else "B")}
    assert set(senders)==all_senders
    assert receivers=={(k,arm) for k in all_senders for arm in
                       (("own","empty","cross") if k[-1]==5 else ("own",))}
    assert (len(senders),len(receivers),branches)==((16,32,128) if pilot else (128,256,4096))
    return dict(producers=len(senders),receivers=len(receivers),trajectories=branches,
                public_input_groups=len(views),counts=dict(tally))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive")
    p.add_argument("--pilot",action="store_true")
    args=p.parse_args()
    print(wire(audit(args.archive,args.pilot)))
