"""Reference transition table and archive audit, without importing the worker or SQLite."""
import argparse
from collections import Counter
import json
import lzma
from pathlib import Path

BASE=Path(__file__).resolve().parents[2]/"results/RUN-20261130-cfb17f1d5672/evidence.jsonl.xz"
CUTS=("none","before","middle","after")
RULES=("split","joint")


def expected(src,rule,cut,budget):
    parent=json.loads(src["ref"])["parent_action"]
    bits=src["word"]
    rows=[]
    debits=[]
    bound=[]
    seen=0
    def snapshot():
        nonlocal seen
        new=[r[0] for r in rows[seen:]]
        seen=len(rows)
        return dict(observer=dict(rows=list(rows),new=new,count=len(rows)),
                    account=dict(fuel=budget-len(debits),used=list(bound),debits=list(debits)))
    def pay(n,op):
        if len(debits)==budget:
            return False
        debits.append([n,op,budget-len(debits)-1])
        return True
    start=snapshot()
    attempts=[]
    for n in (1,2):
        point=cut if n==1 else "none"
        entry=budget-len(debits)
        stage=None
        receipt=None
        status=None
        tx=False
        local=None
        for role in ("read_ref","read_buf"):
            if not pay(n,role):
                stage,status=role,"RESOURCE_EXHAUSTED"
                break
        if stage is None:
            if bound:
                stage,status,receipt="ack","REPLAY",rows[bound[0][1]-1]
            elif point=="before":
                stage="before"
            elif not pay(n,"publish"):
                stage,status="publish","RESOURCE_EXHAUSTED"
            else:
                receipt=[len(rows)+1,parent,"D.once",bits,bits.count("1")%2]
                if rule=="split":
                    rows.append(receipt)
                if point=="middle":
                    stage="middle"
                    local=budget-len(debits)
                    if rule=="joint":
                        tx=True
                        debits.pop()
                elif not pay(n,"consume"):
                    if rule=="joint":
                        debits.pop()
                    stage,status,receipt="consume","RESOURCE_EXHAUSTED",None
                else:
                    if rule=="joint":
                        rows.append(receipt)
                    bound.append([parent,receipt[0]])
                    if point=="after":
                        stage="after"
                    else:
                        stage,status="ack","ISSUED"
        killed=status is None
        event=dict(kind="barrier" if killed else "done",stage=stage,receipt=receipt,
                   local_fuel=budget-len(debits) if local is None else local)
        attempt=dict(number=n,entry=entry,event=event,exit=-9 if killed else 0)
        if killed:
            event["in_transaction"]=tx
            attempt["at_barrier"]=snapshot()
            attempt["after_kill"]=snapshot()
        else:
            event["status"]=status
        attempts.append(attempt)
        if not killed:
            break
    return start,attempts,snapshot()


def inspect(row,src):
    start,attempts,final=expected(src,row["rule"],row["cut"],row["budget"])
    assert row["start"]==start and row["final"]==final
    assert len(row["attempts"])==len(attempts)
    parent=json.loads(src["ref"])["parent_action"]
    buf=json.loads(src["buf"])
    for raw,want in zip(row["attempts"],attempts):
        actual=dict(raw)
        event=dict(actual["event"])
        trace=event.pop("trace")
        actual["event"]=event
        entry=want.pop("entry")
        assert actual==want, (row["serial"],row["rule"],row["cut"],row["budget"],actual,want)
        assert trace[0]["op"]=="mount" and trace[0]["wallet"]==entry and trace[0]["attempt"]==raw["number"]
        assert trace[0]["balance"][1]==entry
        assert len({e["id"] for e in trace})==len(trace)
        ops=[e["op"] for e in trace]
        prefix=["mount","load_ref","load_buf","match","write"]
        assert ops==prefix[:len(ops)]
        stage=event["stage"]
        want_ops={"read_ref":2,"read_buf":3,"before":4,"publish":5,"middle":5,"consume":5,"after":5}
        size=4 if event.get("status")=="REPLAY" else 5
        assert len(trace)==want_ops.get(stage,size)
        for e in trace[1:]:
            if e["op"] in ("load_ref","load_buf"):
                assert e["used"]=="S/D.1.W"
                if "failure" not in e:
                    assert e["data"]==({"parent_action":parent} if e["op"]=="load_ref" else buf)
                else:
                    assert e["failure"]=="no_fuel"
            if e["op"]=="match":
                assert e["parent"]==parent
            if e["op"]=="write" and "failure" not in e:
                assert e["used"]=="S/D.1.W" and e["parent"]==buf["id"] and e["record"]==dict(buf,id="D.once")
    return final["observer"]["count"],row["attempts"][-1]["event"]["status"]


def verify(path,pilot=False,baseline=BASE):
    origins={}
    with lzma.open(baseline,"rt") as stream:
        for r in map(json.loads,stream):
            if r["type"]!="producer":
                continue
            p=r["witness"]
            word,first,serial,_,b=p["input"]
            if b!=6:
                continue
            parent=next(e for e in p["events"] if e["op"]=="action" and e["t"]==21)
            assert json.loads(r["ref"])=={"parent_action":parent["id"]}
            assert json.loads(r["buf"])==dict(id="continuation."+parent["id"],bits=word,parity=word.count("1")%2)
            assert p["state"]["f"]["D"]==0
            origins[serial]=dict(type="source",serial=serial,word=word,first=first,rep=r["replica"],
                                 state=p["state"],ref=r["ref"],buf=r["buf"])
    assert len(origins)==32
    sources={}
    cases=set()
    groups=Counter()
    postkill=0
    with lzma.open(path,"rt") as stream:
        for row in map(json.loads,stream):
            serial=row["serial"]
            if row["type"]=="source":
                assert row==origins[serial] and serial not in sources
                sources[serial]=row
                continue
            assert row["type"]=="trial"
            key=(serial,row["rule"],row["cut"],row["budget"])
            assert key not in cases
            cases.add(key)
            count,status=inspect(row,sources[serial])
            groups["/".join(map(str,(*key[1:],count,status)))]+=1
            postkill+=len(row["attempts"])-1
    required=set()
    for serial,s in origins.items():
        control=s["first"]=="10" and s["rep"]==0 and s["word"] in ("00","01")
        if pilot and not (control and s["word"]=="00"):
            continue
        budgets=(12,5,6) if pilot else ((12,3,5,6,7) if control else (12,))
        for b in budgets:
            for rule in RULES:
                for c in CUTS:
                    required.add((serial,rule,c,b))
    assert set(sources)=={k[0] for k in required} and cases==required
    assert len(cases)==(24 if pilot else 320)
    n=1 if pilot else 32
    assert groups["split/middle/12/2/ISSUED"]==groups["joint/middle/12/1/ISSUED"]==n
    for rule in RULES:
        assert groups[f"{rule}/after/12/1/REPLAY"]==n
    return dict(parents=len(sources),histories=len(cases),sigkills=postkill,
                workers=len(cases)+postkill,groups=dict(groups))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("archive")
    parser.add_argument("--pilot",action="store_true")
    args=parser.parse_args()
    print(json.dumps(verify(args.archive,args.pilot),sort_keys=True))
