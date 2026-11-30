"""Audit the original receipt, persisted sender bytes, meter-only readings and response order."""
import argparse
from collections import Counter,defaultdict
from itertools import product
import json
import lzma
from pathlib import Path

BASE=Path(__file__).resolve().parents[2]/"results/RUN-20261130-1f7e4dfd38d6/evidence.jsonl.xz"


def canonical(obj):
    return json.dumps(obj,sort_keys=True,separators=(",",":"))


def original_receipts(path):
    inputs,results={},{}
    with lzma.open(path,"rt") as stream:
        for r in map(json.loads,stream):
            serial=r["serial"]
            if r["type"]=="source":
                inputs[serial]=r
            elif r["cut"]=="none" and r["rule"]=="joint" and r["budget"]==12:
                h=inputs[serial]
                row,=r["final"]["observer"]["rows"]
                parent=json.loads(h["ref"])["parent_action"]
                assert row==[1,parent,"D.once",h["word"],h["word"].count("1")%2]
                assert r["attempts"][-1]["event"]["receipt"]==row
                assert r["final"]["account"]["used"]==[[parent,1]] and r["final"]["account"]["fuel"]==8
                assert serial not in results
                results[serial]=dict(type="source",serial=serial,ticket=row,first=h["first"],
                                     word=h["word"],rep=h["rep"],fuel=8)
    assert len(results)==len({s["ticket"][1] for s in results.values()})==32
    return results


def inspect(r,preps):
    kind,act,cut,policy=(r[k] for k in ("kind","actuator","cut","policy"))
    tickets=[p["ticket"] for p in preps]
    if kind=="two":
        a,b=preps
        assert (a["first"],a["word"])==(b["first"],b["word"]) and a["rep"]!=b["rep"]
        assert tickets[0][1]!=tickets[1][1] and tickets[0][2:]==tickets[1][2:]
        assert (cut,policy)==("after","retry")
    else:
        assert len(tickets)==1
    route={"before":"drop_command","after":"drop_ack","normal":"deliver"}[cut]
    plan=[(i,"first",route) for i in range(len(tickets))]
    if kind!="normal":
        plan.extend((i,policy,"deliver") for i in range(len(tickets)))
    assert len(plan)==len(r["attempts"])
    states=[dict(ticket=t,initial=8,fuel=8,sends=0,status="ready",answer=None) for t in tickets]
    observations=iter(r["samples"])
    meter=0
    remembered={}
    kills=0
    def sample(tag,delta):
        observed=next(observations)
        assert observed==[tag,dict(value=meter,delta=delta)],(tag,delta,observed)
    sample("start",0)
    for j,((i,mode,channel),a) in enumerate(zip(plan,r["attempts"])):
        if j==len(tickets):
            assert r["sink_restart"]==-9
            sample("killed",0)
            sample("reopened",0)
        state=states[i]
        assert a["entry"]==canonical(state) and (a["mode"],a["route"])==(mode,channel)
        reply=None
        delta=0
        ticket=tickets[i]
        parent=ticket[1]
        if mode=="stop":
            state["status"]="unconfirmed"
            done=["done","unconfirmed",None]
            assert a["outgoing"]==done
        else:
            assert a["outgoing"]==["deliver",ticket]
            state["sends"]+=1
            state["fuel"]-=1
            state["status"]="waiting"
            if channel!="drop_command":
                if act=="keyed" and parent in remembered:
                    reading=remembered[parent][2]
                else:
                    meter+=1
                    delta=1
                    reading=meter
                    if act=="keyed":
                        remembered[parent]=[parent,canonical(ticket),reading]
                reply=dict(parent=parent,reading=reading)
            if channel=="deliver":
                assert reply is not None
                state.update(status="confirmed",answer=reply)
                done=["done","confirmed",reply]
            else:
                kills+=1
                done=None
        assert a["done"]==done and a["exit"]==(-9 if done is None else 0)
        assert a["executor_reply"]==reply and a["local"]==canonical(state)
        sample("attempt",delta)
    assert next(observations,None) is None
    assert r["sink_restart"]==(None if kind=="normal" else -9)
    assert r["sink_final"]==dict(fuel=4-meter,saved=sorted(remembered.values()))
    if kind=="two":
        observed=[m["value"] for name,m in r["samples"] if name=="attempt"]
        readings=[x["executor_reply"]["reading"] for x in r["attempts"]]
        assert (observed,readings)==(([1,2,2,2],[1,2,1,2]) if act=="keyed" else ([1,2,3,4],[1,2,3,4]))
    return meter,kills


def verify(path,pilot=False,baseline=BASE):
    source=original_receipts(baseline)
    selected={k:v for k,v in source.items() if not pilot or (v["word"],v["first"])==("00","10")}
    origins={}
    cases=set()
    pairs=defaultdict(dict)
    counts=Counter()
    sender_kills=0
    actuator_kills=0
    with lzma.open(path,"rt") as f:
        for r in map(json.loads,f):
            if r["type"]=="source":
                s=r["serial"]
                assert s not in origins and r==selected[s]
                origins[s]=r
                continue
            assert r["type"]=="trial"
            serials,kind,act,cut,policy=tuple(r["serials"]),r["kind"],r["actuator"],r["cut"],r["policy"]
            key=serials,kind,act,cut,policy
            assert key not in cases
            cases.add(key)
            meter,kills=inspect(r,[origins[s] for s in serials])
            counts["/".join(map(str,(kind,act,cut,policy,meter)))]+=1
            sender_kills+=kills
            actuator_kills+=int(r["sink_restart"]==-9)
            if kind=="paired":
                a,b=r["attempts"]
                # The irreversible effect and its lost reply are outside the D view.
                pairs[serials,act,policy][cut]=(a["entry"],a["outgoing"],a["local"],b["entry"],b["outgoing"])
    assert origins==selected
    for twins in pairs.values():
        assert set(twins)=={"before","after"} and twins["before"]==twins["after"]
    required=set()
    for s,v in selected.items():
        matches=[t for t,n in selected.items() if v["word"]==n["word"] and v["first"]==n["first"] and n["rep"]!=v["rep"]]
        twin,=matches
        for act in ("plain","keyed"):
            required.add(((s,),"normal",act,"normal","none"))
            required.add(((s,twin),"two",act,"after","retry"))
            for c,p in product(("before","after"),("stop","retry")):
                required.add(((s,),"paired",act,c,p))
    assert cases==required and len(cases)==(24 if pilot else 384)
    assert len(pairs)==(8 if pilot else 128)
    return dict(parents=len(selected),histories=len(cases),identical_D_pairs=len(pairs),
                sender_sigkills=sender_kills,actuator_sigkills=actuator_kills,counts=dict(counts))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive")
    p.add_argument("--pilot",action="store_true")
    args=p.parse_args()
    print(canonical(verify(args.archive,args.pilot)))
