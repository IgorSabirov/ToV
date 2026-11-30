"""Read observer traces and compare against the finite recovery specification; no device imports."""
import argparse
from collections import Counter,defaultdict
from itertools import product
import json
import lzma
from pathlib import Path

BASE=Path(__file__).resolve().parents[2]/"results/RUN-20261130-0f6b510a686d/evidence.jsonl.xz"
RULES=("none","first","second","both","addressed")


def canonical(x):
    return json.dumps(x,sort_keys=True,separators=(",",":"))


def original_pairs(path):
    src={}
    witness=set()
    with lzma.open(path,"rt") as f:
        for row in map(json.loads,f):
            if row["type"]=="source":
                src[row["serial"]]=row
            elif row["kind"]=="two" and row["actuator"]=="keyed":
                a,b=(src[k] for k in row["serials"])
                assert (a["word"],a["first"])==(b["word"],b["first"]) and a["rep"]!=b["rep"]
                assert a["ticket"][1]!=b["ticket"][1] and a["ticket"][2:]==b["ticket"][2:]
                assert [s["value"] for tag,s in row["samples"] if tag=="attempt"]==[1,2,2,2]
                assert [at["executor_reply"]["reading"] for at in row["attempts"]]==[1,2,1,2]
                assert [at["executor_reply"]["parent"] for at in row["attempts"]]==[s["ticket"][1] for s in (a,b,a,b)]
                witness.add((a["serial"],b["serial"]))
    assert len(witness)==len(src)==32 and all((b,a) in witness for a,b in witness)
    by_parent={s["ticket"][1]:s for s in src.values()}
    assert len(by_parent)==32
    return by_parent


def inspect(r,sources):
    a,b=(sources[p] for p in r["parents"])
    assert (a["rep"],b["rep"])==(0,1)
    assert a["word"]==b["word"] and a["first"]==b["first"] and a["ticket"][2:]==b["ticket"][2:]
    mapping,queue,initial,rule=(r[k] for k in ("mapping","queue","initial","rule"))
    jobs={}
    for i,(role,s) in enumerate(zip("AB",(a,b))):
        assert s["fuel"]==8
        jobs[role]=dict(role=role,line=mapping[i],ticket=s["ticket"],registration_F=1,D_fuel=7)
    parents={r:j["ticket"][1] for r,j in jobs.items()}
    line={r:j["line"] for r,j in jobs.items()}
    state=dict(jobs=[jobs[i] for i in queue],fuel=6,done=[])
    counts=dict(X=0,Y=0)
    samples=iter(r["samples"])
    def sample(tag,channel=None):
        delta=dict(X=0,Y=0)
        if channel:
            delta[channel]=1
            counts[channel]+=1
        got=next(samples)
        assert got==[tag,dict(counts=counts,delta=delta)],(tag,got,counts)
    def pulse_trace(ev,roles):
        for role in roles:
            assert next(ev)==[["pulse",line[role]],"emitted"]
            state["fuel"]-=1
            sample("pulse",line[role])
    sample("start")
    first=r["steps"][0]
    assert first["entry"]==canonical(state)
    emitted=list(queue) if initial=="both" else ([] if initial=="zero" else [initial])
    it=iter(first["events"])
    pulse_trace(it,emitted)
    sample("barrier")
    cut=rule!="uncut"
    assert next(it)==[["before_journal"],None if cut else "continue"]
    boundary=None
    sensing=None
    plan=None
    if cut:
        assert first["exit"]==-9
        sample("killed")
    else:
        state["done"]=[parents[i] for i in emitted]
        assert first["exit"]==0 and next(it)==[["done",state["done"]],None]
    assert next(it,None) is None and first["stored"]==canonical(state)
    assert len(r["steps"])==1+int(cut)
    if cut:
        recovery=r["steps"][1]
        boundary=first["stored"]
        assert boundary==recovery["entry"] and recovery["exit"]==0 and state["done"]==[]
        it=iter(recovery["events"])
        if rule=="addressed":
            sensing=[next(it),next(it)]
            assert sensing==[[["read_bit",l],int(counts[l]>0)] for l in "XY"]
            state["fuel"]-=2
            inferred=[i for i in queue if counts[line[i]]]
            repeat=[i for i in queue if not counts[line[i]]]
        else:
            sensing=[next(it)]
            assert sensing==[[["read_sum"],1]] and sum(counts.values())==1
            state["fuel"]-=1
            inferred=[]
            repeat={"none":[],"first":list(queue[:1]),"second":list(queue[1:]),"both":list(queue)}[rule]
        plan=next(it)
        assert plan==[["plan",[parents[i] for i in inferred],[parents[i] for i in repeat]],"go"]
        pulse_trace(it,repeat)
        completed=set(inferred+repeat)
        state["done"]=[parents[i] for i in queue if i in completed]
        assert next(it)==[["done",state["done"]],None] and next(it,None) is None
        assert recovery["stored"]==canonical(state)
    sample("final")
    assert next(samples,None) is None and state["fuel"]>=0
    output=tuple(counts[line[i]] for i in "AB")
    if rule=="addressed":
        assert output==(1,1) and state["fuel"]==2 and state["done"]==[parents[i] for i in queue]
    elif rule=="uncut":
        assert output==(1,1) and state["fuel"]==4
    return output,(boundary,sensing,plan),cut


def verify(path,pilot=False,baseline=BASE):
    origins=original_pairs(baseline)
    selected={k:v for k,v in origins.items() if not pilot or (v["word"],v["first"])==("00","10")}
    sources={}
    cases=set()
    pairs=defaultdict(dict)
    outcomes=Counter()
    sigkills=0
    with lzma.open(path,"rt") as f:
        for row in map(json.loads,f):
            if row["type"]=="source":
                p=row["ticket"][1]
                assert p not in sources and row==selected[p]
                sources[p]=row
                continue
            assert row["type"]=="trial"
            key=(tuple(row["parents"]),row["mapping"],row["queue"],row["initial"],row["rule"])
            assert key not in cases
            cases.add(key)
            result,view,cut=inspect(row,sources)
            sigkills+=cut
            init,rule=key[-2:]
            kind="main" if init in ("A","B") else "control_"+init
            outcomes[f"{kind}/{rule}/{result[0]}{result[1]}"]+=1
            if kind=="main":
                pairs[key[:3]+(rule,)][init]=view
    assert sources==selected
    required=set()
    for a in selected.values():
        if a["rep"]!=0:
            continue
        b,=(s for s in selected.values() if s["rep"]==1 and (s["word"],s["first"])==(a["word"],a["first"]))
        ab=(a["ticket"][1],b["ticket"][1])
        for m,q in product(("XY","YX"),("AB","BA")):
            combinations=list(product("AB",RULES))+[("zero","addressed"),("both","addressed"),("both","uncut")]
            required.update((ab,m,q,i,r) for i,r in combinations)
    assert cases==required
    identical=0
    for key,views in pairs.items():
        left,right=views["A"],views["B"]
        assert left[0]==right[0]
        if key[-1]=="addressed":
            assert left[1]!=right[1] and left[2]!=right[2]
        else:
            assert left==right
            identical+=1
    n=4 if pilot else 64
    assert len(cases)==13*n and sigkills==12*n and identical==4*n
    assert outcomes["main/addressed/11"]==2*n
    for name in ("first","second"):
        assert outcomes[f"main/{name}/11"]==n
        assert outcomes[f"main/{name}/20"]==outcomes[f"main/{name}/02"]==n//2
    return dict(source_pairs=len(selected)//2,histories=len(cases),sigkills=sigkills,
                sum_view_pairs=identical,addressed_view_pairs=n,outcomes=dict(outcomes))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive")
    p.add_argument("--pilot",action="store_true")
    a=p.parse_args()
    print(canonical(verify(a.archive,a.pilot)))
