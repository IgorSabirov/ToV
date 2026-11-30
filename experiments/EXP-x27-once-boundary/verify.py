"""Verify the archived graph and the 4F/5F witnesses without loading the simulators."""
import argparse
from collections import Counter,defaultdict
from hashlib import sha256
import json
import lzma
from pathlib import Path


def freeze(x):
    return tuple(map(freeze,x)) if isinstance(x,list) else x


def verify(directory):
    manifest=json.loads((directory/"manifest.json").read_text())
    result=manifest["diagnostics"]["details"]
    path=directory/result["artifact"]["name"]
    assert sha256(path.read_bytes()).hexdigest()==result["artifact"]["sha256"]
    nodes=[]
    keys=None
    pairs=defaultdict(dict)
    controls=Counter()
    integrated=defaultdict(dict)
    with lzma.open(path,"rt") as f:
        for ln in f:
            kind,*r=json.loads(ln)
            controls[kind]+=1
            if kind=="keys":
                assert keys is None
                keys=r
            elif kind=="node":
                nodes.append(r)
            elif kind=="paired_first":
                prep,slot,original,fresh,out,log=r
                assert out[0]==original.count("1")%2 and out[-2:]==[0,0]
                expected="ISSUED" if prep=="live5" else "ISSUE_FAILED"
                assert out[3]==expected
                actions=[i for i,e in enumerate(log) if e["op"]=="action" and "failure" not in e]
                writes=[i for i,e in enumerate(log) if e["op"]=="write"]
                assert len(actions)==1 and log[actions[0]]["out"]==out[0] and writes[-1]>actions[0]
                last=log[writes[-1]]
                if prep=="live":
                    assert last["failure"]=="no_fuel" and log[-1]["op"]=="discard_unwritten"
                else:
                    assert last["record"]["id"]=="D.once" and last["used"]=="D.1.W"
            elif kind=="paired_next":
                prep,slot,original,fresh,add,out,log=r
                if add==4:
                    assert log[0]["op"]=="external_inflow" and log[0]["fuel"]==4
                    pairs[slot,original,fresh][prep]=(out[0],out[-2])
            elif kind=="integrated_pair":
                prep,slot,bit,fresh,term,out=r
                integrated[slot,bit,fresh][prep]=(term,out)
    assert len(pairs)==32 and len(integrated)==16
    for (_,_,fresh),p in pairs.items():
        assert p=={"live":(None,4),"live5":(fresh.count("1")%2,0)}
    for (_,_,fresh),p in integrated.items():
        a,ua=p["live"];b,ub=p["live5"]
        assert a[:9]==b[:9] and a[9][0]=="ISSUE_FAILED" and b[9][0]=="ISSUED"
        assert ua[0]==[-1,-1] and ub[0]==[fresh.count("1")%2,1]
        assert ua[5]==[4,0] and ub[5]==[0,0]
    roots,signals,leaves=keys
    assert all(t[0]=="terminal" for t in leaves)
    stats=result["graph"]
    assert len(roots)==stats["roots"] and len(nodes)==stats["states"]
    assert sum(len(n[-1]) for n in nodes)==stats["edges"]
    active=set(roots)
    queue=list(roots)
    for i in queue:
        for _,_,j in nodes[i][-1]:
            if j>=0 and j not in active:
                queue.append(j)
                active.add(j)
    assert active==set(range(len(nodes)))
    order=sorted(active,key=lambda i:(-nodes[i][0],nodes[i][1]))
    table={}
    blocks={}
    actual={}
    for i in order:
        stage,budget,ready,mode,prep,state,label,edges=nodes[i]
        sig=(stage,freeze(ready),tuple(sorted((cmd,freeze(signals[o]),("leaf",freeze(leaves[-j-1]))
                if j<0 else ("state",blocks[j])) for cmd,o,j in edges)))
        assert len({cmd for cmd,_,_ in edges})==len(edges)
        blocks[i]=table.setdefault(sig,len(table))
        actual[i]=label
    assert len(set(zip(blocks.values(),actual.values())))==len(table)==len(set(actual.values()))==stats["all_classes"]
    for ctx,(mode,stages) in {"H-Q-task":(None,{1,2,5,6}),"H-Q-control":(None,{0,1,2,3,5,6}),
                     "H-Q-R1":("R1",{1,2,3,5,6}),"H-Q-R2":("R2",{1,2,3,5,6})}.items():
        seen={blocks[i] for i,n in enumerate(nodes) if n[0] in stages and mode in (None,n[3])}
        assert len(seen)==stats["full"][ctx]["classes"]
    assert controls["g0"]==sum(result["grid"].values())
    return dict(rows=controls,reachable=len(active),edges=stats["edges"],classes=len(table),paired_witnesses=len(pairs))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run",type=Path)
    print(json.dumps(verify(p.parse_args().run),sort_keys=True))
