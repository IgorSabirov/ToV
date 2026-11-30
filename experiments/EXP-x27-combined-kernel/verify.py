"""Verify a saved certificate without importing either simulator or contacting the archive."""
import argparse
from collections import Counter
import hashlib
import json
import lzma
from pathlib import Path


def frozen(value):
    return tuple(map(frozen,value)) if isinstance(value,list) else value


def verify(directory):
    manifest=json.loads((directory/"manifest.json").read_text())
    report=manifest["diagnostics"]["details"]
    artifact=directory/report["artifact"]["name"]
    assert hashlib.sha256(artifact.read_bytes()).hexdigest()==report["artifact"]["sha256"]
    states=[]
    classes=[]
    outgoing=[]
    keys=None
    kinds=Counter()
    paths=Counter()
    loads={}
    trace_pairs={}
    with lzma.open(artifact,"rt") as f:
        for line in f:
            typ,*row=json.loads(line)
            kinds[typ]+=1
            if typ=="state":
                state,cls,edges=row
                states.append(state)
                classes.append(cls)
                outgoing.append(edges)
            elif typ=="graph_keys":
                assert keys is None
                keys=row
            elif typ=="assembly":
                prep,bit,before,after=row
                old=before[-1]["balance"]
                make=after[len(before)]
                assert make["op"]=="make"
                new=make["balance"]
                if prep in ("live","boost"):
                    assert make["born"]=="D.1.R" and make["used"]=="D.1.W"
                    assert make["tool"][2]==bit and (old[1]-new[1],old[6]-new[6])==(1,1)
                else:
                    assert make["failure"] in ("no_manipulator","no_precursor") and old==new
            elif typ=="load":
                prep,slot,addr,words,loss,outputs,reason,log=row
                observed=[e["out"] for e in log if e["op"]=="action" and "failure" not in e]
                assert observed==outputs and observed==[w.count("1")%2 for w in words[:len(outputs)]]
                ok=len(outputs)==len(words)
                assert ok==(reason=="success")
                col=loads.setdefault(f"{prep}/L{len(words)}/same{int(addr==slot)}/loss{loss}",[0,0])
                col[0]+=ok
                col[1]+=1
            elif typ=="g0":
                arm,causal,r,e,load,bit,prep,dist,removed,trace,leaf=row
                assert leaf[0]=="terminal"
                paths[removed,leaf[3]]+=1
                if (arm,causal,r,e,bit,removed,dist)==("R_int",False,0,4,0,1,"omega_0"):
                    trace_pairs[prep,load]=leaf
            else:
                raise ValueError(typ)
    assert loads==report["loads"] and sum(paths.values())==report["g0"]["counts"]["paths"]
    roots,signals,leaves=keys
    g=report["graph"]
    assert all(l[0]=="terminal" for l in leaves)
    assert (len(roots),len(states),sum(map(len,outgoing)))==(g["roots"],g["states"],g["edges"])
    reached=set(roots)
    queue=list(roots)
    for i in queue:
        for _,_,j in outgoing[i]:
            if j>=0 and j not in reached:
                reached.add(j)
                queue.append(j)
    assert reached==set(range(len(states)))
    order=sorted(range(len(states)),key=lambda i:(-states[i][0][10],states[i][0][11]))
    table={}
    blocks={}
    for i in order:
        s=states[i][0]
        edges=sorted((a,frozen(signals[o]),("terminal",frozen(leaves[-j-1])) if j<0 else
                      ("block",blocks[j])) for a,o,j in outgoing[i])
        signature=(s[10],frozen(s[-1]),tuple(edges))
        blocks[i]=table.setdefault(signature,len(table))
    assert len(table)==g["complete_classes"]==len(set(zip(classes,(blocks[i] for i in range(len(states))))))==len(set(classes))
    domains={"H-Q-task":(None,{1,2,5,6}),"H-Q-control":(None,{0,1,2,3,5,6}),
             "H-Q-R1":("R1",{1,2,3,5,6}),"H-Q-R2":("R2",{1,2,3,5,6})}
    for name,(mode,stages) in domains.items():
        subset=[i for i,(c,*_) in enumerate(states) if c[10] in stages and mode in (None,c[0])]
        assert len(subset)==g["contexts"][name]["states"]
        assert len({blocks[i] for i in subset})==g["contexts"][name]["classes"]
    return dict(rows=kinds,classes=len(table),reachable=len(reached),edges=g["edges"],
                live_L1=trace_pairs["live",1][3],disabled_L1=trace_pairs["disabled",1][3],
                live_L2=trace_pairs["live",2][3],boost_L2=trace_pairs["boost",2][3])


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run",type=Path)
    print(json.dumps(verify(p.parse_args().run),sort_keys=True))
