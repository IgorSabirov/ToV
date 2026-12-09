"""Recover packet provenance by replaying observed writes, FIFO reads and physical markers."""
import argparse
from collections import Counter, defaultdict, deque
import hashlib
from itertools import product
import json
import lzma
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"EXP-x27-second-generation-output"))
from verify_generation import fixtures, wire


def cases(profile):
    pair, = fixtures("fast")
    parents = [pair[i]["ticket"][1] for i in (0,1)]
    setups = list(product(("XY","YX"),("AB","BA")))
    for mapping,order in setups[:1 if profile=="fast" else 4]:
        for stale in "AB":
            for rule,place in (("immediate","queued"),("immediate","held"),("drain","queued"),
                               ("drain","held"),("drain","clean"),("drain","pending")):
                yield [parents,mapping,order,stale,rule,place]


def inspect(row,spec):
    assert row["spec"] == spec
    parents,mapping,order,stale,rule,place=spec
    lines=dict(zip("AB",mapping))
    roles={v:k for k,v in lines.items()}
    fifo=deque()
    saved={}
    holders=set()
    pending=None
    phase="free"
    eof=False
    counts=Counter(dict.fromkeys("XY",0))
    stage=-1
    fuel=21
    origins=defaultdict(Counter)
    seen=Counter()
    released=False
    delta=None
    killed=False
    for event in row["events"]:
        kind=event[0]
        if delta is not None:
            assert kind=="measure"
        if kind=="stage":
            assert event[1]==stage+1 and phase=="free" and not eof and pending is None
            stage+=1
            killed=False
        elif kind=="attach":
            assert phase=="active" and event[1] is True
            if stage<2 and place=="held":
                holders.add(stage)
            seen["attach"]+=1
        elif kind=="writer":
            cmd,answer=event[1:]
            assert phase=="active" and not killed
            if cmd[0]=="send":
                data,retain=cmd[1:]
                role=roles[data[1]]
                assert data[0]=="0" and answer=="sent"
                token=(stage,role,data)
                fifo.append(token)
                select=stale if stage==0 else ("B" if stale=="A" else "A")
                assert retain==(stage<2 and place in ("queued","held") and role==select)
                if retain:
                    saved[stage]=token
            else:
                assert cmd==["replay"] and place=="queued" and answer==saved[stage][2]
                fifo.append(saved[stage])
        elif kind=="holder":
            cmd,answer=event[1:]
            if cmd==["arm"]:
                assert stage in holders and answer==saved[stage][2]
            else:
                origin=stage if phase=="sealed" else stage-1
                assert cmd==["release"] and origin in holders and answer==saved[origin][2]
                fifo.append(saved[origin])
                holders.remove(origin)
                released=True
        elif kind=="holder_exit":
            assert released and event[1]==0
            released=False
        elif kind=="sigkill":
            assert event[1]==-9 and not killed and stage<2
            killed=True
            seen["kills"]+=1
        elif kind=="slot":
            cmd,answer=event[1:]
            op=cmd[0]
            if op=="state":
                assert answer==[phase,eof,pending[2] if pending else None]
                assert answer==["free",False,None]
            elif op=="bind":
                assert phase=="free" and not eof and not pending and answer==["active",True]
                phase="active"
            elif op=="seal":
                assert killed and phase=="active" and answer=="sealed"
                phase="sealed"
            elif op=="pump":
                if fifo:
                    token=fifo.popleft()
                    if phase=="active":
                        assert pending is None and answer==["accepted",token[2]]
                        pending=token
                    else:
                        assert phase=="sealed" and answer==["discard",token[2]]
                        seen["discards"]+=1
                elif holders or not killed:
                    assert phase=="sealed" and answer==["again"]
                    seen["again"]+=1
                else:
                    assert phase=="sealed" and answer==["eof"]
                    eof=True
                    seen["eofs"]+=1
            elif op=="forget":
                assert cmd[1]==rule and phase=="sealed"
                allowed=pending is None and (eof or rule=="immediate")
                assert answer==("free" if allowed else "wait")
                if allowed:
                    if rule=="drain":
                        assert not fifo and not holders and killed
                    phase,eof="free",False
                    seen["freed"]+=1
                elif eof and pending:
                    seen["pending_wait"]+=1
                else:
                    seen["other_wait"]+=1
            elif op=="apply":
                assert pending and answer==[pending[2],"emitted"]
                origin,role,data=pending
                pending=None
                counts[data[1]]+=1
                origins[stage][origin,role]+=1
                delta={l:int(l==data[1]) for l in "XY"}
                fuel-=2
            else:
                assert op=="read" and stage in (1,2) and answer==counts[cmd[1]]%2
                seen["reads"]+=1
                fuel-=1
        elif kind=="measure":
            assert delta and event[1]==dict(counts=dict(counts),delta=delta)
            delta=None
        elif kind=="done":
            assert event[1]==[parents["AB".index(r)] for r in order]
            seen["done"]+=1
        else:
            assert kind=="end" and event==["end",dict(counts=dict(counts),delta=dict.fromkeys("XY",0)),
                dict(epoch=0,bits={l:counts[l]%2 for l in "XY"},fuel=fuel)]
    assert stage==2 and delta is None and not pending and not holders and not fifo
    assert fuel==5 and counts=={"X":3,"Y":3} and seen["reads"]==4
    assert seen["done"]==seen["attach"]==3 and seen["freed"]==seen["kills"]==2
    assert seen["eofs"]==(2 if rule=="drain" else 0)
    assert seen["pending_wait"]==(2 if place=="pending" else 0)
    assert seen["again"]==(4 if rule=="drain" and place=="held" else 0)
    assert seen["discards"]==(2 if rule=="drain" and place in ("held","queued") else 0)
    assert seen["other_wait"]==seen["again"]+seen["discards"]
    assert origins[0]=={(0,"A"):1,(0,"B"):1}
    correct=old=0
    for i in (1,2):
        pulses=origins[i]
        assert Counter({r:sum(v for (_,k),v in pulses.items() if k==r) for r in "AB"})=={"A":1,"B":1}
        genuine=pulses=={(i,"A"):1,(i,"B"):1}
        assert genuine==(rule=="drain")
        correct+=genuine
        old+=sum(v for (source,_),v in pulses.items() if source!=i)
    return dict(reuses=2,strict=correct,external_11=2,old_impulses=old,again=seen["again"],
                discarded=seen["discards"],pending_waits=seen["pending_wait"],eofs=seen["eofs"])


def verify(path,profile):
    groups=defaultdict(Counter)
    n=0
    with lzma.open(path,"rt") as stream:
        rows=map(json.loads,stream)
        for spec in cases(profile):
            groups["/".join(spec[-2:])].update(inspect(next(rows),spec))
            n+=1
        assert next(rows,None) is None
    assert n==(48 if profile=="deep" else 12)
    return dict(histories=n,sigkills=2*n,results=dict(groups),
                evidence_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                assertions=dict(full_matrix=True,same_fifo=True,finite_slot=True,provenance=True,
                                pending_and_writers_wait=True,second_reassignment=True,fuel=True))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("--profile",required=True,choices=("fast","deep"))
    args=p.parse_args()
    print(wire(verify(args.archive,args.profile)))
