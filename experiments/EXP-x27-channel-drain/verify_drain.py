"""Audit OS-side events and independent output deltas without invoking the device."""
import argparse
from collections import Counter, defaultdict, deque
import hashlib
from itertools import product
import json
import lzma
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"EXP-x27-second-generation-output"))
from verify_generation import fixtures, wire


def cases(profile):
    pair, = fixtures("fast")
    preparations = list(product(("XY","YX"),("AB","BA")))
    if profile == "fast":
        preparations = preparations[:1]
    for mapping,queue in preparations:
        for policy in ("empty","closed"):
            variants = list(product(("held","fifo","pending"),"AB")) + [("clean","-")]
            if policy == "closed":
                variants += [("extra_writer","-"),("missing_ack","-")]
            for (place,role),prefix in product(variants,("zero","A","B")):
                yield pair,mapping,queue,policy,place,role,prefix


def inspect(row,spec):
    pair,mapping,queue,policy,place,role,prefix = spec
    parents = [pair[i]["ticket"][1] for i in (0,1)]
    assert [row[k] for k in ("parents","mapping","queue","policy","place","role","prefix")] == [
        parents,mapping,queue,policy,place,role,prefix]
    lines = dict(zip("AB",mapping))
    jobs = {r:dict(role=r,parent=parents[i],line=lines[r],D_fuel=7) for i,r in enumerate("AB")}
    assert all(s["fuel"]==8 for s in pair.values())
    qstate = dict(generation=1,modulus=2,jobs=[jobs[r] for r in queue],completed=[],done=[])
    def ids(selected,generation):
        return [jobs[r]["parent"]+"@"+str(generation) for r in selected]
    fifo = deque()
    held = pending = None
    sealed = exited = joined = eof = sent_ack = admitted = killed = False
    extra = place == "extra_writer"
    generation, fuel = 1, 21
    counts = dict(X=0,Y=0)
    current = []
    old_effects = []
    reads = {}
    plan = None
    sent_before = []
    denied = refused = seals = joined_count = acks = probes = reservations = 0
    for e in row["events"]:
        op = e[0]
        if op=="writer":
            cmd,status=e[1:]
            assert not exited
            if cmd[0]=="send":
                packet,retain=cmd[1:]
                if sealed:
                    assert status=="sealed"
                    refused+=1
                else:
                    assert generation==1 and len(packet)==2 and packet[0]=="0"
                    assert retain==(role!="-" and packet[1]==lines[role])
                    assert status==("captured" if retain else "sent")
                    fifo.append(packet)
                    if retain:
                        assert held is None
                        held=packet
            elif cmd[0]=="seal":
                assert generation==2 and not sealed and status=="sealed"
                sealed=True
                seals+=1
            elif cmd[0]=="release":
                assert sealed and held and status=="released"
                fifo.append(held)
                held=None
            else:
                assert cmd==["finish"] and sealed and status==("flushed" if held else "closed")
                if held:
                    fifo.append(held)
                    held=None
                exited=True
        elif op=="take":
            assert pending is None and not eof
            if fifo:
                pending=fifo.popleft()
                assert e[1]==pending
            elif exited and not extra:
                assert e[1]=="eof"
                eof=True
            else:
                assert e[1]=="would_block"
        elif op=="joined":
            assert exited and not joined
            joined=True
            joined_count+=1
        elif op=="extra_closed":
            assert extra and not admitted and denied==3
            extra=False
        elif op=="ack_sent":
            assert exited and eof and not pending and not extra and not fifo and not held and not sent_ack
            if place=="missing_ack":
                assert denied==3
            sent_ack=True
            acks+=1
        elif op=="admit":
            assert generation==2 and sealed and not admitted
            evidence,allowed=e[1:]
            probes+=1
            if policy=="empty":
                assert evidence==2*len(fifo) and allowed==(not fifo)
            else:
                assert evidence==[joined,sent_ack] and allowed==(joined and sent_ack)
                if allowed:
                    assert eof and not held and not fifo and not pending and not extra
            denied+=not allowed
            if allowed:
                admitted=True
                reservations+=1
        elif op=="deliver":
            gen,source,packet,answer,measured=e[1:]
            assert generation==gen
            if source=="old":
                assert pending==packet and packet[0]=="0"
                pending=None
            else:
                assert source=="current" and generation>1 and packet[0]==str((generation-1)%2)
            emitted=int(packet[0])==(generation-1)%2
            expected={l:int(emitted and l==packet[1]) for l in "XY"}
            assert measured["delta"]==expected and answer==("emitted" if emitted else "rejected")
            for l,n in expected.items():
                counts[l]+=n
            assert measured["counts"]==counts
            fuel-=1+sum(measured["delta"].values())
            if generation<3:
                if source=="old" and generation==2:
                    old_effects.append((gen,packet,sum(measured["delta"].values())))
                else:
                    sent_before.append(packet)
            elif source=="old":
                old_effects.append((gen,packet,sum(measured["delta"].values())))
            else:
                current.append((killed,packet[1]))
        elif op=="advance":
            assert e[1]==generation and generation in (1,2)
            assert generation==1 or admitted
            assert sent_before==[str(generation-1)+lines[r] for r in queue]
            sent_before.clear()
            qstate["done"]=ids(queue,generation)
            assert e[2]==qstate and counts==dict.fromkeys("XY",generation)
            qstate["completed"].extend(qstate["done"])
            qstate.update(done=[],generation=generation+1)
            for j in qstate["jobs"]:
                j["D_fuel"]-=1
            generation+=1
            fuel-=1
        elif op=="killed":
            assert e[1]==-9 and not killed and generation==3 and row["boundary"]==wire(qstate)
            assert current==([] if prefix=="zero" else [(False,lines[prefix])])
            killed=True
        elif op=="read":
            l,val=e[1:]
            assert killed and l not in reads and val==counts[l]%2
            reads[l]=val
            fuel-=1
        else:
            assert op=="plan" and list(reads)==list("XY") and plan is None
            plan=[r for r in queue if reads[lines[r]]==0]
            assert e[1]==ids(plan,3)
    assert killed and eof and joined and admitted and seals==refused==joined_count==reservations==1
    assert [l for after,l in current if after]==[lines[r] for r in plan]
    qstate["done"]=ids(queue,3)
    assert row["final"]==wire(qstate)
    assert row["output"]==dict(epoch=0,bits={l:n%2 for l,n in counts.items()},fuel=fuel)
    assert row["end"]==dict(counts=counts,delta=dict.fromkeys("XY",0))
    if role!="-":
        assert old_effects==[(2 if policy=="closed" else 3,"0"+lines[role],int(policy=="empty"))]
    else:
        assert not old_effects
    expected_wait = 0
    if policy=="empty" and place=="fifo":
        expected_wait=1
    if policy=="closed":
        expected_wait=3 if place in ("extra_writer","missing_ack") else int(role!="-")
    assert denied==expected_wait and acks==int(policy=="closed") and probes==denied+1
    fresh=Counter(l for _,l in current)
    old=sum(n for _,_,n in old_effects)
    correct=(old==0 and fresh=={"X":1,"Y":1})
    total=tuple(counts[l]-2 for l in mapping)
    assert correct==(policy=="closed" or role=="-")
    if correct:
        assert fuel==(4 if role!="-" else 5)
    else:
        assert fuel==(1 if prefix==role else 5)
    return correct,total,old,denied,acks


def verify(path,profile):
    by_place=defaultdict(Counter)
    nrows=0
    with lzma.open(path,"rt") as f:
        rows=map(json.loads,f)
        for spec in cases(profile):
            row=next(rows)
            ok,total,old,denied,acks=inspect(row,spec)
            b=by_place[row["policy"]+"/"+row["place"]]
            b.update(dict(n=1,strict=int(ok),channel_11=int(total==(1,1)),old_pulses=old,waits=denied,acks=acks))
            nrows+=1
        assert next(rows,None) is None
    n=4 if profile=="deep" else 1
    assert nrows==48*n
    for place in ("held","fifo","pending"):
        weak=by_place["empty/"+place]
        assert weak["n"]==6*n and weak["strict"]==0 and weak["channel_11"]==4*n
        strong=by_place["closed/"+place]
        assert strong["n"]==strong["strict"]==strong["channel_11"]==6*n
    return dict(histories=nrows,sigkills=nrows,results=dict(by_place),
                evidence_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                assertions=dict(full_matrix=True,real_pipe_and_eof=True,real_writer_exit=True,
                                real_sigkill=True,all_origins_accounted=True,wait_controls=True))


if __name__=="__main__":
    args=argparse.ArgumentParser()
    args.add_argument("archive",type=Path)
    args.add_argument("--profile",choices=("fast","deep"),required=True)
    opt=args.parse_args()
    print(wire(verify(opt.archive,opt.profile)))
