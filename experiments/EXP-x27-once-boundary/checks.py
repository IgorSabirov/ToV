"""Direct local controls. Explicitly compare emitted actions with the two account books."""
from collections import Counter
from copy import deepcopy
from itertools import product

import permit


def checked(w,slot,load,word,i):
    mark=len(w.log)
    start=w.f["D"]
    tools=w.tools.copy()
    disabled=set(w.disabled)
    r=permit.request(w,slot,load,word,i)
    events=w.log[mark:]
    ops=[e for e in events if e["op"] in ("read","write","action") and "failure" not in e]
    assert start-r.fuel==len(ops) and w.pending is None
    assert tools==w.tools and disabled==w.disabled and not w.source_on
    for op in ops:
        assert op["used"]==("D.1.R" if op["op"]=="read" else "D.1.W")
    actions=[e["out"] for e in ops if e["op"]=="action"]
    assert actions==([] if r.answer is None else [word.count("1")%2])
    return r


def local_controls(emit):
    u=permit.u
    pairs=Counter()
    for slot,original,fresh in product((0,1),u.WORDS,u.WORDS):
        firsts=[]
        for prep in ("live","live5"):
            w=deepcopy(permit.factory(prep,slot))
            mark=len(w.log)
            r=checked(w,slot,2,original,0)
            firsts.append(r.answer)
            assert r.answer==original.count("1")%2 and r.fuel==0
            assert (r.issue,r.memory)==(("ISSUE_FAILED","job") if prep=="live" else ("ISSUED","D.once"))
            emit(["paired_first",prep,slot,original,fresh,r,w.log[mark:]])
            for add in (0,4):
                nxt=deepcopy(w)
                start=len(nxt.log)
                permit.stock(nxt,add,27)
                second=checked(nxt,slot,1,fresh,1)
                ok=prep=="live5" and add==4
                assert second.answer==(fresh.count("1")%2 if ok else None)
                assert second.fuel==(add if prep=="live" else 0)
                if prep=="live":
                    assert second.reason=="no_local_record"
                elif add==0:
                    assert second.reason=="no_fuel" and second.memory=="D.once"
                else:
                    assert second.issue=="NOT_DUE" and second.memory=="job"
                pairs[f"{prep}/+{add}/"+second.status]+=1
                emit(["paired_next",prep,slot,original,fresh,add,second,nxt.log[start:]])
        assert firsts[0]==firsts[1]
    totals=Counter()
    for f,slot,load,word in product(range(10),(0,1),(1,2),u.WORDS):
        w=deepcopy(permit.factory("live",slot))
        permit.stock(w,f-4,14)
        r=checked(w,slot,load,word,0)
        assert (r.answer is not None)==(f>=4)
        assert r.issue==("NOT_REACHED" if f<4 else "ISSUE_FAILED" if f==4 else "ISSUED")
        assert r.fuel==max(0,f-5)
        assert r.memory==("D.m1" if f<2 else "job" if f<=4 else "D.once")
        totals[r.status+"/"+r.issue]+=1
        emit(["stock",f,slot,load,word,r])
    for slot,load,bad in product((0,1),(1,2),("version","checksum","address")):
        w=deepcopy(permit.factory("live",slot))
        rec=w.memory
        if bad=="version":
            w.memory=u.encode("other",rec.bits)
        elif bad=="checksum":
            w.memory=u.Record(rec.id,rec.bits,1-rec.parity)
        else:
            w.memory=u.encode(rec.id,"0"+str(1-slot))
        r=checked(w,slot,load,"00",0)
        assert r.answer is None and r.status=="REQUEST_REFUSED"
        assert r.reason=={"version":"no_local_record","checksum":"bad_checksum","address":"wrong_address"}[bad]
        emit(["corrupt",slot,load,bad,r])
    return dict(paired_histories=32,first_requests=64,paired_outcomes=dict(pairs),
                stock_cells=sum(totals.values()),stock_outcomes=totals,record_controls=12)


def rich(emit):
    from x27v051 import engine
    from x27v051.model import Apparatus,MemoryRecord,ResourceVector
    from dataclasses import replace
    from functools import lru_cache
    @lru_cache(None)
    def native(h,e,waste,bit,load):
        snap=replace(engine._initial_b_state(4),stage=4,time=4,source_off=True,
                     apparatus=Apparatus.a2(h),resources=ResourceVector(e,0,waste,0),
                     task_memory=MemoryRecord.make(bit,"M_task"))
        result=engine.simulate_task2(snap,"omega_0",load=load)
        return result.health_after,result.resources_final,result.y_action
    count=0
    for n in (1,2,3):
        for slot,loads,words in product((0,1),product((1,2),repeat=n),product(permit.u.WORDS,repeat=n)):
            w=deepcopy(permit.factory("live",slot))
            permit.stock(w,20,14)
            h,e,waste=2,4,0
            rows=[]
            for i,(load,word) in enumerate(zip(loads,words)):
                r=checked(w,slot,load,word,i)
                h,res,ans=native(h,e,waste,word.count("1")%2,load)
                e,_,waste,_=res
                assert r.answer==ans and h=={"D.m1":2,"D.once":1,"job":0}[r.memory]
                rows.append([ans,h,r])
            emit(["series",slot,loads,words,rows])
            count+=1
    assert count==1168
    return count
