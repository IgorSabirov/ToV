"""Exhaustive controls for the combined state machine and its public observer."""
from collections import Counter
from itertools import product
from unittest.mock import patch
import kernel as k
import quotient as q
import reference_check as ref
import refusal
import bench
import combined as m


def context_ids(g,mode,stages):
    return [i for i,s in enumerate(g.states) if s.stage in stages and mode in (None,s.core.mode)]


def census(emit,pilot):
    with patch.multiple(q,preparations=m.roots,step=m.step,commands=m.commands):
        g=q.Graph(pilot)
    rounds=g.refine()
    with patch.object(q,"step",refusal.candidate_step):
        bare=q.Graph(pilot)
    bare.refine()
    assert not any(g.unsafe)
    indexes=[g.ids[m.State(s,load=2 if s.mode=="R2" else 1)] for s in bare.states]
    assert q.equivalent_partitions(bare.parts,[g.parts[j] for j in indexes])
    for i,j in enumerate(indexes):
        assert set(bare.lookup[i])==set(g.lookup[j])
        for a,(o,x) in bare.lookup[i].items():
            obs,y=g.lookup[j][a]
            assert bare.signal_values[o]==g.signal_values[obs]
            assert y==indexes[x] if x>=0 else y<0 and bare.leaves[-1-x]==g.leaves[-1-y]
    counters=Counter()
    for i,s in enumerate(g.states):
        c=s.core
        assert 0<=c.energy<=4 and 0<=c.material<=3 and 0<=c.waste<=3
        assert (c.device,c.health)==(0,0) if c.device==0 else (c.health==-1 if c.device==m.WR else 0<=c.health<=2)
        assert set(g.lookup[i])==set(m.commands(s))
        for a,(o,j) in g.lookup[i].items():
            if j>=0:
                nxt=g.states[j]
                assert nxt.stage>s.stage or nxt.stage==s.stage and nxt.budget<s.budget
                if nxt.core.device==m.WR and c.device!=m.WR:
                    assert c.stage==3 and c.device==0 and nxt.stage==4 and c.energy-nxt.core.energy==1
                    assert c.material-nxt.core.material==1 and g.signal_values[o][2]=="built"
                    counters["birth_edges"]+=1
            else:
                leaf=g.leaves[-1-j]
                assert leaf[0]=="terminal" and all(v>=0 for v in leaf[5])
                if leaf[4]==3:
                    assert leaf[2]==(-1,-1) and leaf[7]==()
                if len(leaf)>8:
                    assert min(leaf[8])>=0
        emit(["state",s,g.parts[i],g.edges[i]])
    emit(["graph_keys",g.roots,g.signal_values,g.leaves])
    contexts={}
    for ctx,(mode,stages) in refusal.DOMAINS.items():
        ids=context_ids(g,mode,stages)
        contexts[ctx]={"states":len(ids),"classes":len({g.parts[i] for i in ids}),
                       "bare_classes":len({g.parts[i] for i in ids if g.states[i].prep=="bare"})}
    plans={}
    for is_a in (True,False):
        plans[is_a]=[tuple(cmd for stage in range(7) for cmd in
                      (*[f"{n}={v}" for j,n,v in p if j==stage],k.CONT)) for p in ref.schedules(is_a)]
    outcomes=Counter()
    for root in g.roots:
        s=g.states[root]
        for word in plans[s.core.mode in k.POLICIES]:
            leaf=refusal.follow(g,root,word)
            outcomes[leaf[3]]+=1
    return dict(roots=len(g.roots),states=len(g.states),edges=sum(map(len,g.edges)),rounds=rounds,
                complete_classes=len(set(g.parts)),contexts=contexts,birth_edges=counters["birth_edges"],
                leaves=len(g.leaves),gap_edges=0,paths=sum(outcomes.values()),statuses=dict(outcomes),
                budget_projection_states=len(indexes))


def path(s,removed):
    events=[]
    for stage in range(7):
        if stage==3 and removed:
            _,s=m.step(s,"A=0")
        obs,s=m.step(s,k.CONT)
        events.append((stage,obs))
        if isinstance(s,k.Leaf):
            return events,s.result
    raise ValueError("path did not terminate")


def grid(emit,pilot):
    counts=Counter()
    detail={}
    modes=(("R0",False,0),("R_ext",False,0),("R_int",False,0),("R_int",True,0),("R_int",True,1))
    for (arm,causal,r),e,load,bit,prep in product(modes,(3,) if pilot else range(1,5),
                                                  (1,2),(0,1),bench.PREPS):
        terminals=[]
        for dist in m.STRESS:
            c=k.State("R2" if causal else "R1",bit,bit,0,r,1,2,e)
            root=m.State(c,prep,arm,load,dist)
            for removed in (False,True):
                trace,leaf=path(root,removed)
                controls=((3,"A",0),) if removed else ()
                old,reads,snapshot=ref.b_native(arm,causal,load,dist,e,bit,r,controls)
                actual_reads=[]
                for _,sig in trace:
                    sig=sig[1] if sig and sig[0]=="local_repair" else sig
                    if sig and sig[0]=="read":
                        actual_reads.append((sig[1],"r"+str(sig[2]) if sig[1]=="M_prod" else sig[2]))
                assert tuple(actual_reads)==reads or old==(k.GAP,) and tuple(actual_reads[:len(reads)])==reads
                if old!=(k.GAP,):
                    a,b,st,t,res,h,ready=old
                    scored=lambda v:k.outcome(-1 if v is None else v,bit)
                    assert leaf[:8]==("terminal",scored(a),scored(b),st,t,res,h,ready)
                else:
                    if prep not in ("live","boost"):
                        assert leaf[3]=="REPAIR_FAILED" and leaf[4]==3 and leaf[6]==0
                        energy,material,waste,unused=snapshot["resources"]
                        if arm=="R_ext":
                            energy,material=min(4,energy+1),min(3,material+1)
                        assert leaf[5]==(energy,material,waste,unused) and leaf[1]==(bit,1)
                        if prep!="bare":
                            assert leaf[8]==m.local_stock(bench.cut(prep,bit))
                    else:
                        assert leaf[6]=="NA" and leaf[4] in (7,8)
                        assert (leaf[3]=="SUCCESS")==((load==1 or prep=="boost") and
                               e-int(arm!="R_ext")-1-int(dist=="omega_loss_E")>=1)
                counts["paths"]+=1
                counts["native_defined" if old!=(k.GAP,) else "formerly_gap"]+=1
                if removed:
                    terminals.append(leaf)
                    if (arm,causal,r,e,bit)==("R_int",False,0,4,0):
                        detail.setdefault(prep,{}).setdefault(str(load),[]).append(leaf[3])
                emit(["g0",arm,causal,r,e,load,bit,prep,dist,int(removed),trace,leaf])
        readiness=terminals[0][7]
        if readiness:
            passes=[v[3]=="SUCCESS" for v in terminals]
            assert readiness==(int(passes[0]),int(all(passes)))
    return dict(counts=counts,at_dose4=detail,native_rating_control=refusal.load_test())


def bench_test(emit):
    result={}
    for prep,slot in product(bench.MODES,(0,1)):
        cut=bench.cut(prep,slot)
        status,w=bench.assemble(prep,slot)
        emit(["assembly",prep,slot,cut.log,w.log])
        if prep not in ("live","boost"):
            assert status==("no_precursor" if prep=="scarce" else "no_manipulator")
            continue
        assert status=="built"
        for load,address,loss in product((1,2),(0,1),(0,1)):
            total=passed=0
            for words in product(bench.u.WORDS,repeat=load):
                outputs,why,f,p,log=bench.exercise(prep,slot,address,words,loss)
                ok=why=="success"
                assert ok==(address==slot and w.f["D"]-loss>=3*load)
                if ok:
                    assert outputs==tuple(v.count("1")%2 for v in words)
                charged=sum(e["op"] in ("write","read","action") and "failure" not in e for e in log)
                assert w.f["D"]-loss-f==charged and p==w.p["D"]
                emit(["load",prep,slot,address,words,loss,outputs,why,log])
                total+=1
                passed+=ok
            dest=result.setdefault(f"{prep}/L{load}/same{int(address==slot)}/loss{loss}",[0,0])
            dest[0]+=passed
            dest[1]+=total
    return result
