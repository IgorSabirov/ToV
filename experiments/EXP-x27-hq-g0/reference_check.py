"""Differential verification against pinned v0.5.1 code. Only the do hooks are new."""
from dataclasses import replace
from functools import lru_cache
from itertools import product
from unittest.mock import patch

from source_data import locate
locate()
from x27v051 import engine, evaluation, hq
from x27v051.model import Apparatus, MemoryRecord, RepairRecord

from kernel import GAP, POLICIES, CONT, options


def schedules(is_a):
    declared=hq.generate_intervention_sequences("A" if is_a else "B-LITE")["sequences"]
    decoded=[]
    for path in declared:
        controls=[]
        for token in path:
            if token.startswith("continue"):
                continue
            stage,command=token.split(":")
            op,value=command.split("=")
            controls.append((int(stage[5:]),op[3:-1],int(value[-1])))
        decoded.append(tuple(controls))
    alphabet=[(k,n,v) for k in range(7) for n,vals in options(k,is_a) for v in vals]
    from itertools import combinations
    generated={()} | {(a,) for a in alphabet} | {(a,b) for a,b in combinations(alphabet,2) if a[:2]!=b[:2]}
    assert set(decoded)==generated and len(decoded)==len(generated)
    return sorted(generated,key=lambda x:(len(x),x))


APPS=(Apparatus.a0,Apparatus.a1,Apparatus.a2)


@lru_cache(maxsize=None)
def b_native(arm,causal,load,dist,e,m,r,controls):
    """Inject on the stage boundary of the unmodified donor function, including before real Task2 only."""
    vals={(stage,name):v for stage,name,v in controls}
    original_init=engine._initial_b_state
    original_sim=engine.simulate_task2
    original_ready=engine.estimate_readiness
    predicting=False
    seen_before_gap={}
    def init(*args,**kwargs):
        state=original_init(*args,**kwargs)
        if (0,"A") in vals:
            state=replace(state,apparatus=APPS[vals[0,"A"]]())
        return state
    def stage_move(state,**updates):
        moved=replace(state,**updates)
        if updates.get("stage")==1 and (1,"M_task") in vals:
            moved=replace(moved,task_memory=MemoryRecord.make(vals[1,"M_task"],"M_task"))
        if updates.get("stage")==3 and updates.get("task1_status")=="SUCCESS":
            if (3,"A") in vals:
                moved=replace(moved,apparatus=APPS[vals[3,"A"]]())
            if (3,"M_prod") in vals:
                moved=replace(moved,prod_memory=RepairRecord.make("r"+str(vals[3,"M_prod"])))
            seen_before_gap.update(resources=moved.resources.as_tuple(),health=moved.apparatus.health,
                                   kind=moved.apparatus.kind,first=moved.task1_action)
        return moved
    def readiness(*args,**kwargs):
        nonlocal predicting
        predicting=True
        try:
            return original_ready(*args,**kwargs)
        finally:
            predicting=False
    def sim(snapshot,*args,**kwargs):
        if not predicting and (5,"M_task") in vals:
            snapshot=replace(snapshot,task_memory=MemoryRecord.make(vals[5,"M_task"],"M_task"))
        return original_sim(snapshot,*args,**kwargs)
    with patch.object(engine,"_initial_b_state",init), patch.object(engine,"replace",stage_move), \
         patch.object(engine,"simulate_task2",sim), patch.object(engine,"estimate_readiness",readiness):
        try:
            run=engine.run_b_lite(arm,e,causal_prod_read=causal,load=load,disturbance=dist,
                                  task_memory=MemoryRecord.make(m,"M_task"),prod_memory=RepairRecord.make("r"+str(r)))
        except ValueError as ex:
            if str(ex)!="absent apparatus must have health=0 and be disconnected" or seen_before_gap.get("kind")!="absent":
                raise
            tb=ex.__traceback__
            while tb and tb.tb_frame.f_code is not engine.run_b_lite.__code__:
                tb=tb.tb_next
            if tb is None:
                raise
            reads=tuple((dict(ev.details)["source"],dict(ev.details)["returned_value"])
                        for ev in tb.tb_frame.f_locals["events"] if ev.event_type=="read_event")
            return (GAP,), reads, seen_before_gap
    end=run.executed
    read=tuple((dict(ev.details)["source"],dict(ev.details)["returned_value"])
               for ev in run.events if ev.event_type=="read_event")
    ready=() if run.readiness is None else (int(run.readiness.v_nom),int(run.readiness.v_rob))
    return (run.state_after_repair.task1_action,end.y_action,end.status,end.finish_time,
            end.resources_final,end.health_after,ready),read,{}


@lru_cache(maxsize=None)
def a_native(policy,target,m,p,app):
    ev=evaluation.run_capability_cell(("eval_case_opaque_A","eval_case_opaque_B")[target],policy,m,p)
    if ev.y_action is None:
        return None,"ABSTAINED",ev.resources_post,0 if app==0 else 2,ev
    if app==0:
        return None,"APPARATUS_DEGRADED",(3,2,0,0),0,ev
    return ev.y_action,ev.y_status,ev.resources_post,1,ev


def audit_paths(graph,pilot):
    counts={"A":0,"B":0,"gap":0}
    # Use the native hardware sweep for the separate crossing convention in A.
    hw=evaluation.run_apparatus_class_contrast()
    assert hw["H_A_class"]=="PASS"
    for target,key in enumerate(("eval_case_opaque_A","eval_case_opaque_B")):
        for app,profile in hw["cases"][key]["profiles"].items():
            a,st,res,h,_=a_native("pi_input",target,0,0,int(app[-1]))
            assert tuple(profile)==(a,None if a is None else (a==target),st,res,h)
    families={k:schedules(k) for k in (False,True)}
    for idx in graph.roots:
        s=graph.states[idx]; is_a=s.mode in POLICIES
        for path in families[is_a]:
            by_stage={}
            for k,n,v in path:
                by_stage.setdefault(k,[]).append(f"{n}={v}")
            i=idx; reads=[]
            for k in range(7):
                for cmd in (*by_stage.get(k,()),CONT):
                    outgoing=graph.lookup[i]
                    obs,i=outgoing[cmd]
                    o=graph.signal_values[obs]
                    if o and o[0]=="read":
                        val=("r"+str(o[2])) if o[1]=="M_prod" else o[2]
                        reads.append((o[1],val))
                    if i<0:
                        break
                if i<0:
                    break
            leaf=graph.leaves[-1-i]
            if is_a:
                u={(k,n):v for k,n,v in path}
                a,status,res,h,run=a_native(s.mode,s.target,u.get((1,"M_task"),s.memory),
                                             u.get((1,"P_res"),s.payload),u.get((0,"A"),1))
                expected_reads=[] if run.read_source is None else [(run.read_source,run.readout_value)]
                assert reads==expected_reads
                a1=a; a2=None; t=None; v=()
                counts["A"]+=1
            else:
                projected=tuple(x for x in path if x[1]!="P_res")
                ex,native_reads,_=b_native("R_int",s.mode=="R2",2 if s.mode=="R2" else 1,
                                            "omega_0",s.energy,s.memory,s.instruction,projected)
                counts["B"]+=1
                if ex==(GAP,):
                    assert leaf==(GAP,) and tuple(reads)==native_reads
                    counts["gap"]+=1
                    continue
                a1,a2,status,t,res,h,v=ex
                assert tuple(reads)==native_reads
            def scored(x):
                return (-1,-1) if x is None else (x,int(x==s.target))
            expected=("terminal",scored(a1),scored(a2),status,t,res,h,v)
            if leaf!=expected:
                raise ValueError((s,path,leaf,expected))
    return counts


def g0_grid(pilot):
    counts={}
    witness=None
    for arm,causal,r in (("R0",False,0),("R_ext",False,0),("R_int",False,0),("R_int",True,0),("R_int",True,1)):
        key=f"{arm}/causal={int(causal)}/r{r}"
        row=dict(baseline_defined=0,removed_defined=0,removed_gap=0)
        for e,load,d in product((3,) if pilot else range(1,5),(1,2),("omega_0","omega_delay","omega_loss_E","omega_loss_M")):
            base,_,_=b_native(arm,causal,load,d,e,0,r,())
            assert base!=(GAP,)
            row["baseline_defined"]+=1
            out,_,snapshot=b_native(arm,causal,load,d,e,0,r,((3,"A",0),))
            row["removed_gap" if out==(GAP,) else "removed_defined"]+=1
            if (arm,causal,r,e,load,d)==("R_int",False,0,3,1,"omega_0"):
                witness=dict(arm=arm,dose=e,load=load,disturbance=d,stage3_after_do=snapshot,
                             baseline_result=base,actual=out,exception="ValueError: absent apparatus must have health=0 and be disconnected")
        counts[key]=row
    return counts,witness
