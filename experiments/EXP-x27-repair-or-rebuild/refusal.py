"""Complete the registered partial graph with one observable repair refusal."""
from collections import Counter, defaultdict
from dataclasses import replace
from itertools import product
from unittest.mock import patch

import kernel as k
import quotient
import reference_check as ref
from x27v051 import engine
from x27v051.model import Apparatus, ResourceVector, Status
from x27v051.resources import EXTERNAL_INJECTION, apply_operation

STRESS = ("omega_0", "omega_delay", "omega_loss_E", "omega_loss_M")
DOMAINS = {
    "H-Q-task": (None, {1,2,5,6}), "H-Q-control": (None, {0,1,2,3,5,6}),
    "H-Q-R1": ("R1", {1,2,3,5,6}), "H-Q-R2": ("R2", {1,2,3,5,6}),
}


def candidate_step(s, cmd):
    if (cmd == k.CONT and s.stage == 3 and s.mode in ("R1","R2") and s.device == 0
            and s.energy >= 1 and s.material >= 1):
        signal = ("read","M_prod",s.instruction) if s.mode == "R2" else ()
        result = ("terminal", k.outcome(s.operand1,s.target), (-1,-1), Status.REPAIR_FAILED.value,
                  3, (s.energy,s.material,s.waste,0), 0, ())
        return signal, k.Leaf(result)
    return k.step(s,cmd)


def end_ref(graph, idx):
    return graph.leaves[-1-idx] if idx < 0 else idx


def follow(graph, idx, commands):
    for cmd in commands:
        _, idx = graph.lookup[idx][cmd]
        if idx < 0:
            return end_ref(graph, idx)
    raise ValueError("unterminated path")


def graph_test(emit, pilot):
    old = quotient.Graph(pilot)
    with patch.object(quotient, "step", candidate_step):
        new = quotient.Graph(pilot)
    rounds = [old.refine(), new.refine()]
    assert old.states == new.states and old.roots == new.roots
    changed = 0
    for i, state in enumerate(old.states):
        assert old.lookup[i].keys() == new.lookup[i].keys()
        for cmd, (signal,dst) in old.lookup[i].items():
            ns, ndst = new.lookup[i][cmd]
            assert old.signal_values[signal] == new.signal_values[ns]
            a,b = end_ref(old,dst), end_ref(new,ndst)
            if a == (k.GAP,):
                assert b == ("terminal",k.outcome(state.operand1,state.target),(-1,-1),
                             "REPAIR_FAILED",3,(state.energy,state.material,state.waste,0),0,())
                changed += 1
            else:
                assert a == b
        emit(dict(type="X27_partition", state_id=i, state=state, old=old.parts[i], new=new.parts[i]))
    assert not any(new.unsafe)
    partitions = {}
    for context, (mode, stages) in DOMAINS.items():
        fwd, rev = defaultdict(set), defaultdict(set)
        for i,s in enumerate(old.states):
            if s.stage in stages and mode in (None,s.mode):
                fwd[old.parts[i]].add(new.parts[i])
                rev[new.parts[i]].add(old.parts[i])
        partitions[context] = dict(old=len(fwd), new=len(rev), split=sum(len(v)>1 for v in fwd.values()),
                                   merged=sum(len(v)>1 for v in rev.values()))
    native = ref.audit_paths(old,pilot)
    schedules = {}
    for a in (True,False):
        schedules[a] = []
        for p in ref.schedules(a):
            commands = []
            for stage in range(7):
                commands.extend(f"{name}={v}" for j,name,v in p if stage == j)
                commands.append(k.CONT)
            schedules[a].append(commands)
    paths = Counter()
    for root in old.roots:
        for cmds in schedules[old.states[root].mode in k.POLICIES]:
            a,b = follow(old,root,cmds),follow(new,root,cmds)
            if a == (k.GAP,):
                assert b[3] == "REPAIR_FAILED"
                paths["completed"] += 1
            else:
                assert a == b
                paths["preserved"] += 1
    assert paths["completed"] == native["gap"]
    return dict(roots=len(old.roots), states=len(old.states), edges=sum(map(len,new.edges)),
                changed_edges=changed, paths=dict(paths), contexts=partitions, rounds=rounds)


def grid(emit,pilot):
    summary = {}
    for arm,causal,r in (("R0",False,0),("R_ext",False,0),("R_int",False,0),("R_int",True,0),("R_int",True,1)):
        counts = Counter()
        for e,load,d in product((3,) if pilot else range(1,5),(1,2),STRESS):
            args = (arm,causal,load,d,e,0,r)
            base,_,_ = ref.b_native(*args, ())
            actual, reads, snap = ref.b_native(*args, ((3,"A",0),))
            assert base != (k.GAP,)
            if actual == (k.GAP,):
                assert snap["kind"] == "absent" and snap["health"] == 0
                res = ResourceVector.from_tuple(snap["resources"])
                if arm == "R_ext":
                    res = apply_operation(res,name="external_injection",inflow=EXTERNAL_INJECTION).resources
                assert res.energy >= 1 and res.material >= 1
                value = (snap["first"],None,Status.REPAIR_FAILED.value,3,res.as_tuple(),0,())
                reason = "NO_REPAIR_TARGET"
            else:
                value,reason = actual,None
            counts[value[2]] += 1
            emit(dict(type="G0_pair", key=args, before=base, original_after=actual, candidate_after=value,
                      diagnostic=reason, reads=reads))
        summary[f"{arm}/causal={int(causal)}/r{r}"] = dict(counts)
    return summary


def load_test():
    ans={}
    for h,load in product((1,2),(1,2)):
        bridge = Apparatus("substitute",h,True,"port-main","D.1.W+D.1.R","D","conditional-rating")
        state = replace(engine._initial_b_state(2),stage=4,time=4,source_off=True,apparatus=bridge,
                        resources=ResourceVector(2,0,0,0),task1_read=0,task1_operand=0,
                        task1_action=0,task1_status="SUCCESS")
        statuses = {d:engine.simulate_task2(state,d,load=load).status for d in STRESS}
        expected = "SUCCESS" if h >= load else "APPARATUS_DEGRADED"
        assert set(statuses.values()) == {expected}
        ans[f"h{h}/load{load}"] = statuses
    return ans
