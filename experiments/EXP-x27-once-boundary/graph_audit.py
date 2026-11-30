"""Exhaustive graph, one-step baseline, G0 grid and continued-path controls."""
from collections import Counter
from itertools import product
from unittest.mock import patch

import combined as m
import kernel as k
import once
import permit
import quotient as q
import reference_check as ref
import refusal


def graph(pilot,one_step):
    with patch.multiple(q,preparations=once.roots,commands=once.commands,
                        step=once.stop_step if one_step else once.step):
        g=q.Graph(pilot)
    rounds=g.refine()
    assert not any(g.unsafe)
    return g,rounds


def contexts(g):
    out={}
    for name,(mode,stages) in refusal.DOMAINS.items():
        ids=[i for i,s in enumerate(g.states) if s.stage in stages and mode in (None,s.core.mode)]
        def classes(rows):
            return len({g.parts[i] for i in rows})
        out[name]=dict(states=len(ids),classes=classes(ids),
                       original_eight=classes(i for i in ids if g.states[i].prep!="live5"),
                       bare=classes(i for i in ids if g.states[i].prep=="bare"))
    return out


def next_oracle(term,cmd):
    load,word,add=once.NEXT[cmd]
    energy,material,waste,unused=term[5]
    f,p=term[8]
    f+=add
    mem=term[9][2]
    assert mem in ("job","D.once")
    if energy<1:
        status,reason="RESOURCE_EXHAUSTED","no_bus_energy"
    elif mem!="D.once" or load==2:
        status,reason="REQUEST_REFUSED","no_local_record"
    elif f<4:
        status,reason="RESOURCE_EXHAUSTED","no_fuel"
        if f>=2:
            mem="job"
        f=0
    else:
        bit=word.count("1")%2
        return ((bit,1),"SUCCESS","ok","NOT_DUE","job",(f-4,p),(energy-1,material,min(3,waste+1),unused))
    return ((-1,-1),status,reason,"NOT_REACHED",mem,(f,p),(energy,material,waste,unused))


def census(emit,pilot):
    g,rounds=graph(pilot,False)
    restricted,_=graph(pilot,True)
    with patch.object(q,"step",refusal.candidate_step):
        bare=q.Graph(pilot)
    bare.refine()
    indexes=[g.ids[m.State(c,load=2 if c.mode=="R2" else 1)] for c in bare.states]
    assert q.equivalent_partitions(bare.parts,[g.parts[i] for i in indexes])
    for i,j in enumerate(indexes):
        assert g.lookup[j].keys()==bare.lookup[i].keys()
        for cmd,(o,x) in bare.lookup[i].items():
            ob,y=g.lookup[j][cmd]
            assert bare.signal_values[o]==g.signal_values[ob]
            assert y==indexes[x] if x>=0 else y<0 and g.leaves[-1-y]==bare.leaves[-1-x]

    boundary_nodes=0
    emit(["keys",g.roots,g.signal_values,g.leaves])
    for i,s in enumerate(g.states):
        assert g.lookup[i].keys()==set(once.commands(s))
        c=s.core
        assert 0<=c.energy<=4 and 0<=c.material<=3 and 0<=c.waste<=3
        assert (c.health==0 if c.device==0 else c.health==-1 if c.device==m.WR else 0<=c.health<=2)
        if isinstance(s,once.After):
            boundary_nodes+=1
            for cmd,(_,j) in g.lookup[i].items():
                assert j<0
                leaf=g.leaves[-1-j]
                expected=s.terminal if cmd==k.CONT else (*s.terminal,("follow",next_oracle(s.terminal,cmd)))
                assert leaf==expected
        for _,_,j in g.edges[i]:
            if j>=0:
                ns=g.states[j]
                assert ns.stage>s.stage or ns.stage==s.stage and ns.budget<s.budget
            else:
                term=g.leaves[-1-j]
                assert term[0]=="terminal" and min(term[5])>=0
        emit(["node",s.stage,s.budget,s.readiness,s.core.mode,
              s.origin.prep if isinstance(s,once.After) else s.prep,s,g.parts[i],g.edges[i]])
    plans={}
    for is_a in (True,False):
        plans[is_a]=[tuple(cmd for stage in range(7) for cmd in
                     (*[f"{n}={v}" for j,n,v in p if stage==j],k.CONT)) for p in ref.schedules(is_a)]
    statuses,issue=Counter(),Counter()
    extra=Counter()
    for root in g.roots:
        for word in plans[g.states[root].core.mode in k.POLICIES]:
            i=root
            for cmd in word:
                _,i=g.lookup[i][cmd]
                if i<0:
                    break
            if i>=0:
                assert isinstance(g.states[i],once.After)
                for cmd in once.NEXT:
                    _,dst=g.lookup[i][cmd]
                    extra[g.leaves[-1-dst][-1][1][1]]+=1
                _,i=g.lookup[i][k.CONT]
            term=g.leaves[-1-i]
            statuses[term[3]]+=1
            if len(term)>9:
                issue[term[9][0]]+=1
    single=contexts(restricted)
    full=contexts(g)
    # Continuing can split old classes, but cannot hide a previously distinct stop observation.
    for name,(mode,stages) in refusal.DOMAINS.items():
        pairs={(g.parts[g.ids[s]],restricted.parts[i]) for i,s in enumerate(restricted.states)
               if s.stage in stages and mode in (None,s.core.mode)}
        assert len(pairs)==full[name]["classes"]
    return dict(roots=len(g.roots),states=len(g.states),edges=sum(map(len,g.edges)),leaves=len(g.leaves),
                boundary_nodes=boundary_nodes,boundary_edges=boundary_nodes*len(once.NEXT),
                rounds=rounds,all_classes=len(set(g.parts)),gap_edges=0,stop_only=single,full=full,
                original_schedules=sum(statuses.values()),statuses=statuses,issue=issue,
                additional_paths=sum(extra.values()),follow_status=extra)


def one_path(s,remove):
    reads=[]
    for stage in range(7):
        if stage==3 and remove:
            _,s=once.step(s,"A=0")
        signal,s=once.step(s,k.CONT)
        if signal and signal[0]=="local_repair":
            signal=signal[1]
        if signal and signal[0]=="read":
            reads.append((signal[1],"r"+str(signal[2]) if signal[1]=="M_prod" else signal[2]))
        if isinstance(s,k.Leaf):
            return s.result,tuple(reads)
    assert isinstance(s,once.After)
    return s.terminal,tuple(reads)


def grid(emit,pilot):
    modes=(("R0",False,0),("R_ext",False,0),("R_int",False,0),("R_int",True,0),("R_int",True,1))
    counts=Counter()
    for (arm,causal,r),e,load,bit,prep,remove in product(modes,(3,) if pilot else range(1,5),
                 (1,2),(0,1),once.PREPS,(False,True)):
        terms=[]
        for stress in m.STRESS:
            core=k.State("R2" if causal else "R1",bit,bit,0,r,1,2,e)
            term,reads=one_path(m.State(core,prep,arm,load,stress),remove)
            old,rd,_=ref.b_native(arm,causal,load,stress,e,bit,r,((3,"A",0),) if remove else ())
            if old!=(k.GAP,):
                a,b,st,t,res,h,v=old
                scored=lambda val:k.outcome(-1 if val is None else val,bit)
                assert term[:8]==("terminal",scored(a),scored(b),st,t,res,h,v) and reads==rd
                counts["native_defined"]+=1
            else:
                counts["native_gap_completed"]+=1
                assert reads[:len(rd)]==rd
                built=prep in ("live","live5","boost")
                if not built:
                    assert term[3]=="REPAIR_FAILED" and term[4]==3
                else:
                    enough=e-int(arm!="R_ext")-1-int(stress=="omega_loss_E")>=1
                    assert (term[3]=="SUCCESS")==enough
                    expected="NOT_REACHED" if not enough else ("ISSUE_FAILED" if prep=="live" else "ISSUED")
                    assert term[9][0]==expected
            terms.append(term)
            emit(["g0",arm,causal,r,e,load,bit,prep,remove,stress,term,reads])
        if terms[0][7]:
            passed=[t[3]=="SUCCESS" for t in terms]
            assert terms[0][7]==(int(passed[0]),int(all(passed)))
    return dict(counts)


def integrated_pairs(emit):
    matched=0
    for slot,bit,fresh in product((0,1),(0,1),permit.u.WORDS):
        pair=[]
        for prep in ("live","live5"):
            s=m.State(k.State("R2",slot,slot,0,1,1,2,4),prep,load=2)
            for stage in range(7):
                if stage in (3,5):
                    _,s=once.step(s,"A=0" if stage==3 else f"M_task={bit}")
                _,s=once.step(s,k.CONT)
            assert isinstance(s,once.After)
            term=s.terminal
            assert term[2]==k.outcome(bit,slot) and term[5]==(1,1,3,0) and term[8]==(0,0)
            _,dst=once.step(s,f"next/1/{fresh}/+4")
            out=dst.result[-1][1]
            assert out[1]==("SUCCESS" if prep=="live5" else "REQUEST_REFUSED")
            assert out[5]==((0,0) if prep=="live5" else (4,0))
            assert out[6]==((0,1,3,0) if prep=="live5" else (1,1,3,0))
            pair.append(term[:9])
            emit(["integrated_pair",prep,slot,bit,fresh,term,out])
        assert pair[0]==pair[1]
        matched+=1
    return matched
