"""Finite combined X27 candidate. The attached pair executes via its local tools."""
from typing import NamedTuple
import kernel as k
import bench

STRESS=("omega_0","omega_delay","omega_loss_E","omega_loss_M")
WR=3


class State(NamedTuple):
    core:k.State
    prep:str="bare"
    arm:str="R_int"
    load:int=1
    stress:str="omega_0"

    @property
    def stage(self):
        return self.core.stage

    @property
    def budget(self):
        return self.core.budget

    @property
    def readiness(self):
        return self.core.readiness


def roots(pilot=False):
    for c in k.preparations(pilot):
        for prep in (("bare",) if c.mode in k.POLICIES else bench.PREPS):
            yield State(c,prep,load=2 if c.mode=="R2" else 1)


def commands(s):
    return k.commands(s.core)


def finish(s,status,stage_time,bit=-1,local=()):
    c=s.core
    return k.Leaf(("terminal",k.outcome(c.operand1,c.target),k.outcome(bit,c.target),status,
                   stage_time,(c.energy,c.material,c.waste,0),"NA" if c.device==WR else c.health,
                   c.readiness,*((local,) if local else ())))


def local_stock(w):
    return w.f["D"],w.p["D"]


def repair(s):
    c=s.core
    def advance(**kw):
        return s._replace(core=c._replace(stage=4,last=-1,**kw))
    if s.arm=="R0":
        return (),advance()
    if s.arm=="R_ext":
        c=c._replace(energy=min(4,c.energy+1),material=min(3,c.material+1))
        s=s._replace(core=c)
    instruction=c.instruction if c.mode=="R2" and s.arm=="R_int" else 0
    read=("read","M_prod",instruction) if c.mode=="R2" and s.arm=="R_int" else ()
    has_shop=c.device==0 and s.prep!="bare"
    if c.energy<1 or c.material<1:
        loc=local_stock(bench.cut(s.prep,c.operand1)) if has_shop else ()
        return read,finish(s,"RESOURCE_EXHAUSTED",3,local=loc)
    if c.device==0:
        if not has_shop:
            return read,finish(s,"REPAIR_FAILED",3)
        effect,w=bench.assemble(s.prep,c.operand1)
        event=("local_repair",read,effect,c.operand1,*local_stock(w))
        if effect!="built":
            return event,finish(s,"REPAIR_FAILED",3,local=local_stock(w))
        kind,health=WR,-1
    else:
        event,kind,health=read,c.device,1+instruction
    return event,advance(device=kind,health=health,energy=c.energy-1,material=c.material-1,
                         waste=min(3,c.waste+1))


def work(s,bit):
    words=("0"+str(bit),) if s.load==1 else ("11","0"+str(bit))
    return bench.exercise(s.prep,s.core.operand1,s.core.operand1,words)


def step(s,command):
    c=s.core
    if command!=k.CONT or c.mode in k.POLICIES or c.stage<3:
        obs,dst=k.step(c,command)
        return obs,dst if isinstance(dst,k.Leaf) else s._replace(core=dst)
    if c.stage==3:
        return repair(s)
    def advance(**kw):
        return s._replace(core=c._replace(stage=c.stage+1,last=-1,**kw))
    if c.stage==4:
        gate=(work(s,0)[1]=="success" if c.device==WR else c.device!=0 and c.health>=s.load)
        ready=(int(gate and c.energy>=1),int(gate and c.energy>=2))
        return ("readiness",*ready),advance(readiness=ready)
    if c.stage==5:
        return ("read","M_task",c.memory),advance(operand2=c.memory,
                 energy=max(0,c.energy-int(s.stress=="omega_loss_E")),
                 material=max(0,c.material-int(s.stress=="omega_loss_M")))
    assert c.stage==6
    t=7+int(s.stress=="omega_delay")
    rebuilt=c.device==WR
    if not rebuilt and (c.device==0 or c.health<s.load):
        return (),finish(s,"APPARATUS_DEGRADED",t)
    if c.energy<1:
        local=local_stock(bench.assemble(s.prep,c.operand1)[1]) if rebuilt else ()
        return (),finish(s,"RESOURCE_EXHAUSTED",t,local=local)
    bit=c.operand2
    local=()
    if rebuilt:
        outputs,reason,f,p,_=work(s,bit)
        local=(f,p)
        if reason!="success":
            assert reason=="no_fuel"
            return (),finish(s,"RESOURCE_EXHAUSTED",t,local=local)
        assert outputs[-1]==bit and len(outputs)==s.load
        bit=outputs[-1]
    result=c._replace(energy=c.energy-1,waste=min(3,c.waste+1),health=-1 if rebuilt else c.health-1)
    return (),finish(s._replace(core=result),"SUCCESS",t,bit,local)
