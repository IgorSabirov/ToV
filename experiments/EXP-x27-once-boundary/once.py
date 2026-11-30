"""Research kernel. Stop or perform one more request from the actual first outcome."""
from itertools import product
from typing import NamedTuple

import combined as m
import kernel as k
import permit

PREPS=(*m.bench.PREPS,"live5")
NEXT={f"next/{load}/{word}/+{fuel}":(load,word,fuel)
      for load,word,fuel in product((1,2),permit.u.WORDS,(0,4))}


class After(NamedTuple):
    origin:m.State
    terminal:tuple

    @property
    def stage(self):
        return 7

    @property
    def budget(self):
        return self.origin.budget

    @property
    def readiness(self):
        return self.origin.readiness

    @property
    def core(self):
        return self.origin.core._replace(stage=7)


def roots(pilot=False):
    for c in k.preparations(pilot):
        for prep in (("bare",) if c.mode in k.POLICIES else PREPS):
            yield m.State(c,prep,load=2 if c.mode=="R2" else 1)


def commands(s):
    return (k.CONT,*NEXT) if isinstance(s,After) else m.commands(s)


def extend_terminal(term,r):
    return (*term,(r.issue,r.reason,r.memory))


def step(s,cmd):
    if isinstance(s,After):
        if cmd==k.CONT:
            return (),k.Leaf(s.terminal)
        load,word,add=NEXT[cmd]
        prev=s.origin
        c=prev.core
        energy,material,waste,unused=s.terminal[5]
        r=permit.continuation(prev.prep,c.operand1,prev.load,"0"+str(c.operand2),
                              energy,add,load,word)
        if r.answer is not None:
            energy-=1
            waste=min(3,waste+1)
        scored=k.outcome(-1 if r.answer is None else r.answer,word.count("1")%2)
        next_out=(scored,r.status,r.reason,r.issue,r.memory,(r.fuel,r.precursor),
                  (energy,material,waste,unused))
        return (),k.Leaf((*s.terminal,("follow",next_out)))
    c=s.core
    if s.prep=="live5" and c.stage==3 and cmd==k.CONT:
        sig,dst=m.step(s._replace(prep="live"),cmd)
        if isinstance(dst,m.State):
            dst=dst._replace(prep="live5")
            if dst.core.device==m.WR:
                assert sig[2]=="built"
                sig=(*sig[:4],sig[4]+1,sig[5])
        return sig,dst
    if c.device!=m.WR or cmd!=k.CONT or c.stage not in (4,6):
        return m.step(s,cmd)
    if c.stage==4:
        gate=permit.first(s.prep,c.operand1,s.load,"00")[0].answer is not None
        ready=(int(gate and c.energy>=1),int(gate and c.energy>=2))
        return ("readiness",*ready),s._replace(core=c._replace(stage=5,last=-1,readiness=ready))
    when=7+int(s.stress=="omega_delay")
    if c.energy<1:
        w=permit.factory(s.prep,c.operand1)
        r=permit.receipt(w,None,"RESOURCE_EXHAUSTED","no_bus_energy","NOT_REACHED")
        return (),k.Leaf(extend_terminal(m.finish(s,r.status,when,local=(r.fuel,r.precursor)).result,r))
    r,_=permit.first(s.prep,c.operand1,s.load,"0"+str(c.operand2))
    terminal_state=s
    bit=-1
    if r.answer is not None:
        bit=r.answer
        terminal_state=s._replace(core=c._replace(energy=c.energy-1,waste=min(3,c.waste+1)))
    term=extend_terminal(m.finish(terminal_state,r.status,when,bit,local=(r.fuel,r.precursor)).result,r)
    return ("local_action",term[2],r.status,r.issue,r.reason,r.memory,r.fuel,r.precursor),After(s,term)


def stop_step(s,cmd):
    sig,dst=step(s,cmd)
    if isinstance(dst,After):
        return (),k.Leaf(dst.terminal)
    return sig,dst
