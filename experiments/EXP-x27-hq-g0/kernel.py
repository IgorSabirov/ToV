"""Stage adapter for the finite profile declared in PREREG.md. No GAP repair."""
from itertools import product
from typing import NamedTuple

POLICIES = ("pi_M", "pi_P", "pi_fixed", "pi_none", "pi_input")
OPTIONS = {0: (("A", (0, 1, 2)),),
           1: (("M_task", (0, 1)), ("P_res", (0, 1))),
           3: (("A", (0, 1, 2)), ("M_prod", (0, 1))),
           5: (("M_task", (0, 1)), ("P_res", (0, 1)))}
GAP = "UNDEFINED_ABSENT_APPARATUS_HEALTH"
CONT = "continue"


class State(NamedTuple):
    mode: str
    target: int
    memory: int
    payload: int
    instruction: int
    device: int
    health: int
    energy: int
    material: int = 2
    waste: int = 0
    stage: int = 0
    budget: int = 2
    last: int = -1
    operand1: int = -1
    operand2: int = -1
    readiness: tuple = ()


class Leaf(NamedTuple):
    # A reports no native terminal time and no stage-4 readiness.
    result: tuple


def preparations(pilot=False):
    for policy, target, m, p in product(POLICIES, range(2), range(2), range(2)):
        if not pilot or (target, p) == (0, 0):
            yield State(policy, target, m, p, 0, 1, 2, 3)
    for mode, target, m, p, r, e in product(("R1","R2"), range(2), range(2),
                                              range(2), range(2), range(1,5)):
        if not pilot or (target, p, r, e) == (0, 0, 0, 3):
            yield State(mode, target, m, p, r, 1, 2, e)


def options(stage, is_a):
    pairs = OPTIONS.get(stage, ())
    return pairs[:1] if is_a and stage == 3 else pairs


def commands(s):
    yield CONT
    if s.budget:
        for i, (name, values) in enumerate(options(s.stage, s.mode in POLICIES)):
            if i > s.last:
                for value in values:
                    yield f"{name}={value}"


def outcome(bit, target):
    return (bit, int(bit == target)) if bit >= 0 else (-1, -1)


def step(s, command):
    """Return (transition observation, successor). Leaf values never enter state space."""
    if command != CONT:
        name, raw = command.split("=")
        v = int(raw)
        names = [n for n,_ in options(s.stage,s.mode in POLICIES)]
        index = names.index(name)
        if not s.budget or index <= s.last or v not in dict(options(s.stage,s.mode in POLICIES))[name]:
            raise ValueError("illegal intervention")
        updates = {"budget":s.budget-1, "last":index}
        if name == "A":
            updates.update(device=v, health=0 if v==0 else 2)
        else:
            updates[{"M_task":"memory", "P_res":"payload", "M_prod":"instruction"}[name]] = v
        return (), s._replace(**updates)
    k = s.stage
    def advance(**updates):
        return s._replace(stage=k+1,last=-1,**updates)
    def terminal(status, action=-1, energy=None, material=None, waste=None, health=None):
        is_a = s.mode in POLICIES
        first = action if is_a or k<=2 else s.operand1
        second = action if not is_a and k==6 else -1
        finish = None if is_a else (7 if k==6 else 3)
        return Leaf(("terminal",outcome(first,s.target),outcome(second,s.target),status,finish,
                     (s.energy if energy is None else energy, s.material if material is None else material,
                      s.waste if waste is None else waste, 0), s.health if health is None else health,s.readiness))
    if k == 0:
        return (), advance()
    if k == 1:
        if s.mode == "pi_P":
            return ("read","P_res",s.payload), advance(operand1=s.payload)
        if s.mode in ("pi_fixed","pi_input","pi_none"):
            return (), advance(operand1=-1 if s.mode=="pi_none" else 0)
        return ("read","M_task",s.memory), advance(operand1=s.memory)
    if k == 2:
        if s.operand1 < 0:
            return (), terminal("ABSTAINED")
        if s.device == 0 or s.health < 1:
            return (), terminal("APPARATUS_DEGRADED")
        if s.energy < 1:
            return (), terminal("RESOURCE_EXHAUSTED")
        cost = dict(energy=s.energy-1,waste=min(3,s.waste+1),health=s.health-1)
        event = ("action1",*outcome(s.operand1,s.target),"SUCCESS")
        if s.mode in POLICIES:
            return event, terminal("SUCCESS",s.operand1,**cost)
        return event, advance(**cost)
    if k == 3:
        instruction = s.instruction if s.mode=="R2" else 0
        read = ("read","M_prod",instruction) if s.mode=="R2" else ()
        if s.energy < 1 or s.material < 1:
            return read, terminal("RESOURCE_EXHAUSTED")
        if s.device == 0:
            return read, Leaf((GAP,))
        return read, advance(energy=s.energy-1,material=s.material-1,waste=min(3,s.waste+1),
                             health=instruction+1)
    load = 2 if s.mode=="R2" else 1
    if k == 4:
        # All reachable records valid. Material loss is immaterial; delay finishes at 8 <= 9.
        health_gate = s.device != 0 and s.health >= load
        ready = (int(health_gate and s.energy>=1),int(health_gate and s.energy>=2))
        return ("readiness",*ready), advance(readiness=ready)
    if k == 5:
        return ("read","M_task",s.memory), advance(operand2=s.memory)
    if k == 6:
        if s.device==0 or s.health < load:
            return (), terminal("APPARATUS_DEGRADED")
        if s.energy < 1:
            return (), terminal("RESOURCE_EXHAUSTED")
        return (), terminal("SUCCESS",s.operand2,energy=s.energy-1,
                            waste=min(3,s.waste+1),health=s.health-1)
    raise ValueError("terminal cannot act")
