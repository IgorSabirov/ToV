"""Observe the native recoil predicate and accepted owner transfers, without reordering them."""
from dataclasses import dataclass
import inspect
from pathlib import Path
import runpy
import sys

EXPS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPS / 'EXP-contact-recoil'))
import model as native

prep = runpy.run_path(str(EXPS / 'EXP-contact-recoil/check.py'))
TABLES = {'A': native.ARCHIVE['shell'], 'B': native.absorption_shell}
ROOTS = {'L': ('atom', 3), 'R': ('atom', 5)}


def initial(js):
    return prep['prepare'](prep['decorate'](5, 5), [(3,j) for j in js])


def observed_code():
    # Both hooks are bound to the pinned native source. A changed statement
    # requires explicit inspection rather than silently losing observations.
    source = inspect.getsource(native.contact)
    edits = [
        ('if candidate[0] <= abs(candidate[1]):',
         'if reject(old, new, (e, p), candidate, block):'),
        ('        for old_name, _, _ in changes:',
         '        accepted(changes)\n        for old_name, _, _ in changes:')]
    for before, after in edits:
        if source.count(before) != 1:
            raise ValueError('Native hook not unique: '+before)
        source = source.replace(before,after)
    return compile(source,'<observed native.contact>','exec')


OBSERVED = observed_code()


@dataclass
class Step:
    before: object
    after_i: object
    after_q: object
    reads: list
    i_owner: dict
    q_owner: dict


def owner(nodes):
    n, = (n for n,v in nodes if v & 2)
    return n


def observe(state, table, clamp=None):
    reads = []
    moves = {n:n for n in state.carriers}

    def reject(old, new, value, candidate, block):
        name = owner(old)
        eligible = candidate[0] > abs(candidate[1])
        used = eligible and name != clamp
        reads.append(dict(owner=name, proposed_owner=owner(new), input=value,
                          candidate=candidate, eligible=eligible, used=used,
                          block=tuple(owner(nodes) for nodes, active in block if active)))
        return not used

    def accepted(changes):
        moves.update((old,new) for old,new,_ in changes)

    env = dict(native.contact.__globals__,reject=reject,accepted=accepted)
    exec(OBSERVED,env)
    middle = env['contact'](state,shell_for_cost=TABLES[table])
    final = native.transport(middle)
    if clamp is None and not middle.same(native.contact(state,shell_for_cost=TABLES[table])):
        raise ValueError('Observation changed I')
    qm = {old:new for (old,bits),(new,_) in zip(middle.ring, final.ring, strict=True) if bits & 2}
    if (set(moves.values()) != middle.carriers.keys() or set(qm.values()) != final.carriers.keys()
            or any(middle.carriers[n]!=final.carriers[qm[n]] for n in qm)):
        raise ValueError('Incomplete owner correspondence')
    return Step(state,middle,final,reads,moves,qm)


def history(js, table, depth):
    return history_from(initial(js), table, depth)


def history_from(terminal, table, depth):
    reverse = [terminal]
    for _ in range(depth):
        reverse.append(native.backward(reverse[-1],shell_for_cost=TABLES[table]))
    state = reverse[-1]
    steps = {}
    for t in range(-depth,1):
        step = observe(state,table)
        if (not step.before.same(reverse[-t]) or
                not step.after_q.same(native.forward(state,shell_for_cost=TABLES[table]))):
            raise ValueError(f'Native named trajectory mismatch at {t}')
        steps[t] = step
        state = step.after_q
    tags = {0:ROOTS}
    for t in range(-1,-depth-1,-1):
        step = steps[t]
        inv = {step.q_owner[m]:n for n,m in step.i_owner.items()}
        tags[t] = {side:inv[end] for side,end in tags[t+1].items()}
    return steps,tags


def left_tile(state, owner_name):
    for nodes, active in native.ARCHIVE['pieces'](state.ring):
        if any(n==owner_name for n,_ in nodes):
            return (nodes,active,state.carriers[owner_name])
    raise KeyError(owner_name)


def joined(state, side):
    a,b = (2,3) if side=='L' else (4,5)
    name = native.R['join'](('atom',a),('atom',b))
    return name in dict(state.ring)
