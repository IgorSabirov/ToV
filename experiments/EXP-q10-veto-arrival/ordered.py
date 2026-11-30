"""Evaluate both schedules on the same frozen input and record actual gate reads."""
from native import native, TABLES, owner, observe


def ordered_step(state, side_names, order, hold, *, on_gate=None):
    reference = observe(state,'A',clamp=side_names['R'] if hold else None)
    carried = state.carriers.copy()
    log = []
    sides = {n:s for s,n in side_names.items()}

    def step(block, ring, policy):
        before = [site for nodes,_ in block for site in nodes]
        proposal = native.ARCHIVE['block_step'](block,ring,policy,shell_for_cost=TABLES['A'])
        if len(proposal) == len(before):
            return proposal
        changes = {}
        start = 0
        for old,active in block:
            width = 3-len(old) if active else len(old)
            new = proposal[start:start+width]
            start += width
            if active:
                old_n = owner(old)
                old_rad = native.radiation(old)
                new_rad = native.radiation(new)
                candidate = tuple(a+b-c for a,b,c in zip(state.carriers[old_n],old_rad,new_rad,strict=True))
                changes[sides[old_n]] = (old_n,owner(new),candidate)
        gates = []
        log.append(dict(block=[s for s in order if s in changes],gates=gates))
        for side in order:
            if side in changes:
                _,_,(e,j) = changes[side]
                eligible = e > abs(j)
                if on_gate is not None:
                    on_gate(side, eligible)
                used = eligible and not (hold and side=='R')
                gates.append(dict(side=side,candidate=[e,j],eligible=eligible,used=used))
                if not used:
                    return before
        for old_n,_,_ in changes.values():
            del carried[old_n]
        for side in order:
            if side in changes:
                _,new_n,value = changes[side]
                carried[new_n] = value
        return proposal

    ring = native.ARCHIVE['contact'](state.ring,'middle',step=step)
    middle = native.State(ring,carried)
    after = native.transport(middle)
    if not (middle.same(reference.after_i) and after.same(reference.after_q)):
        raise ValueError('Ordered continuation differs from native I/Q')
    return middle,after,log
