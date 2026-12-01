"""Finite spacetime diagram. A vote becomes locally readable only at delivery."""
from dataclasses import dataclass, field
from fractions import Fraction as F

from contact import SITES, propose

D = F(1, 4)
X = {'L': F(0), 'R': D, 'Q': D/2}
OTHER = {'L':'R', 'R':'L'}


def past(a, b):
    return a != b and b[0]-a[0] >= abs(X[b[1]]-X[a[1]])


@dataclass
class Port:
    history: list = field(default_factory=list)
    proposal: object = None
    vote: object = None
    prior: object = None
    original: object = None
    at_original: tuple = ()
    piece: object = None


@dataclass
class State:
    ports: dict = field(default_factory=lambda: {s:Port() for s in SITES})
    flight: dict = field(default_factory=dict)
    collected: dict = field(default_factory=dict)


def decide(own, remote):
    if own is False or remote is False:
        return 'veto'
    if own is True and remote is True:
        return 'join'
    return 'wait'


class Diagram:
    def __init__(self, lead, stale=False):
        self.lead = lead
        self.delivery = D-lead
        self.commit = max(F(0), self.delivery)
        self.readout = (self.commit + D/2, 'Q')
        self.stale = stale
        # At a site, send/receive/query at the same point are one event.
        points = {(t,s) for t in (-lead, self.delivery, F(0), self.commit) for s in SITES}
        if stale:
            if lead != 0:
                raise ValueError('Stale-permission control uses a late final choice')
            points.add((-D, 'R'))
        self.points = tuple(sorted(points | {self.readout}))
        self.preds = {p:frozenset(q for q in self.points if past(q,p)) for p in self.points}

    def layers(self, beta):
        heights = {p:p[0]-beta*X[p[1]] for p in self.points}
        return [tuple(p for p in self.points if heights[p]==level)
                for level in sorted(set(heights.values()))]

    def step(self, state, event, momenta, table):
        t, side = event
        if side == 'Q':
            state.collected = {s:state.flight.pop(('piece',s)) for s in SITES}
            return
        local = state.ports[side]
        other = OTHER[side]
        if self.stale and event == (-D,'R'):
            old_vote = propose('R', 0, table).eligible()
            state.flight['prior','R'] = old_vote
            local.history.append((t,'send/prior',old_vote))
        if t == -self.lead:
            # Each host obtains exactly one finalized local input.
            j = momenta[side]
            local.proposal = propose(side, j, table)
            vote = local.proposal.eligible()
            state.flight['vote',side] = vote
            local.history.append((t,'prepare/send',j,vote))
        if self.stale and event == (0,'L'):
            local.prior = state.flight.pop(('prior','R'))
            local.history.append((t,'receive/prior',local.prior))
        if t == self.delivery:
            local.vote = state.flight.pop(('vote',other))
            local.history.append((t,'receive/final',local.vote))
        if t == 0:
            local.at_original = tuple(local.history)
            local.original = decide(local.proposal.eligible(), local.vote)
        if t == self.commit:
            decision = decide(local.proposal.eligible(), local.vote)
            if local.vote is None or decision == 'wait':
                raise ValueError('Joint record before delivery')
            local.piece = local.proposal.after if decision == 'join' else local.proposal.before
            local.history.append((t,'record',decision))
            state.flight['piece',side] = local.piece

    def slice_run(self, beta, momenta, table, reverse_ties=False):
        state = State()
        seen = set()
        for layer in self.layers(beta):
            for p in reversed(layer) if reverse_ties else layer:
                if not self.preds[p] <= seen:
                    raise ValueError('Order contradicts causal precedence')
                self.step(state,p,momenta,table)
                seen.add(p)
        return state


def audit_cuts(diagram, momenta, table):
    from copy import deepcopy
    states = {}
    counts = {'paths':0,'prefix_visits':0,'disagreements':0}

    def visit(cut, state):
        counts['prefix_visits'] += 1
        if cut not in states:
            states[cut] = deepcopy(state)
        elif states[cut] != state:
            counts['disagreements'] += 1
        if len(cut) == len(diagram.points):
            counts['paths'] += 1
            return
        for p in diagram.points:
            if p not in cut and diagram.preds[p] <= cut:
                child = deepcopy(state)
                diagram.step(child,p,momenta,table)
                visit(cut | {p},child)

    visit(frozenset(),State())
    return {**counts,'cuts':len(states)}, states
