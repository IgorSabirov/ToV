"""A reversible two-component recoil carrier attached to each occupied b1 port."""
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
import runpy

ARCHIVE = runpy.run_path(str(Path(__file__).resolve().parents[1]/'EXP-add-contact-law/check.py'))
R = ARCHIVE['R']


def radiation(nodes):
    plus = sum(bool(bits & 4) for _, bits in nodes)
    minus = sum(bool(bits & 8) for _, bits in nodes)
    return plus + minus, plus - minus


@dataclass
class State:
    ring: tuple
    carriers: dict  # b1 site name -> (energy/h, c*momentum/h)

    def __post_init__(self):
        if self.carriers.keys() != {n for n, bits in self.ring if bits & 2}:
            raise ValueError('One carrier required at every b1')
        word = R['word'](self.ring)
        if sum(e for e, _ in self.carriers.values()) != len(word) + ARCHIVE['ledger']['n4'](word):
            raise ValueError('Carrier energies must partition L+N4 at J=h')
        if any(not isinstance(v, int) for pair in self.carriers.values() for v in pair):
            raise ValueError('Carrier coordinates must be integers in the chosen units')
        if any(e <= abs(p) for e, p in self.carriers.values()):
            raise ValueError('Every carrier must be future timelike')

    def totals(self):
        energy, momentum = radiation(self.ring)
        return (energy + sum(e for e, _ in self.carriers.values()),
                momentum + sum(p for _, p in self.carriers.values()))

    def stress(self):
        """Kinetic, common-volume Txx in units h/V, conditional on free on-shell particles."""
        return radiation(self.ring)[0] + sum(Fraction(p*p, e) for e,p in self.carriers.values())

    def same(self, other):
        return R['equal'](self.ring, other.ring) and self.carriers == other.carriers


def contact(state):
    carried = dict(state.carriers)

    def step(block, ring, policy):
        proposal = ARCHIVE['block_step'](block, ring, policy)
        before = [node for nodes, active in block for node in nodes]
        if len(proposal) == len(before):
            return proposal
        changes = []
        index = 0
        for old, active in block:
            width = 3-len(old) if active else len(old)
            new = proposal[index:index+width]
            index += width
            if not active:
                continue
            old_name, = (n for n,s in old if s & 2)
            new_name, = (n for n,s in new if s & 2)
            e, p = state.carriers[old_name]
            ei, pi = radiation(old)
            ef, pf = radiation(new)
            candidate = (e+ei-ef, p+pi-pf)
            if candidate[0] <= abs(candidate[1]):
                return before
            changes.append((old_name, new_name, candidate))
        for old_name, _, _ in changes:
            del carried[old_name]
        for _, new_name, value in changes:
            carried[new_name] = value
        return proposal

    ring = ARCHIVE['contact'](state.ring, 'middle', step=step)
    return State(ring, carried)


def transport(state, inverse=False):
    ring = R['transport'](state.ring, 2, inverse)
    # Q takes b1 from site i; in the archived inverse it comes from site i+1.
    names = [node[0] for node in state.ring]
    carriers = {name:state.carriers[names[(i+int(inverse)) % len(names)]]
                for i,(name,label) in enumerate(ring) if label & 2}
    return State(ring, carriers)


def forward(state):
    return transport(contact(state))


def backward(state):
    return contact(transport(state, inverse=True))
