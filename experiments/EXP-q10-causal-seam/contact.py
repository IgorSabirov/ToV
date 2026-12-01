"""Local fragments for the fixed (5,5) block and a separately evaluated native oracle."""
from dataclasses import dataclass
from pathlib import Path
import runpy
import sys

EXPERIMENTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXPERIMENTS / 'EXP-contact-recoil'))
from model import ARCHIVE, R, State, absorption_shell, contact, transport

RECOIL = runpy.run_path(str(EXPERIMENTS / 'EXP-contact-recoil/check.py'))
TABLES = {'A': ARCHIVE['shell'], 'B': absorption_shell}
SITES = ('L', 'R')


@dataclass(frozen=True)
class Piece:
    nodes: tuple
    owner: tuple
    carrier: tuple


@dataclass(frozen=True)
class Proposal:
    before: Piece
    after: Piece

    def eligible(self):
        e, j = self.after.carrier
        return e > abs(j)


def propose(side, momentum, table):
    # q=-1 and mask 5 at each seam of this preparation. The archived table
    # sends the surviving photon left (A) or right (B).
    i = 2 if side == 'L' else 4
    a, b = ('atom', i), ('atom', i+1)
    before = Piece(((a, 5), (b, 6)), b, (3, momentum))
    name = R['join'](a, b)
    # Two right photons enter. One photon leaves, hence Δe=1;
    # Δj=2-(-1) for A or 2-(+1) for B.
    label, delta_j = {'A': (11, 3), 'B': (7, 1)}[table]
    after = Piece(((name, label),), name, (4, momentum+delta_j))
    return Proposal(before, after)


def assemble(pieces):
    left, right = (pieces[s] for s in SITES)
    ring = ((('atom', 0), 1), (('atom', 1), 1)) + left.nodes + right.nodes
    state = State(ring, {p.owner:p.carrier for p in (left, right)})
    return state, transport(state)


def oracle(momenta, table):
    initial = RECOIL['prepare'](RECOIL['decorate'](5, 5), [(3, j) for j in momenta])
    native = contact(initial, shell_for_cost=TABLES[table])
    return native, transport(native), initial.totals()
