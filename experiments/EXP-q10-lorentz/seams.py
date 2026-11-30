"""Two ordered proposals on the fixed four-tile block, checked against the archived QI."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy
import sys

EXPERIMENTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXPERIMENTS / 'EXP-contact-recoil'))
from model import ARCHIVE, R, State, absorption_shell, contact, radiation, transport

recoil = runpy.run_path(str(EXPERIMENTS / 'EXP-contact-recoil/check.py'))
prepare, decorate = recoil['prepare'], recoil['decorate']
TABLES = {'A': ARCHIVE['shell'], 'B': absorption_shell}
PAIRS = ((2, 3), (4, 5))


def proposed_writes(initial, table, order, *, common_gate=True):
    # In this fixed 111212 preparation the middle-edge ledger assigns -1 at both slots.
    tiles = {n: [(n, value)] for n, value in initial.ring}
    carriers = initial.carriers.copy()
    for slot in order:
        i, j = PAIRS[slot]
        (a, s), (b, t) = initial.ring[i], initial.ring[j]
        new = R['join'](a, b)
        mask = (s >> 2) | (t & 12)
        joined = [(new, 3 | (table(-1)[mask] << 2))]
        ei, pi = radiation(initial.ring[i:j+1])
        ef, pf = radiation(joined)
        e, p = initial.carriers[b]
        after = (e + ei - ef, p + pi - pf)
        if after[0] <= abs(after[1]):
            if common_gate:
                return initial.ring, initial.carriers
            continue
        tiles[a], tiles[b] = joined, []
        del carriers[b]
        carriers[new] = after
    ring = tuple(node for name, _ in initial.ring for node in tiles[name])
    return ring, carriers


def audit_orders():
    report = {}
    for key, table in TABLES.items():
        mismatches = accepted = cases = 0
        for a, b in product((1, 3, 5, 7), repeat=2):
            for p, q in product(range(-2, 3), repeat=2):
                initial = prepare(decorate(a, b), [(3, p), (3, q)])
                native = contact(initial, shell_for_cost=table)
                expected = transport(native)
                cases += 1
                accepted += len(native.ring) == 4
                for order in ((0, 1), (1, 0)):
                    result = State(*proposed_writes(initial, table, order))
                    mismatches += not (result.same(native) and transport(result).same(expected))
        report[key] = dict(preparations=cases, orders=2*cases, accepted=accepted, mismatches=mismatches)
    bad = prepare(decorate(5, 5), [(3, 0), (3, 1)])
    table = TABLES['A']
    ring, carriers = proposed_writes(bad, table, (0, 1), common_gate=False)
    partial = [name for name, _ in ring if name[0] == 'v']
    try:
        State(ring, carriers)
        local_outcome = 'admitted'
    except ValueError as exc:
        local_outcome = str(exc)
    report['veto_control'] = dict(partial_joins=partial, local_length=len(ring),
                                  local_state=local_outcome,
                                  native_length=len(contact(bad, shell_for_cost=table).ring))
    return report


def source(state):
    energy, momentum = state.totals()
    return tuple(Fraction(v, 16) for v in (energy, momentum, state.stress()))


def preparation(reg):
    initial = prepare(tuple(reg['word']), list(map(tuple, reg['carriers'])))
    seam_ids = tuple(map(tuple, reg['seams']))
    if seam_ids != PAIRS:
        raise ValueError('Unexpected named seams')
    sources, receipts = {'before': source(initial)}, {}
    for key, table in TABLES.items():
        joined = contact(initial, shell_for_cost=table)
        joins = [name[1:] for name, _ in joined.ring if name[0] == 'v']
        if joins != [(('atom', i), ('atom', j)) for i, j in seam_ids]:
            raise ValueError('Wrong native join names')
        after = transport(joined)
        sources[key] = source(after)
        receipts[key] = list(R['word'](after.ring))
    return sources, receipts
