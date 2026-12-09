"""A passive material tracer on the R130 ring and a one-cell intervention on Q."""
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from types import FunctionType
import runpy

ROOT = Path(__file__).resolve().parents[1]
R = runpy.run_path(str(ROOT / 'EXP-r130-crosscheck' / 'r130_reference.py'))


class Names:
    """Intern exact atom/l/r/v terms. Digests only identify edges in the printed trace."""
    def __init__(self):
        self.terms = []
        self.keys = {}
        self.digests = []

    def intern(self, kind, *args):
        term = (kind, *args)
        if term not in self.keys:
            self.keys[term] = len(self.terms)
            self.terms.append(term)
            children = (str(args[0]).encode() if kind == 'atom' else
                        b''.join(self.digests[index] for index in args))
            self.digests.append(sha256(kind.encode() + b':' + children).digest())
        return self.keys[term]

    def left(self, n):
        term = self.terms[n]
        return term[1] if term[0] == 'v' else self.intern('l', n)

    def right(self, n):
        term = self.terms[n]
        return term[2] if term[0] == 'v' else self.intern('r', n)

    def join(self, a, b):
        l, r = self.terms[a], self.terms[b]
        if l[0] == 'l' and r == ('r', l[1]):
            return l[1]
        return self.intern('v', a, b)

    def convert(self, term):
        if term[0] == 'atom':
            return self.intern(*term)
        return self.intern(term[0], *(self.convert(x) for x in term[1:]))

    def reference(self, key):
        f = R[key]
        env = dict(f.__globals__, left=self.left, right=self.right, join=self.join)
        return FunctionType(f.__code__, env, f.__name__, f.__defaults__)

    def label(self, n):
        return self.digests[n].hex()


@dataclass(frozen=True)
class Packet:
    origin: int   # auditor only
    gap: int      # two-neighbour preparation reading available to the receiver


def label_gap(word, i):
    if word[(i+1) % len(word)] == 1:
        return 0
    if word[(i+2) % len(word)] == 1:
        return 1
    return 2


def price(gaps):
    n = len(gaps)
    windows = [tuple(gaps[(i+j) % n] for j in range(3)) for i in range(n)]
    merges = sum(g > 0 for g in gaps)
    old4 = sum(max(triple) == 0 for triple in windows)
    new4 = sum(max(triple) <= 1 for triple in windows)
    return merges + old4 - new4


def keys(names, node):
    name, mask = node
    return (names.left(name), names.right(name)) if mask == 3 else (name, name)


def run(word, mode, horizon=120):
    names = Names()
    interact = names.reference('interact')
    transport = names.reference('transport')
    ring = tuple((names.intern('atom', i), mask) for i, mask in enumerate(word))
    raw_ring = R['named'](word)
    matter_a = [Packet(i, label_gap(word, i)) if m == 1 else None for i, m in enumerate(word)]
    matter_b = [i if m == 2 else None for i, m in enumerate(word)]
    expected_a = sorted(p.origin for p in matter_a if p is not None)
    expected_b = sorted(b for b in matter_b if b is not None)
    assert matter_b[0] == 0
    quota = len(expected_a)
    captured = []
    seen_by_auditor = []
    events = []
    receipts = []
    decision = None
    waiting = False
    delay_started = None
    cell = None
    for tick in range(1, horizon+1):
        old = {}
        for node, a, b in zip(ring, matter_a, matter_b):
            k_a, k_b = keys(names, node)
            if a is not None:
                old[(1, k_a)] = a
            if b is not None:
                old[(2, k_b)] = b
        mid = interact(ring, (1, -1))
        a_mid, b_mid = [], []
        for node in mid:
            k_a, k_b = keys(names, node)
            a_mid.append(old[(1, k_a)] if node[1] & 1 else None)
            b_mid.append(old[(2, k_b)] if node[1] & 2 else None)
        holder = b_mid.index(0)
        src = (holder + 1) % len(mid)
        transported = transport(mid, 2)
        arrived = a_mid[1:] + a_mid[:1]
        incoming = arrived[holder]
        # The same gate law applies on all preparations. The final mode is triggered
        # by the receiver's count, without using a particle ID or the reference q.
        trigger = ((mode == 'tick14' and tick == 14) or
                   (mode == 'last' and len(captured) == quota-1 and incoming is not None))
        if delay_started is None and trigger:
            delay_started = tick
            waiting = True
        was_waiting = waiting
        if waiting:
            arrived[holder], cell = cell, incoming
            # Shift even an empty frame at activation. Drain at the first subsequent
            # vacant input; this preserves every occupied packet and its order.
            if tick > delay_started and incoming is None:
                waiting = False
        packet = arrived[holder]
        def packet_record(p):
            return None if p is None else [p.origin, p.gap]
        row = dict(t=tick, after_I=mid[holder][1], after_Q=2 + int(packet is not None),
                   arrival=packet_record(packet), incoming=packet_record(incoming),
                   buffer=packet_record(cell), gated=was_waiting,
                   edge=[names.label(mid[src][0]), names.label(mid[holder][0])],
                   holder_name=names.label(transported[holder][0]))
        events.append(row)
        if packet is not None and decision is None:
            captured.append(packet.gap)
            seen_by_auditor.append(packet.origin)
            receipts.append([tick, packet.gap, packet.origin])
            if len(captured) == quota:
                decision = dict(t=tick, q=price(captured))
                assert sorted(seen_by_auditor) == expected_a
                offset = expected_a.index(seen_by_auditor[0])
                assert seen_by_auditor == expected_a[offset:] + expected_a[:offset]
        ring = tuple((n, (int(a is not None) + 2*int(b is not None)))
                     for (n, _), a, b in zip(transported, arrived, b_mid))
        if not was_waiting:
            assert ring == transported
        if tick <= 8:
            # Direct tuple-valued implementation, including literal vertex names.
            raw_ring = R['forward'](raw_ring, (1, -1))
            assert tuple((names.convert(n), m) for n, m in raw_ring) == ring
        all_a = [p.origin for p in arrived if p is not None]
        if cell is not None:
            all_a.append(cell.origin)
        assert sorted(all_a) == expected_a
        assert sorted(b for b in b_mid if b is not None) == expected_b
        matter_a, matter_b = arrived, b_mid
    assert decision is not None and cell is None
    return dict(events=events, receipts=receipts, decision=decision, delay_started=delay_started)
