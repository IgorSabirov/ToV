"""Five local seam controllers over a reversible Q-only waiting interval."""
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'EXP-q01-exchange'))
sys.path.insert(0, str(ROOT / 'EXP-q01-signal'))
from exchange import R, forward, ledger, old, prepare
from signal_trace import price

N = 24
MARK = (0, 1, 1, 1, 0)
CONTACT = 240
# Half-open local counter windows, one count per native Q.
OFFER = range(48, 100)
VETO = range(100, 124)
GRANT = range(124, 176)
CLEAN = range(176, 200)


def windows(bits, width):
    return [tuple(bits[(i + j) % len(bits)] for j in range(width)) for i in range(len(bits))]


def gaps(bits):
    return [0 if b else 1 if c else 2 for a, b, c in windows(bits, 3) if a]


def four(bits):
    return sum(all(w) for w in windows(bits, 4))


def writable(bits, phase):
    # The sender consults only the lap sampled at its own b port.
    changed = list(bits)
    nxt = (phase + 1) % N
    if bits[phase] == bits[nxt]:
        return False
    changed[phase], changed[nxt] = changed[nxt], changed[phase]
    return four(changed) == four(bits) and windows(changed, 5).count(MARK) == 1


@dataclass
class Station:
    is_seam: bool
    is_payer: bool
    energy: int
    baseline: list = field(default_factory=list)
    tail: deque = field(default_factory=lambda: deque(maxlen=5))
    q: int | None = None
    sent: bool = False
    offered: bool = False
    granted: bool = False
    sightings: dict = field(default_factory=lambda: {'offer': [], 'grant': []})
    reads: dict = field(default_factory=lambda: {'offer': [], 'grant': []})

    def sample(self, t, bit, lost):
        if t < N:
            self.baseline.append(bit)
        if t == N and self.is_payer:
            self.q = price(gaps(self.baseline))
        phase = 'offer' if t in OFFER else 'grant' if t in GRANT else None
        if not phase or not self.is_seam:
            return
        if t in (OFFER.start, GRANT.start):
            self.tail.clear()
        self.tail.append(bit)
        if tuple(self.tail) != MARK:
            return
        self.sightings[phase].append(t)
        if lost == phase + '_all' or (lost == phase + '_first' and len(self.sightings[phase]) == 1):
            return
        self.reads[phase].append(t)
        if phase == 'offer':
            self.offered = True
        else:
            self.granted = self.offered

    def rewrite(self, t, pair, veto_sender):
        phase = t % N
        expected = (self.baseline[phase], self.baseline[(phase+1) % N])
        if self.is_payer and 24 <= t < 48 and not self.sent and not veto_sender:
            if (0 <= self.q <= 2 and self.energy-self.q > 2 and
                    MARK not in windows(self.baseline, 5) and writable(self.baseline, phase)):
                assert pair == expected
                self.sent = True
                return 'send'
        if pair == expected or pair != expected[::-1]:
            return None
        if t in VETO and self.is_seam and not self.offered:
            return 'withdraw'
        if t in CLEAN and self.is_payer and self.sent:
            return 'restore'
        return None


def local_contact(ring, carriers, stations):
    # Each decision belongs to the b endpoint of an original 12 pair. Only its
    # neighbour participates. No collection of the five decisions is consulted.
    next_ring, next_recoil = [], {}
    n = len(ring)
    for i, (name, mask) in enumerate(ring):
        j = (i+1) % n
        if mask == 1 and ring[j][1] == 2 and stations[j].granted:
            station = stations[j]
            b_name = ring[j][0]
            joined = R['join'](name, b_name)
            q = station.q if station.is_payer else 0
            emitted = {0: 0, 1: 8, 2: 12}[q]
            next_ring.append((joined, 3 | emitted))
            e, p = carriers[b_name]
            next_recoil[joined] = (e-q, p+int(q == 1))
        elif mask == 2 and ring[i-1][1] == 1 and stations[i].granted:
            continue
        else:
            next_ring.append((name, mask))
            if mask == 2:
                next_recoil[name] = carriers[name]
    return tuple(next_ring), next_recoil


def simulate(word, *, lost_at=None, loss=None, veto_sender=False):
    start = prepare(word, index=0, energy=6)
    ring = start.ring
    stations = []
    for i, (name, mask) in enumerate(ring):
        e = start.carriers.get(name, (0, 0))[0]
        stations.append(Station(mask == 2 and word[i-1] == 1, e == 6, e))
    payer, = [i for i, s in enumerate(stations) if s.is_payer]  # audit
    assert payer == 0 and stations[payer].is_seam
    changes = []
    initial_graph = N + four([m & 1 for _, m in ring])
    for t in range(CONTACT):
        bits = [m & 1 for _, m in ring]
        for i, station in enumerate(stations):
            station.sample(t, bits[i], loss if i == lost_at else None)
        # Controller outputs are computed on one slice and applied to disjoint edges.
        # The uniqueness assertion is diagnostic; it does not grant permission.
        edits = []
        if t >= N:
            for i, station in enumerate(stations):
                j = (i+1) % N
                action = station.rewrite(t, (bits[i], bits[j]), veto_sender)
                if action:
                    edits.append((i, j, action))
        assert len(edits) <= 1
        if edits:
            labels = [m for _, m in ring]
            for i, j, action in edits:
                labels[i] = (labels[i] & 2) | bits[j]
                labels[j] = (labels[j] & 2) | bits[i]
                changes.append(dict(t=t, site=i, action=action, edge=[ring[i][0], ring[j][0]]))
            ring = tuple((name, m) for (name, _), m in zip(ring, labels))
        assert sum(m & 1 for _, m in ring) == 12 and sum(bool(m & 2) for _, m in ring) == 12
        assert all(m < 4 for _, m in ring) and len(ring)+four([m & 1 for _, m in ring]) == initial_graph
        # b1, and hence its unchanged recoil, stays at index i under Q.
        ring = R['transport'](ring, 2)
    assert ring == start.ring
    seam_rows = {i: dict(sightings=s.sightings, reads=s.reads,
                         offered=s.offered, granted=s.granted)
                 for i, s in enumerate(stations) if s.is_seam}
    merged, recoil = local_contact(ring, start.carriers, stations)
    radiation = old.radiation(merged)
    graph_after = len(merged) + ledger['n4'](R['word'](merged))
    residual = graph_after - sum(e for e, _ in recoil.values())
    final = R['transport'](merged, 2)
    reference, oracle = forward(start)
    assert oracle['accepted'] and oracle['work'] == stations[payer].q
    reference_match = False
    if residual == 0:
        physical = old.transport(old.State(merged, recoil))
        assert physical.totals() == start.totals() and physical.ring == final
        reference_match = physical.same(reference)
    return dict(q=stations[payer].q, seam_rows=seam_rows, changes=changes,
                ready=sum(s['granted'] for s in seam_rows.values()), length=len(final),
                photons=[sum(bool(m & bit) for _, m in merged) for bit in (4, 8)],
                graph_energy_residual=residual, named_contact_matches_reference=reference_match,
                named_hold_matches_reference=R['equal'](final, R['transport'](start.ring, 2)),
                payer_output=[stations[payer].energy-radiation[0], -radiation[1]])
