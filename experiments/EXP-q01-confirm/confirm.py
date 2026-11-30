"""Physical return receipts for a synchronous, five-seam transaction on the Q rail."""
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-permission'))
from permission import N, MARK, OFFER, GRANT, VETO, CLEAN, R, Station, four, local_contact, old, writable, windows
from exchange import forward, ledger

START = 216
SLOT = 4*N       # one lap to write, two to observe, one to restore
SEAMS = 5
CONTACT = 720    # 216 + 5*96 = 696; next named return is 720


@lru_cache(maxsize=512)
def address(local_lap):
    """Assign the same five response slots at every cyclic choice of local origin."""
    rotations = [local_lap[k:] + local_lap[:k] for k in range(N)]
    canonical = min(rotations)
    if rotations.count(canonical) != 1:
        return None
    canonical_start = rotations.index(canonical)
    my_position = -canonical_start % N
    seams = [i for i, a in enumerate(canonical) if not a and canonical[i-1]]
    edge = None
    if MARK not in windows(canonical, 5):
        edge = next((i for i in range(N) if writable(canonical, i)), None)
    if edge is None:
        for i in range(N):
            j = (i+1) % N
            changed = list(canonical)
            changed[i], changed[j] = changed[j], changed[i]
            if canonical[i] != canonical[j] and four(changed) == four(canonical):
                edge = i
                break
    if len(seams) != SEAMS or edge is None:
        return None
    rank = seams.index(my_position) if my_position in seams else None
    return rank, (edge-my_position) % N


@dataclass
class Receiver(Station):
    plan: tuple | None = None
    armed: bool = False     # immutable after GRANT: the answer this seam puts on the rail
    replies: list = field(default_factory=lambda: [[] for _ in range(SEAMS)])
    grants_heard: list = field(default_factory=list)
    read_both: bool = False

    def learn(self, tick, sample):
        if tick <= N:
            super().sample(tick, sample, None)
            if tick == N:
                self.plan = address(tuple(self.baseline))
            return
        if not self.is_seam or self.plan is None:
            return
        phase = tick % N
        if tick in OFFER or tick in GRANT:
            window = OFFER if tick in OFFER else GRANT
            # Two complete rotations. A delivered baseline bit is physically
            # distinct from both the written complement and an erased observation.
            if tick >= window.start+4 and phase == self.plan[1] and classify(sample,self.baseline[phase]) == 'YES':
                if tick in OFFER:
                    self.offered = True
                    self.reads['offer'].append(tick)
                elif self.offered:
                    self.armed = self.granted = True
                    self.grants_heard.append(tick)
            return
        if START <= tick < START+SEAMS*SLOT:
            slot, offset = divmod(tick-START, SLOT)
            phase = tick % N
            at_bit = phase == self.plan[1] or (self.read_both and phase == (self.plan[1]+1) % N)
            if N <= offset < 3*N and at_bit:
                verdict = classify(sample, self.baseline[phase])
                self.replies[slot].append((tick, sample, verdict))
                self.granted = retain(self.granted, verdict)

    def drive(self, tick, pair, veto_sender):
        if self.plan is None:
            return None
        if tick < START:
            phase = self.plan[1]
            if tick % N != phase:
                return None
            original = (self.baseline[phase], self.baseline[(phase+1)%N])
            if (self.is_payer and 24 <= tick < 48 and not veto_sender and
                    0 <= self.q <= 2 and self.energy-self.q > 2):
                assert pair==original
                self.sent = True
                return 'send'
            if pair == original[::-1]:
                if tick in VETO and not self.offered:
                    return 'withdraw'
                if tick in CLEAN and self.is_payer and self.sent:
                    return 'restore'
            return None
        if tick >= START+SEAMS*SLOT or not self.armed:
            return None
        slot, offset = divmod(tick-START,SLOT)
        rank, phase = self.plan
        if slot != rank or tick % N != phase:
            return None
        original = (self.baseline[phase], self.baseline[(phase+1)%N])
        if offset < N:
            assert pair == original and pair[0] != pair[1]
            return 'write_yes'
        if offset >= 3*N:
            assert pair == original[::-1]
            return 'clear_yes'
        return None


def classify(sample, baseline):
    if sample is None:
        return 'ERASURE'
    return 'NO' if sample == baseline else 'YES'


def retain(armed, verdict):
    return armed and verdict != 'NO'


def permits(armed, replies):
    """Equivalent batch reducer for replay of raw observations; ERASURE stays unknown."""
    for answer in replies:
        armed = retain(armed, answer)
    return armed


def attempt(start, *, erasures=None, silent_since=None, veto_sender=False, check_native=False,
            read_both=False, trace_site=None, station_type=Receiver, contact_tick=CONTACT):
    erasures = erasures or {}
    silent_since = silent_since or {}
    ring = start.ring
    stations = {}
    for i, (name, m) in enumerate(ring):
        if m == 2 and ring[i-1][1] == 1:
            energy = start.carriers[name][0]
            stations[i] = station_type(True, energy == 6, energy, read_both=read_both)
    assert len(stations)==SEAMS and sum(p.is_payer for p in stations.values())==1
    log = []
    raw_trace = []
    energy_before = N + four([m & 1 for _,m in ring])
    # The left/right name algebra under Q does not depend on masks. Tabulate the
    # 48 actual named slices, then use the exact one-position a shift on this rail.
    name_slices = transport_names(tuple(n for n,_ in ring))
    b_track = tuple(m & 2 for _,m in ring)
    a_track = [m & 1 for _,m in ring]
    for tick in range(contact_tick):
        for i, s in stations.items():
            lost = tick in erasures.get(i, ()) or tick >= silent_since.get(i, contact_tick)
            sample = None if lost else a_track[i]
            if i == trace_site:
                raw_trace.append(sample)
            s.learn(tick, sample)
        if tick >= N:
            edits = []
            for i, s in stations.items():
                j = (i+1)%N
                action = s.drive(tick, (a_track[i], a_track[j]), veto_sender)
                if action:
                    edits.append((i,j,action))
            assert len(edits) <= 1   # audit only
            for i,j,action in edits:
                a_track[i],a_track[j] = a_track[j],a_track[i]
                assert sum(a_track)==12 and N+four(a_track)==energy_before
                log.append((tick,i,action))
        if check_native:
            before = tuple((n,a+b) for n,a,b in zip(name_slices[tick%(2*N)],a_track,b_track))
            direct = R['transport'](before,2)
        a_track = a_track[1:] + a_track[:1]
        if check_native:
            assert direct == tuple((n,a+b) for n,a,b in zip(name_slices[(tick+1)%(2*N)],a_track,b_track))
    ring = tuple((n, a+b) for n,a,b in zip(name_slices[contact_tick % (2*N)], a_track, b_track))
    assert ring == start.ring
    # local_contact addresses only the right-hand endpoint of an initial 12 pair.
    merged, recoil = local_contact(ring,start.carriers,stations)
    residual = len(merged) + ledger['n4'](R['word'](merged)) - sum(e for e,_ in recoil.values())
    physical = None
    matches = hold = False
    if residual == 0:
        physical = old.State(merged,recoil)
        final = old.transport(physical)
        assert final.totals() == start.totals()
        oracle, allowed = forward(start)
        assert allowed['accepted']
        matches, hold = final.same(oracle), physical.same(start)
    observations = {i:dict(armed=s.armed, commit=s.granted, rank=s.plan[0] if s.plan else None,
                            offer_times=s.reads['offer'], grant_times=s.grants_heard, replies=s.replies,
                            baseline_bit=s.baseline[s.plan[1]] if s.plan else None)
                    for i,s in stations.items()}
    report = dict(execution=sum(s.granted for s in stations.values()), length=len(merged),
                matches=matches, hold=hold, residual=residual,
                photons=[sum(bool(m & bit) for _,m in merged) for bit in (4,8)],
                events=log, stations=observations)
    if trace_site is not None:
        report['raw_trace'] = raw_trace
    return report, physical


@lru_cache(maxsize=16)
def transport_names(initial):
    ring = tuple((n,0) for n in initial)
    slices = []
    for _ in range(2*N):
        slices.append(tuple(n for n,_ in ring))
        ring = R['transport'](ring,2)
    assert tuple(n for n,_ in ring) == initial
    return tuple(slices)
