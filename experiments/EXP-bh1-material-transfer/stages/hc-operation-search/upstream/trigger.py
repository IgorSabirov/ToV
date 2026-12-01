"""Two time-independent phase rules on the named R130 evolution."""
import cmath
import sys
from pathlib import Path

EXPS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXPS / "EXP-q06-native-phase-echo"))
import apparatus as echo

add, EPS = echo.add, echo.EPS


def seed(length, x, y):
    words = [0]*length
    words[0], words[1] = 8+x, 4
    words[length//2] = y
    return add.named(tuple(words))


def edge_phase(before, theta):
    z = 1+0j
    for i, (_, left) in enumerate(before):
        right = before[(i+1) % len(before)][1]
        if (left, right) == (9, 4):
            z *= cmath.exp(1j*theta)
    return z


def probe_step(state, theta):
    """Return the next graph and the phase factors. No step index or event history."""
    after = add.forward(state, EPS)
    at_end = echo.phases_at_sites(after, theta)
    factors = (edge_phase(state, theta), echo.phases_at_sites(state, -theta)*at_end, at_end)
    return after, factors


def track(initial, horizon, theta):
    probe = reference = initial
    phases = (1+0j, 1+0j, 1+0j)
    frames = []
    for _ in range(horizon):
        # Independent reference-arm factorization; check equality at every full step.
        reference = add.transport(add.interact(reference, EPS), 2)
        probe, factors = probe_step(probe, theta)
        if not add.equal(reference, probe):
            raise ValueError("Branches ended on different named graphs")
        phases = tuple(a*b for a,b in zip(phases, factors))
        frames.append((reference, probe, phases))
    return frames


def reporter_neighbour(state):
    # The unique b2 carrier reads its own word and its right neighbour.
    ids = [i for i,(_,word) in enumerate(state) if word & 8]
    if len(ids) != 1:
        raise ValueError("Expected one b2")
    i, = ids
    return state[i][1], state[(i+1)%len(state)][1]


def event_log(initial, horizon):
    """Classical diagnostic, using port names and both half-steps."""
    state = initial
    hits, arrivals, occupied = [], [], []
    events = []
    for t in range(1,horizon+1):
        left, right = reporter_neighbour(state)
        interacted = add.interact(state, EPS)
        after = add.transport(interacted, 2)
        a_after, b_after = echo.reporter(after)
        colocated = a_after == b_after
        seen_edge = left==9 and right==4
        if seen_edge:
            hits.append(t)
        if colocated and not occupied:
            arrivals.append(t)
        if colocated:
            occupied.append(t)
        if seen_edge or arrivals==[t]:
            events.append(dict(step=t, words_at_b2_and_next=[left,right],
                               before=echo.ports(state), after_I=echo.ports(interacted),
                               after_Q=echo.ports(after)))
        if arrivals:
            assert colocated and dict(after)[b_after]==12
        if seen_edge:
            assert colocated
        state = after
    assert len(hits)<=1 and len(arrivals)<=1
    return dict(edge=hits, first=arrivals, occupied=occupied, events=events)


def symmetric_input(ring):
    n = len(ring)
    changed = tuple((("atom",101+3*(n-1-u[1])),w) for u,w in ring)
    return changed[2:]+changed[:2]


def rename(u, length):
    if u[0]=="atom":
        return ("atom",101+3*(length-1-u[1]))
    return (u[0], *(rename(v,length) for v in u[1:]))
