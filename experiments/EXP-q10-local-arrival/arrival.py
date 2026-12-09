"""Track pre-existing a1 and b1 ports without changing the native dynamics."""
import sys
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP / 'EXP-q10-lorentz'))
from seams import ARCHIVE, R, TABLES, State, contact, prepare, source, transport


def owners_at_I(x, y):
    """Map (native site, port) to its unique material successor at I."""
    words = dict(y.ring)
    mapping = {}
    for nodes, active in ARCHIVE['pieces'](x.ring):
        for n, bits in nodes:
            for mask in (1, 2):
                if not bits & mask:
                    continue
                if n in words and words[n] & mask:
                    new = n
                elif active and len(nodes) == 2:
                    new = R['join'](nodes[0][0], nodes[1][0])
                elif active:
                    new = R['left'](n) if mask == 1 else R['right'](n)
                else:
                    raise ValueError('Lost an inactive material port')
                assert words[new] & mask
                mapping[(n,mask)] = (new,mask)
    expected = {(n,k) for n,w in y.ring for k in (1,2) if w & k}
    assert len(mapping) == len(expected) and set(mapping.values()) == expected
    return mapping


def owners_at_Q(x, y):
    mapping = {}
    words = dict(y.ring)
    for i, (n, label) in enumerate(x.ring):
        neighbour, next_label = x.ring[(i+1) % len(x.ring)]
        owner = R['join'](R['right'](n), R['left'](neighbour))
        assert words[owner] == ((label & 10) | (next_label & 5))
        if label & 2:
            mapping[n,2] = (owner,2)
            assert y.carriers[owner] == x.carriers[n]
        if next_label & 1:
            mapping[neighbour,1] = (owner,1)
    return mapping


def trace(word, left, right, branch, *, cancel=False, rotation=0, rename=False,
          horizon=32, momenta=(0,0), require_joins=False):
    x = prepare(word, [(3,j) for j in momenta])
    initial_names = [n for n,_ in x.ring]
    send, read = initial_names[left], initial_names[right]
    def lab(n):
        return ('atom', 17-5*n[1]) if rename else n
    rotated = x.ring[rotation:]+x.ring[:rotation]
    x = State(tuple((lab(n),w) for n,w in rotated), {lab(n):v for n,v in x.carriers.items()})
    sender, reader = (lab(send),2), (lab(read),1)
    history = []
    first = first_local = None
    for half in range(horizon+1):
        is_i = half%2 == 0
        y = contact(x,shell_for_cost=TABLES[branch]) if is_i else transport(x)
        if half == 0 and require_joins and len(y.ring) != len(x.ring)-2:
            return None, []
        mapping = owners_at_I(x,y) if is_i else owners_at_Q(x,y)
        sender, reader = mapping[sender], mapping[reader]
        n, m = sender[0], reader[0]
        if cancel and half==0:
            carried = y.carriers.copy()
            carried[n] = (carried[n][0],0)
            y = State(y.ring, carried)
        ring_names = [name for name,_ in y.ring]
        gap = (ring_names.index(m)-ring_names.index(n)) % len(ring_names)
        w = dict(y.ring)[m]
        coincident = n==m
        energy, flux, stress = source(y)
        if not is_i and w & 2 and first_local is None:
            first_local = half
        history.append(dict(h=half, stage=('I' if is_i else 'Q'), q_count=(half+1)//2,
                            sender=n, reader=m, at_reader=[w,y.carriers.get(m)],
                            at_sender=y.carriers[n], coincident=coincident, size=len(y.ring), forward_gap=gap,
                            Tkk=str(energy-2*flux+stress)))
        if coincident and first is None:
            first=half
        if first is not None and first_local is not None:
            break
        x=y
    return first, history
