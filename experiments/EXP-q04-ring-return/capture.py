"""Native held-slice route, material relay clocks, and a separate vacuum control."""
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-contact-recoil'))
from model import R, State, contact, forward, transport


def prepare(lock, p, rotate=0, rename=None):
    original = R['named'](lock['initial_word'])
    if rename:
        original = tuple((('atom', rename[i]), s) for i, (_, s) in enumerate(original))
    ring = original[rotate:] + original[:rotate]
    state = State(ring, {original[3][0]: (3,p), original[5][0]: (3,-p)})
    first = forward(state)
    intermediate = contact(first)
    final = transport(intermediate)
    if not final.same(forward(first)) or first.totals() != final.totals():
        raise ValueError('State or transport balance mismatch')
    i, j = lock['seam_atoms']
    seam = R['join'](original[i][0], original[j][0])
    owners = [n for n, _ in intermediate.ring]
    source = seam if seam in owners else R['left'](seam)
    k = owners.index(source)
    destination = R['join'](R['right'](source), R['left'](owners[(k+1) % len(owners)]))
    return first, intermediate, final, seam, destination


def embeddings(first, intermediate, final):
    """An arc is associated with its incident cell in the positive cycle order."""
    unit = Fraction(1, 4)
    middle = {}
    surviving = dict(intermediate.ring)
    for old, _ in first.ring:
        if old in surviving:
            middle[old] = unit
        else:
            for child in (R['left'](old), R['right'](old)):
                if child not in surviving or child in middle:
                    raise ValueError('Expected a genuine binary split')
                middle[child] = unit / 2
    if middle.keys() != surviving.keys():
        raise ValueError('Contact did not cover the held slice')
    ordered = [name for name, _ in intermediate.ring]
    inherited = {}
    for u, v in zip(ordered, ordered[1:] + ordered[:1]):
        out = R['join'](R['right'](u), R['left'](v))
        inherited[out] = (middle[u] + middle[v]) / 2
    if inherited.keys() != dict(final.ring).keys():
        raise ValueError('Dual cell names disagree with Q')
    return {'equal_edge': dict.fromkeys(inherited, unit), 'inherited': inherited}


def first_return_route(ring, seam, direction):
    """Run the archived Q itself on the spectator channel until first receipt."""
    mask = {'a': 1, 'b': 2}[direction]
    shadow = tuple((name, mask if name == seam else 0) for name, _ in ring)
    if sum(bits != 0 for _, bits in shadow) != 1:
        raise ValueError('Station must occupy a unique vertex')
    # A Q relabels the sites. Check actual addresses on both staggered slices.
    path, seen = [seam], {(seam, 0)}
    count = 0
    while True:
        shadow = R['transport'](shadow)
        count += 1
        name, = (u for u, bits in shadow if bits == mask)
        if name == seam:
            if count % 2:
                raise ValueError('Station sampled too late: early half-step return')
            break
        key = (name, count % 2)
        if key in seen:
            raise ValueError('Marker entered a different cycle')
        seen.add(key)
        if count % 2 == 0:
            path.append(name)
    if set(path) != dict(ring).keys() or len(set(path)) != len(path):
        raise ValueError('First return did not make one winding')
    return path, count


def gated_capture(words, path, launch, clock_rate):
    tick = launch
    arrivals = [tick]
    for name in path:
        bits = words[name]
        period = 1 + int(bool(bits & 4)) + int(bool(bits & 8))
        tick += period - tick % period
        arrivals.append(tick)
    return [launch * clock_rate, tick * clock_rate], arrivals


def vacuum_capture(widths, path, direction, launch, rate, reference_time):
    # Equal increments of vacuum travel at each fine-clock tick. Detect passage
    # through each boundary, retaining overshoot. Launch and return share a clock.
    closed_path = path[1:] + path[:1]
    step = Fraction(1, rate * reference_time)
    covered, tick = Fraction(0), launch * rate
    for source, target in zip(path, closed_path):
        width = widths[source if direction == 'b' else target]
        while covered < width:
            covered += step
            tick += 1
        covered -= width
    return [launch * rate, tick]
