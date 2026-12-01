"""Read native named neighbours; send independent, exact weak packets on a product extension."""
from collections import Counter
from itertools import combinations

# Vertices of two local cells. Only the acquisition layer knows their route addresses.
FACE = ('X','Y','Z')
CELLS = (('X','Y','Z','O'), ('X','Y','Z','W'))
OFFSETS = dict(O=(0,0,0), X=(1,0,0), Y=(0,1,0), Z=(0,0,1), W=(1,1,1))


def native_neighbours(rules, ring, trigger):
    dual = rules['transport'](ring, 2)
    names = [u for pair in zip(ring,dual) for u,_ in pair]
    if len(set(names)) != len(names):
        raise ValueError('Ambiguous station on the held incidence mesh')
    start = names.index(trigger)
    index = {u:(i-start)%len(names) for i,u in enumerate(names)}
    steps = {}
    for layer in (ring,dual):
        for site,_ in layer:
            outputs = []
            for mask in (1,2):
                shadow = tuple((u,mask if u==site else 0) for u,_ in layer)
                moved = rules['transport'](shadow)
                dest, = (u for u,bits in moved if bits==mask)
                outputs.append(index[dest])
            steps[index[site]] = tuple(outputs)
    return steps


def burst(source, steps, order, weights):
    # One fresh packet per source. Count equally weighted histories after three
    # local substeps. Disabled directions keep all weight at the departure site.
    counts = {source:1}
    for axis in order:
        minus, stay, plus = weights[axis]
        next_counts = Counter()
        for site,n in counts.items():
            left,right = steps[site[axis]]
            for dest,mult in ((left,minus),(site[axis],stay),(right,plus)):
                if mult:
                    out = site[:axis]+(dest,)+site[axis+1:]
                    next_counts[out] += n*mult
        counts = next_counts
    total = sum(counts.values())
    expected = 1
    for w in weights:
        expected *= sum(w)
    if total != expected:
        raise ValueError('Packet weight lost')
    return counts


def capture(steps, weights):
    def send(source,target,order):
        counts = burst(source,steps,order,weights)
        return [counts[source], counts.get(target,0), sum(counts.values())]

    def acquire_cell(names,order):
        rows = {}
        for a,b in combinations(names,2):
            rows[''.join(sorted((a,b)))] = send(OFFSETS[a], OFFSETS[b],order)
        return rows
    # An auxiliary neighbouring source calibrates one squared length once.
    m = len(steps)
    calibration = send((m-1,0,0), (0,0,0), (0,1,2))
    first = acquire_cell(CELLS[0],(0,1,2))
    second = acquire_cell(tuple(reversed(CELLS[1])),(2,1,0))
    cross = send(OFFSETS['O'],OFFSETS['W'],(1,2,0))
    return dict(calibration=calibration, first=first, second=second, cross=cross)


def arrival_ruler(steps, enabled):
    """An independent equal-time edge probe. Record the earliest half-edge transit."""
    from collections import deque

    def first_arrivals(source):
        at = {source:0}
        queue = deque([source])
        while queue:
            site = queue.popleft()
            for axis,on in enumerate(enabled):
                if on:
                    for adjacent in steps[site[axis]]:
                        nxt = site[:axis]+(adjacent,)+site[axis+1:]
                        if nxt not in at:
                            at[nxt] = at[site]+1
                            queue.append(nxt)
        return at

    times = {}
    for a,source in OFFSETS.items():
        arrivals = first_arrivals(source)
        for b,target in OFFSETS.items():
            if a < b:
                times[a+b] = arrivals.get(target)
    return times
