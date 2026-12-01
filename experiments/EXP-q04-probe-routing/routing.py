"""Anonymous graph readers. Only 'native' is used in the unmodified donor."""


def read_material_pairs(words, following):
    """Return pairs of anonymous ports, or None for an unreadable far port."""
    previous = [None] * len(following)
    for n, v in enumerate(following):
        previous[v] = n
    inlets = {previous[n] for n,w in enumerate(words) if w==1 and words[following[n]]==2}
    chosen = {}
    for inlet in inlets:
        node = previous[inlet]
        candidates = []
        while node not in inlets:
            if words[node]&8 and words[following[node]]&8 and not words[previous[node]]&8:
                candidates.append(previous[node])
            node = previous[node]
        chosen[inlet] = candidates[0] if len(candidates)==1 else None
    return chosen


def return_routes(words, following, steps, mode):
    if mode == "native":
        return tuple(following)

    previous = [None] * len(following)
    for u, v in enumerate(following):
        previous[v] = u
    # Diagnostic on this family: the probe is in the occupied left child.
    left_nodes = [i for i,w in enumerate(words) if w == 1 and words[following[i]] == 2]
    assert len(left_nodes) == 2
    inlets = [previous[left] for left in left_nodes]
    far_ports = []
    for inlet in inlets:
        far = inlet
        for _ in range(steps):
            far = previous[far]
        far_ports.append(far)
    assert len(set(inlets + far_ports)) == 4
    if mode == "wrong_partner":
        far_ports.reverse()
    out = list(following)
    for inlet, far in zip(inlets, far_ports, strict=True):
        if mode == "signal" and not words[inlet] & 4:
            continue
        if mode not in ("split", "signal", "wrong_partner"):
            raise ValueError(mode)
        out[inlet], out[far] = out[far], out[inlet]
    return tuple(out)
