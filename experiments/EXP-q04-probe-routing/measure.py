"""Two cuts, or one local contact? Exact post-I comparison on the Q04 fork."""
from collections import Counter
from contextlib import ExitStack
from itertools import product
import json
from unittest.mock import patch

from emitter import EP, R, Ring, apply_D
from fork import neighbours, splice
from live import capture


def successors(ring):
    return {n: ring[(i+1) % len(ring)][0] for i,(n,_) in enumerate(ring)}


def omit(nodes, target, bit):
    return tuple((n, w & ~bit if n == target else w) for n,w in nodes)


def measure(start, line_size):
    sample = capture(start)
    names, main, source = (sample[k] for k in ("names", "main", "source"))
    with ExitStack() as stack:
        for key in ("left", "right", "join"):
            stack.enter_context(patch.object(R, key, getattr(names, key)))
        if line_size == 23:
            wire = sample["wire"]
        else:
            words = [2 if i in (0,3,7) else 0 for i in range(line_size)]
            wire = Ring(words, {"tx":7}, 10000, names)
        inlet = wire.mounts["tx"]
        upstream = neighbours(main, source)[0]
        downstream = neighbours(wire.nodes, inlet)[1]
        left = R.left(source)
        m, w = apply_D(main, source, wire.nodes, inlet, True)
        def common(m, w):
            return R.interact(splice(m,source,w,inlet), EP)
        ring = common(m,w)
        plain = common(main,wire.nodes)
        without_signal = common(m,omit(w,inlet,4))
        m_off, w_off = apply_D(main,source,omit(wire.nodes,inlet,2),inlet,True)
        without_leg = common(m_off,w_off)
        edges = successors(ring)
        assert edges[upstream] == downstream and edges[inlet] == left
        endpoints = [inlet,left,upstream,downstream]
        pos = {node:i for i,(node,_) in enumerate(ring)}
        size = len(ring)
        def distance(a,b):
            return min((pos[b]-pos[a]) % size,(pos[a]-pos[b]) % size)
        remote = (upstream,downstream)
        def distance_from_remote(node):
            return min(distance(node,end) for end in remote)
        gap = min(distance_from_remote(local) for local in (inlet,left))
        words = dict(ring)
        pairs = Counter((words[n],words[other]) for n,other in edges.items())
        assert [words[n] for n in endpoints] == [6,1,0,0]
        assert pairs[6,1] == 1
        controls = []
        for label, other in (("D_omitted",plain),("remove_a2_after_D",without_signal),
                             ("empty_b1_before_D",without_leg)):
            assert successors(other) == edges
            alternative = dict(other)
            changes = [n for n in words if words[n] != alternative[n]]
            assert changes == [inlet]
            first = distance_from_remote(inlet)
            assert first == gap
            controls.append(dict(control=label, word_at_E=alternative[inlet],
                                 equal_named_ball_through_radius=first-1,
                                 first_difference_at_radius=first))
        # An imposed swap tests sufficiency and is never used to choose an edge.
        new_edges = edges.copy()
        new_edges[upstream],new_edges[inlet] = edges[inlet],edges[upstream]
        native_main, native_wire = R.interact(m,EP), R.interact(w,EP)
        assert new_edges == successors(native_main) | successors(native_wire)
        assert words == dict(native_main + native_wire)
        return dict(start=start, input_Q=607+start-7, line_nodes=line_size,
                    live_line=line_size==23, joined_nodes=size, cut_gap=gap,
                    pairs_6_1=pairs[6,1], pairs_0_0=pairs[0,0],
                    controls=controls, imposed_swap_matches_both_rings=True)


if __name__ == "__main__":
    print(json.dumps([measure(s,n) for s,n in product((7,39),(9,11,23,47))],indent=2))
