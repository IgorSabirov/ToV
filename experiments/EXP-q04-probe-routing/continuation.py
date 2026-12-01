"""Follow both payloads after independently removing either at the actual post-I cut."""
from contextlib import ExitStack
from itertools import product
import json
from unittest.mock import patch

from emitter import EP, R, apply_D, base, prepare
from live import capture


def first_transport(before, mounts, carrier, bit, keep):
    mid = R.interact(before, EP)
    positions = {node: i for i, (node, _) in enumerate(mid)}
    carrier_mid, = base.a_through_I(before, {carrier: bit})
    assert dict(mid)[carrier_mid] & bit
    kept = tuple((n, w & ~bit if n == carrier_mid and not keep else w) for n, w in mid)
    after = R.transport(kept, 2)
    mapped = base.b_through_I(before, mounts)
    mounts = {k: after[positions[n]][0] for k, n in mapped.items()}
    carried = after[(positions[carrier_mid]-1) % len(after)][0] if keep else None
    return after, mounts, carried


def trial(start, keep_probe, keep_signal):
    initial = capture(start)
    begin = 607 + start - 7
    end = 723 + start - 7
    wire, actuator, names = (initial[k] for k in ("wire", "actuator", "names"))
    with ExitStack() as stack:
        for attr in ("left", "right", "join"):
            stack.enter_context(patch.object(R, attr, getattr(names, attr)))
        main, ports, probe = prepare(names, start, 8, 0, 0, False)
        for _ in range(begin):
            main, ports, probe = base.advance(main, ports, probe)
        assert main == initial["main"] and probe == ports["6"] == initial["source"]
        inlet = wire.mounts["tx"]
        main, lead = apply_D(main, probe, wire.nodes, inlet, True)
        assert dict(lead)[inlet] == 6
        assert not dict(lead)[wire.mounts["rx"]] & 4
        assert actuator.exchange("act", None) is None
        actuator.step()
        main, ports, probe = first_transport(main, ports, probe, 1, keep_probe)
        wire.nodes, wire.mounts, signal = first_transport(lead, wire.mounts, inlet, 4, keep_signal)
        wire.markers = {signal: begin} if keep_signal else {}
        hits, splits, receipts, path = [], [], [], []
        for q in range(begin+1, end+1):
            expected_probe = [] if probe is None else [probe]
            assert [n for n,w in main if w & 1] == expected_probe
            if probe == ports["5"]:
                hits.append(q)
            for n, tag in wire.markers.items():
                if tag == begin:
                    indices = {u: i for i,(u,_) in enumerate(wire.nodes)}
                    path.append([q,(indices[n]-indices[wire.mounts["rx"]]) % len(wire.nodes)])
            tx = wire.mounts["tx"]
            old = wire.nodes
            main, wire.nodes = apply_D(main, ports["6"], old, tx, True)
            changes = [(n,a,b) for (n,a),(_,b) in zip(old,wire.nodes,strict=True) if a!=b]
            if changes:
                assert changes == [(tx,2,6)] and tx not in wire.markers
                wire.markers[tx] = q
            received = wire.exchange("rx", None)
            if received == begin:
                receipts.append(q)
            actuator.exchange("act", received if dict(main)[ports["5"]] == 9 else None)
            target = actuator.mounts["act"]
            def observe(before, mid):
                if dict(before)[target] == 12:
                    children = dict(mid)
                    assert target not in children and (children[R.left(target)], children[R.right(target)]) == (8,4)
                    splits.append(q)
            actuator.step(observe)
            wire.step()
            if q < end:
                main, ports, probe = base.advance(main, ports, probe)
    assert hits == ([begin+7,end] if keep_probe else [])
    assert receipts == ([begin+7] if keep_signal else [])
    assert splits == ([begin+7] if keep_probe and keep_signal else [])
    assert path == ([[begin+i,7-i] for i in range(1,8)] if keep_signal else [])
    return dict(start=start, after_I_of_cycle=begin, last_observation=end, keep_a1=keep_probe,
                keep_a2=keep_signal, original_a1_at_station=hits, original_a2_at_receiver=receipts,
                original_a2_path=path, split_before_Q=splits)


if __name__ == "__main__":
    rows = [trial(s, a, b) for s in (7,39) for a,b in product((False,True),repeat=2)]
    print(json.dumps(rows, indent=2))
