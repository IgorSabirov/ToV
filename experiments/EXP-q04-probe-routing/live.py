"""Capture input to the unmodified donor's D on the target passage."""
from contextlib import ExitStack
from unittest.mock import patch

import emitter


def capture(start):
    target = {7: 607, 39: 639}[start]
    names = emitter.base.Names()
    rings = []
    snapshot = {}
    tick = 0
    donor_D = emitter.apply_D
    donor_ring = emitter.Ring

    class Captured(Exception):
        pass

    def record_ring(*args):
        ring = donor_ring(*args)
        rings.append(ring)
        return ring

    def record_D(main, source, lead, inlet, joined):
        nonlocal tick
        if tick == target:
            wire, actuator = rings
            assert joined and wire.nodes == lead and wire.mounts["tx"] == inlet
            assert dict(main)[source] == 3 and dict(lead)[inlet] == 2
            assert not wire.markers and not actuator.markers
            snapshot.update(names=names, main=main, source=source, wire=wire, actuator=actuator)
            raise Captured
        tick += 1
        return donor_D(main, source, lead, inlet, joined)

    with ExitStack() as stack:
        stack.enter_context(patch.object(emitter.base, "Names", return_value=names))
        stack.enter_context(patch.object(emitter, "Ring", side_effect=record_ring))
        stack.enter_context(patch.object(emitter, "apply_D", record_D))
        try:
            emitter.run(start, stop=target)
        except Captured:
            pass
    assert snapshot
    return snapshot
