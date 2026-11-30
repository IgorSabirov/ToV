"""Timed interventions at the native U010 write boundary."""
from copy import deepcopy
from pathlib import Path
import sys
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
for sibling in ("EXP-x27-once-boundary", "EXP-x27-combined-kernel", "EXP-x27-repair-or-rebuild"):
    sys.path.append(str(HERE.parent / sibling))
import permit

u = permit.u
OLD, SPARE, READER = "D.1.W", "S/D.1.W", "D.1.R"


class KeepUnwritten(Exception):
    """Cut immediately before the registered discard."""


def donor(slot):
    rack = u.World(u.Case("H1", "00"))
    rack.prefix = "s"
    before = rack.ledger()
    born = rack.make(0, "D", "W", slot, rack.find("D", "W", "initial"), "standby_fixture")
    assert born == OLD and rack.f["D"] == before[1]-1 and rack.p["D"] == before[6]-1
    rack.move([born], "D", "rack")
    rack.tools[SPARE] = rack.tools.pop(born)
    rack.event(0, "store_spare", local=born, qualified=SPARE, slot=slot)
    return rack


def exchange(w, rack, slot, outgoing, incoming, tick):
    ordered = (w.ledger(), rack.ledger())
    memory, waiting, reader = w.memory, w.pending, w.tools[READER]
    assert w.find("D", "W", slot) == outgoing
    assert rack.tools[incoming][:3] == ("rack", "W", slot)
    assert w.tools[outgoing][1:] == rack.tools[incoming][1:]
    w.move([outgoing], "D", "rack")
    rack.move([incoming], "rack", "D")
    w.tools[incoming], rack.tools[outgoing] = rack.tools.pop(incoming), w.tools.pop(outgoing)
    assert ordered == (w.ledger(), rack.ledger())
    assert w.memory is memory and w.pending is waiting and w.tools[READER] is reader
    assert w.find("D","W",slot) == incoming and w.find("D","R",slot) == READER
    assert not w.source_on
    w.event(tick, "exchange", removed=outgoing, installed=incoming, slot=slot)
    rack.event(tick, "exchange", removed=incoming, installed=outgoing, slot=slot)


def first_request(w, slot, word, policy, ready, buffers):
    # Capture a reference for identity checks only. Operational reads are performed
    # from w.pending or the installed tool's buffer, never from this observer.
    log_event = w.event
    observed = {}
    def observe(t, op, *args, **fields):
        if op == "prepare_continuation":
            assert not observed
            action = w.log[-1]
            assert action["id"] == fields["parent_action"] and action["used"] == OLD
            observed["record"] = w.pending
        if op == "discard_unwritten" and policy != "cancel":
            assert w.log[-1]["failure"] == "no_fuel" and observed["record"] is w.pending
            raise KeepUnwritten()
        return log_event(t, op, *args, **fields)
    with patch.object(w, "event", observe):
        try:
            receipt = permit.request(w, slot, 2, word, 0)
        except KeepUnwritten:
            assert not ready
        else:
            assert receipt.status == "SUCCESS"
            assert receipt.issue == ("ISSUED" if ready else "ISSUE_FAILED")
    original = observed["record"]
    if not ready and policy != "cancel":
        assert w.pending is original
        if policy == "writer":
            buffers[OLD], w.pending = w.pending, None
        w.event(26, "retain", holder=OLD if policy == "writer" else "D", record=original.id)
    assert w.f["D"] == 0 and not w.source_on
    return original


def trial(kind, policy, switch, add, delay, slot, first, fresh):
    ready = kind == "ready"
    w = deepcopy(permit.factory("live5" if ready else "live", slot))
    rack = donor(slot)
    buffers = {}
    original = first_request(w, slot, first, policy, ready, buffers)
    if switch != "same":
        exchange(w, rack, slot, OLD, SPARE, 27)
    if switch == "return":
        exchange(w, rack, slot, SPARE, OLD, 30+delay)
    if switch == "handoff" and OLD in buffers:
        buffers[SPARE] = buffers.pop(OLD)
        w.event(30+delay, "handoff", sender=OLD, recipient=SPARE, record=buffers[SPARE].id)
    installed = w.find("D", "W", slot)
    if kind == "clear":
        assert w.pending is original
        w.event(30+delay, "clear", record=w.pending.id)
        w.pending = None
    if kind == "disable":
        w.disabled.add(installed)
        w.event(30+delay, "disable", tool=installed)
    permit.stock(w, add, 31+delay)
    if policy == "writer":
        assert w.pending is None
        w.pending = buffers.pop(installed, None)
    retry = "absent"
    if w.pending is not None:
        assert w.pending is original
        w.event(32+delay, "retry", record=w.pending.id, same_instance=True, installed=installed)
        if w.write(32+delay, slot, "D.once"):
            retry = "written"
            assert w.memory is not original and w.log[-1]["parent"] == original.id
            assert w.log[-1]["used"] == installed
        else:
            retry = w.log[-1]["failure"]
            assert w.pending is original
    if w.pending is None:
        result = permit.request(w, slot, 1, fresh, 2+delay//12)
        status, why, bit = result.status, result.reason, result.answer
        if bit is not None:
            assert bit == fresh.count("1") % 2 and result.issue == "NOT_DUE"
    else:
        assert kind == "disable" and retry == "no_writer"
        status, why, bit = "WAIT_PENDING", retry, None
    assert not w.source_on and w.residual is None
    return dict(kind=kind, policy=policy, switch=switch, add=add, delay=delay, slot=slot,
                first=first, fresh=fresh, pending_id=original.id, installed=installed,
                retained_on_rack=OLD in buffers and buffers[OLD] is original,
                retry=retry, status=status, reason=why, bit=bit, fuel=w.f["D"],
                memory=w.memory.id, events=w.log, donor=rack.log)
