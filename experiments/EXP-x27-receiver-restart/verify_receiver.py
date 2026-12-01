"""Reconstruct source, transition order, receiver evidence and fuel from archived observations."""
import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import product
import json
import lzma
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-x27-second-generation-output"))
from verify_generation import fixtures, wire


def cases(profile):
    pair, = fixtures("fast")
    parents = [pair[i]["ticket"][1] for i in (0, 1)]
    preparations = list(product(("XY", "YX"), ("AB", "BA")))
    for mapping, order in preparations[:1 if profile == "fast" else 4]:
        for role, variant in product("AB", ("pending", "durable", "foreign", "unscoped")):
            yield [parents, mapping, order, role, variant]


def inspect(row, spec):
    assert row["spec"] == spec
    parents, mapping, order, stale, variant = spec
    line = dict(zip("AB", mapping))
    events = iter(row["events"])
    counts = dict.fromkeys("XY", 0)
    fuel = 21
    epoch = 0

    def expect(*event):
        assert next(events) == list(event), event

    def advance():
        nonlocal fuel, epoch
        expect("advance", "opened")
        fuel -= 1
        epoch ^= 1

    def effect(source, packet, slot=None):
        nonlocal fuel
        delta = dict.fromkeys("XY", 0)
        allowed = epoch == int(packet[0])
        delta[packet[1]] = int(allowed)
        counts[packet[1]] += int(allowed)
        fuel -= 1 + int(allowed)
        status = "emitted" if allowed else "rejected"
        req = ["apply", slot] if slot else ["deliver", packet]
        answer = [packet, status] if slot else status
        expect("effect", source, req, answer, dict(counts=counts.copy(), delta=delta))
        return sum(delta.values())

    old = "0" + line[stale]
    previous = dict(channel="old", tag=0, closing="c1")
    current = dict(channel="old", tag=0, closing="c2")
    exact = variant != "unscoped"

    for r in order:
        packet = "0" + line[r]
        expect("writer", ["send", packet, r == stale], "captured" if r == stale else "sent")
        effect("first-" + r, packet)
    advance()
    for r in order:
        effect("second-" + r, "1" + line[r])
    expect("prior", ["take"], ["submitted", old, "pending"])
    assert effect("prior", old, "c1") == 0
    expect("prior", ["assess"], ["eof", "rejected", "written"])
    expect("prior", ["ack"], previous)
    expect("writer", ["seal"], "sealed")
    expect("writer", ["finish"], "flushed")
    expect("joined", True)
    expect("original", ["take"], ["submitted", old, "pending"])
    late = variant == "durable"
    if late:
        old_pulses = effect("old", old, "c2")
        expect("original", ["assess"], ["eof", "rejected", "written"])
    expect("sigkill", -9, late)
    expect("gate", ["c2", True, None, exact], "wait")
    if variant in ("foreign", "unscoped"):
        expect("gate", ["c2", True, previous, exact], "wait" if exact else "open")
        if not exact:
            advance()
    if not late:
        expect("replacement", ["assess"], ["eof", "pending", "wait"])
        old_pulses = effect("old", old, "c2")
    if exact:
        proof = ["loaded", "c2"] if late else ["eof", "rejected", "written"]
        expect("replacement", ["assess"], proof)
        expect("replacement", ["ack"], current)
        expect("gate", ["c2", True, current, True], "open")
        advance()
    assert epoch == 0
    bits = {l: counts[l] % 2 for l in "XY"}
    expect("read", bits)
    fuel -= 2
    fresh = Counter()
    for r in order:
        if not bits[line[r]]:
            fresh[r] += effect("third-" + r, "0" + line[r])
    expect("closed_ids", [parents["AB".index(r)] + "@3" for r in order])
    expect("end", dict(counts=counts.copy(), delta=dict.fromkeys("XY", 0)),
           dict(epoch=epoch, bits={l: counts[l]%2 for l in "XY"}, fuel=fuel))
    assert next(events, None) is None
    strict = old_pulses == 0 and fresh == {"A": 1, "B": 1}
    assert strict == exact and counts == {"X":3, "Y":3} and fuel == (3 if exact else 4)
    return dict(histories=1, strict=int(strict), external_11=1, old_impulses=old_pulses,
                fresh_impulses=sum(fresh.values()), reused_receipts=int(late),
                foreign_wait=int(variant == "foreign"))


def verify(path, profile):
    groups = defaultdict(Counter)
    with lzma.open(path, "rt") as archive:
        rows = map(json.loads, archive)
        for spec in cases(profile):
            groups[spec[-1]].update(inspect(next(rows), spec))
        assert next(rows, None) is None
    n = 8 if profile == "deep" else 2
    assert len(groups) == 4 and all(g["histories"] == n for g in groups.values())
    return dict(histories=4*n, sigkills=4*n, results=dict(groups),
                evidence_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                assertions=dict(full_matrix=True,receiver_killed=True,independent_meter=True,
                                wait_and_resume=True,scope_control=True,device_fuel=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("--profile", required=True, choices=("fast", "deep"))
    args = parser.parse_args()
    print(wire(verify(args.archive, args.profile)))
