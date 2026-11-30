"""Offline specification for both crash histories and the order of registration and retirement."""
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
    setups = list(product(("XY", "YX"), ("AB", "BA")))
    for mapping, order in setups[:1 if profile == "fast" else 4]:
        for role in "AB":
            for mode, place in (("snapshot", "local"), ("snapshot", "transit"),
                                ("fence", "local"), ("fence", "transit"), ("fence", "first")):
                yield [parents, mapping, order, role, mode, place]


def inspect(row, spec):
    assert row["spec"] == spec
    parents, mapping, order, stale, mode, place = spec
    line = dict(zip("AB", mapping))
    packet = "0" + line[stale]
    events = iter(row["events"])
    counts = dict.fromkeys("XY", 0)
    fuel = 21
    tag = 0

    def expect(*args):
        actual = next(events)
        assert actual == list(args), (actual, args)

    def advance():
        nonlocal fuel, tag
        expect("inlet", ["advance"], "opened")
        fuel -= 1
        tag ^= 1

    def meter(source, req, status, emitted=None):
        delta = {l:int(l == emitted) for l in "XY"}
        for l in "XY":
            counts[l] += delta[l]
        expect("effect", source, req, status, dict(counts=counts.copy(), delta=delta))

    def deliver(source, data, delayed=False):
        nonlocal fuel
        emitted = int(data[0]) == tag
        answer = "emitted" if emitted else "rejected"
        fuel -= 1 + int(emitted)
        if delayed:
            req, status = ["apply"], [data, answer]
        else:
            req, status = ["deliver", data], answer
        meter(source, req, status, data[1] if emitted else None)
        return int(emitted)

    for r in order:
        p = "0" + line[r]
        expect("producer", ["send", p, r==stale], "captured" if r==stale else "sent")
        deliver("first-" + r, p)
    advance()
    for r in order:
        deliver("second-" + r, "1" + line[r])
    expect("producer", ["seal"], "sealed")
    expect("producer", ["finish"], "flushed")
    expect("receiver", ["extracted", packet])
    if place != "local":
        expect("receiver", ["forward"], ["forwarded", packet])
    expect("killed", -9)
    expect("inlet", ["status"], "absent")
    view = dict(writer_joined=True, sigkill=True, fifo_eof=True, registration="absent")
    expect("snapshot", view)
    proof = dict(channel="old", closing="c2", tag=0)
    old = waits = 0
    if mode == "fence":
        expect("inlet", ["proof"], None)
        expect("coordinator", [mode, view, None], "wait")
        if place == "first":
            meter("old-port", ["pump"], ["registered",packet])
            expect("inlet", ["retire"], "wait")
            expect("inlet", ["proof"], None)
            expect("coordinator", [mode, view, None], "wait")
            old += deliver("old", packet, delayed=True)
            waits += 1
        expect("inlet", ["retire"], "sealed")
        expect("inlet", ["proof"], proof)
        expect("coordinator", [mode, view, proof], "reuse")
    else:
        expect("coordinator", [mode, view, None], "reuse")
    advance()
    if place == "transit":
        registered = mode == "snapshot"
        meter("old-port", ["pump"], ["registered" if registered else "discarded", packet])
        if registered:
            old += deliver("old", packet, delayed=True)
    meter("old-port", ["pump"], ["eof"])
    if mode == "fence":
        expect("inlet", ["proof"], proof)
    bits = {l:counts[l]%2 for l in "XY"}
    expect("read", bits)
    fuel -= 2
    fresh = Counter()
    for r in order:
        if bits[line[r]] == 0:
            fresh[r] += deliver("third-" + r, "0" + line[r])
    expect("closed_ids", [parents["AB".index(r)]+"@3" for r in order])
    expect("end", dict(counts=counts, delta=dict.fromkeys("XY",0)),
           dict(epoch=tag, bits={l:counts[l]%2 for l in "XY"}, fuel=fuel))
    assert next(events, None) is None
    correct = fresh == {"A": 1, "B": 1} and old == 0
    assert counts == {"X": 3, "Y": 3} and correct == (mode == "fence" or place == "local")
    assert fuel == (4 if place == "first" else 5)
    return dict(histories=1, strict=int(correct), external_11=1, old_impulses=old,
                fresh_impulses=sum(fresh.values()), registered_waits=waits,
                fenced_drops=int(place=="transit" and mode=="fence"))


def verify(path, profile):
    results = defaultdict(Counter)
    views = defaultdict(list)
    with lzma.open(path,"rt") as stream:
        rows = map(json.loads, stream)
        for spec in cases(profile):
            row = next(rows)
            mode, place = spec[-2:]
            results[mode+"/"+place].update(inspect(row,spec))
            first = next(e for e in row["events"] if e[0]=="coordinator")
            views[tuple(spec[1:-1])].append(wire(first))
        assert next(rows, None) is None
    n = 2 if profile == "fast" else 8
    assert all(len(v)==(3 if key[-1]=="fence" else 2) and len(set(v))==1 for key,v in views.items())
    assert len(views) == 2*n and len(results)==5 and all(g["histories"]==n for g in results.values())
    return dict(histories=5*n, sigkills=5*n, matched_snapshots=n, results=dict(results),
                evidence_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                assertions=dict(equal_coordinator_inputs=True,full_matrix=True,real_receiver_loss=True,
                                gate_rejects_late_packet=True,pending_wait=True,provenance_and_fuel=True))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("--profile", required=True, choices=("fast","deep"))
    args = p.parse_args()
    print(wire(verify(args.archive,args.profile)))
