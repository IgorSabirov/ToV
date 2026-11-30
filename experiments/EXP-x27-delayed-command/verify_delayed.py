"""Replay the witness without importing the apparatus or accepting completion as evidence."""
import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import product
import json
import lzma
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "EXP-x27-second-generation-output"))
from verify_generation import fixtures, wire


def cases(profile):
    pairs = fixtures(profile)
    scenarios = list(product(("A", "B"), ("zero", "A", "B"))) + [("none", "A"), ("none", "B")]
    for mode, pair, mapping, queue in product(("plain", "guard"), pairs, ("XY", "YX"), ("AB", "BA")):
        for stale, prefix in scenarios:
            yield pair, mapping, queue, mode, stale, prefix


def inspect(row, spec):
    pair, mapping, queue, mode, stale, prefix = spec
    parents = [pair[i]["ticket"][1] for i in (0, 1)]
    assert tuple(row[k] for k in ("parents", "mapping", "queue", "mode", "stale", "prefix")) == (
        parents, mapping, queue, mode, stale, prefix)
    lines = dict(zip("AB", mapping))
    jobs = {r: dict(role=r, parent=parents[i], line=mapping[i], D_fuel=7) for i, r in enumerate("AB")}
    assert all(pair[i]["fuel"] == 8 for i in (0, 1))
    first_ids = [jobs[r]["parent"] + "@1" for r in queue]
    second_ids = [jobs[r]["parent"] + "@2" for r in queue]
    events = iter(row["events"])
    counts = {"X": 0, "Y": 0}
    by_origin = Counter()
    quiet = ["", {"X": 0, "Y": 0}]
    fuel = 16

    def observe(kind, expected_packet, epoch):
        nonlocal fuel
        event_kind, issued, ack, measurement = next(events)
        tapped, deltas = measurement
        assert event_kind == kind and issued == expected_packet and tapped == issued
        accepted = mode == "plain" or int(tapped[0]) == epoch
        expected_delta = {line: int(accepted and line == tapped[1]) for line in "XY"}
        assert deltas == expected_delta and ack == ("emitted" if accepted else "rejected")
        # Attribute only a marker actually read, to the packet independently tapped for that delivery.
        magnitude = sum(deltas.values())
        fuel -= 1 + magnitude
        for line, change in deltas.items():
            counts[line] += change
        if epoch == 1:
            by_origin[tapped] += magnitude

    for role in queue:
        observe("send", "0" + lines[role], 0)
    state = dict(jobs=[jobs[r] for r in queue], epoch=0, done=first_ids)
    assert next(events) == ["handoff", state, "opened", quiet]
    assert counts == {"X": 1, "Y": 1}
    baseline = counts.copy()
    fuel -= 1
    for job in state["jobs"]:
        job["D_fuel"] -= 1
    state.update(epoch=1, done=[], previous_done=first_ids)
    if prefix != "zero":
        observe("send", "1" + lines[prefix], 1)
    if stale != "none":
        observe("replay", "0" + lines[stale], 1)
    assert next(events) == ["killed", -9, quiet] and row["boundary"] == wire(state)
    bits = []
    for line in "XY":
        op, address, reading = next(events)
        assert (op, address, reading) == ("read", line, counts[line] % 2)
        bits.append(reading)
        fuel -= 1
    todo = [r for r in queue if bits["XY".index(lines[r])] == 1]
    plan = next(events)
    assert plan == ["plan", [jobs[r]["parent"] + "@2" for r in todo]]
    for role in todo:
        observe("resume", "1" + lines[role], 1)
    assert next(events) == ["finished", 0, quiet] and next(events, None) is None
    state["done"] = second_ids
    assert row["final"] == wire(state)
    assert row["output"] == {"fuel": fuel, "epoch": 1, "bits": {l: counts[l] % 2 for l in "XY"}}
    totals = tuple(counts[l] - baseline[l] for l in mapping)
    correct = (by_origin["0X"] + by_origin["0Y"] == 0 and
               (by_origin["1X"], by_origin["1Y"]) == (1, 1))
    if mode == "guard" or stale == "none":
        assert correct and totals == (1, 1) and fuel == (5 if stale == "none" else 4)
    else:
        assert not correct and by_origin["0" + lines[stale]] == 1
        if prefix == stale:
            assert by_origin["1" + lines[stale]] == 2 and fuel == 1
        else:
            assert by_origin["1" + lines[stale]] == 0 and fuel == 5
    return totals, correct, (row["boundary"], bits, plan)


def verify(path, profile):
    n = 64 if profile == "deep" else 4
    groups = defaultdict(Counter)
    matched_views = defaultdict(dict)
    histories = 0
    with lzma.open(path, "rt") as stream:
        rows = map(json.loads, stream)
        for spec in cases(profile):
            row = next(rows)
            pair, mapping, queue, mode, stale, prefix = spec
            totals, correct, view = inspect(row, spec)
            stats = groups[mode + ("/clean" if stale == "none" else "/replay")]
            stats["histories"] += 1
            stats["provenance_pass"] += int(correct)
            stats["channel_11"] += int(totals == (1, 1))
            stats["channels_" + "".join(map(str, totals))] += 1
            if mode == "plain" and (stale == "none" or prefix == "zero"):
                role = prefix if stale == "none" else stale
                key = tuple(row["parents"]), mapping, queue, role
                matched_views[key]["fresh" if stale == "none" else "stale"] = view
            histories += 1
        assert next(rows, None) is None
    assert histories == 16 * n and len(matched_views) == 2 * n
    assert all(v["fresh"] == v["stale"] for v in matched_views.values())
    plain = groups["plain/replay"]
    assert plain["histories"] == 6*n and plain["provenance_pass"] == 0 and plain["channel_11"] == 4*n
    assert plain["channels_31"] == plain["channels_13"] == n
    for group, count in (("guard/replay", 6*n), ("plain/clean", 2*n), ("guard/clean", 2*n)):
        assert groups[group]["histories"] == groups[group]["provenance_pass"] == groups[group]["channel_11"] == count
    return dict(histories=histories, sigkills=histories, equal_view_pairs=len(matched_views),
                groups={k:dict(v) for k,v in groups.items()},
                evidence_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                assertions=dict(complete=True, real_kills=True, tapped_inputs=True, independent_markers=True,
                                stale_rejected=True, resource_books=True, indistinguishable_plain_views=True))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("--profile", required=True, choices=("fast", "deep"))
    args = p.parse_args()
    print(wire(verify(args.archive, args.profile)))
