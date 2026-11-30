"""Offline verification. Use the meter's observed transport slots to attribute identical packets."""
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
    scenarios = list(product((1, 2), "AB", ("zero", "A", "B")))
    scenarios.extend((0, "none", prefix) for prefix in ("zero", "A", "B"))
    for m, pair, mapping, queue in product((2, 3), fixtures(profile), ("XY", "YX"), ("AB", "BA")):
        for source, role, prefix in scenarios:
            yield pair, mapping, queue, m, source, role, prefix


def inspect(row, spec):
    pair, mapping, queue, m, source, stale, prefix = spec
    parents = [pair[i]["ticket"][1] for i in (0, 1)]
    assert [row[k] for k in ("parents", "mapping", "queue", "modulus", "source", "role", "prefix")] == [
        parents, mapping, queue, m, source, stale, prefix]
    line = dict(zip("AB", mapping))
    assert all(s["fuel"] == 8 for s in pair.values())
    jobs = {r: dict(role=r, parent=p, line=line[r], D_fuel=7) for r, p in zip("AB", parents)}
    state = dict(generation=1, modulus=m, jobs=[jobs[r] for r in queue], completed=[], done=[])
    events = iter(row["events"])
    slots = {}
    held = None
    counts = dict(X=0,Y=0)
    silent = dict(issued="", held="", arrival="", delta=dict(X=0,Y=0))
    attributed = Counter()
    fuel = 21
    generation = 1
    arrivals = []

    def delivery(role, *, is_copy=False):
        nonlocal fuel, held
        op, device_input, ack, meter = next(events)
        assert op == "delivery"
        if is_copy:
            assert held and not meter["issued"] and not meter["held"]
            assert meter["arrival"] == held
        else:
            origin = str((generation - 1) % m) + line[role]
            frame = meter["issued"]
            assert frame == f"{len(slots):02x}" + origin and meter["arrival"] == frame
            slots[frame[:2]] = (generation, role, origin)
            if (generation, role) == (source, stale):
                assert held is None and meter["held"] == frame
                held = frame
            else:
                assert meter["held"] == ""
        frame = meter["arrival"]
        issue_gen, issue_role, original_bytes = slots[frame[:2]]
        assert (issue_gen, issue_role) == ((source if is_copy else generation), role)
        assert device_input == frame[2:] == original_bytes
        # Decide the reference response from true source age; read pulse multiplicity from the meter.
        accepted = ((generation - issue_gen) % m == 0)
        assert ack == ("emitted" if accepted else "rejected")
        delta = meter["delta"]
        assert delta == {l: int(accepted and l == line[role]) for l in "XY"}
        for l, n in delta.items():
            counts[l] += n
        fuel -= 1 + sum(delta.values())
        if generation == 3:
            attributed[issue_gen, issue_role] += sum(delta.values())
            arrivals.append(device_input)

    for generation in (1, 2):
        for role in queue:
            delivery(role)
        done = [jobs[r]["parent"]+"@"+str(generation) for r in queue]
        state["done"] = done
        assert next(events) == ["handoff", state, "opened", silent]
        assert counts == {"X":generation, "Y":generation}
        fuel -= 1
        state["completed"].extend(done)
        state.update(generation=generation+1, done=[])
        for job in state["jobs"]:
            job["D_fuel"] -= 1
    generation = 3
    baseline = counts.copy()
    if prefix != "zero":
        delivery(prefix)
    if source:
        delivery(stale, is_copy=True)
    assert next(events) == ["killed", -9, silent]
    assert row["boundary"] == wire(state)
    cut_arrivals = tuple(arrivals)
    bits = {}
    for l in "XY":
        op, address, reading = next(events)
        assert (op,address,reading) == ("read",l,counts[l] % 2)
        bits[l] = reading
        fuel -= 1
    pending = [r for r in queue if bits[line[r]] == 0]
    plan = next(events)
    assert plan == ["plan", [jobs[r]["parent"]+"@3" for r in pending]]
    for r in pending:
        delivery(r)
    assert next(events) == ["finished",0,silent] and next(events,None) is None
    state["done"] = [jobs[r]["parent"]+"@3" for r in queue]
    assert row["final"] == wire(state)
    assert row["output"] == dict(epoch=2 % m, bits={l:n%2 for l,n in counts.items()}, fuel=fuel)
    total = tuple(counts[l]-baseline[l] for l in mapping)
    old = sum(count for (born, _),count in attributed.items() if born < 3)
    ok = old == 0 and (attributed[3,"A"],attributed[3,"B"]) == (1,1)
    if source == 1 and m == 2:
        assert not ok and old == 1
        assert attributed[3,stale] == (2 if prefix == stale else 0)
        assert fuel == (1 if prefix == stale else 5)
    else:
        assert ok and total == (1,1) and fuel == (4 if source else 5)
    return total, ok, old, (cut_arrivals, row["boundary"], bits, plan)


def verify(path, profile):
    n = 64 if profile == "deep" else 4
    groups = defaultdict(Counter)
    views = defaultdict(dict)
    histories = 0
    with lzma.open(path, "rt") as f:
        rows = map(json.loads, f)
        for spec in cases(profile):
            row = next(rows)
            total, ok, old, view = inspect(row, spec)
            pair, mapping, queue, m, source, stale, prefix = spec
            stats = groups[f"M{m}/source{source}"]
            stats["histories"] += 1
            stats["correct"] += int(ok)
            stats["old_pulses"] += old
            stats["channels_"+"".join(map(str,total))] += 1
            if m == 2 and ((source == 1 and prefix == "zero") or (source == 0 and prefix in ("A","B"))):
                role = stale if source else prefix
                views[tuple(row["parents"]),mapping,queue,role][source] = view
            histories += 1
        assert next(rows,None) is None
    assert histories == 30*n and len(views) == 2*n
    assert all(v[0] == v[1] for v in views.values())
    for m, source in product((2,3),(0,1,2)):
        count = (6 if source else 3)*n
        if (m,source) == (2,1):
            expected = dict(histories=count,correct=0,old_pulses=count,channels_11=4*n,channels_31=n,channels_13=n)
        else:
            expected = dict(histories=count,correct=count,old_pulses=0,channels_11=count)
        assert groups[f"M{m}/source{source}"] == expected
    return dict(histories=histories, sigkills=histories, equal_view_pairs=len(views),
                groups={k:dict(v) for k,v in groups.items()},
                evidence_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                assertions=dict(full_matrix=True, traced_copy=True, observer_only_slots=True,
                                recoveries_verified=True, resource_books=True, indistinguishable_pair=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("--profile", required=True, choices=("fast","deep"))
    args = parser.parse_args()
    print(wire(verify(args.archive,args.profile)))
