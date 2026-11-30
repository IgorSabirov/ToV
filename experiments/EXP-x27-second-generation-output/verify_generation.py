"""Verify archived traces against the published parents, without running any instrument."""
import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import product
import json
import lzma
from pathlib import Path

BASE = Path(__file__).resolve().parents[2] / "results/RUN-20261130-f4f68ca2bd42/evidence.jsonl.xz"
BASE_HASH = "38748e1f8bd3a484446c819c3b9c9779e25d6cb8395ea78c419aa4561b08b27f"
STAGES = (("sticky", tuple(product("AB", ("none", "first", "second", "both")))),
          ("toggle", (("A", "marked"), ("B", "marked"))),
          ("toggle", (("zero", "marked"), ("both", "marked"), ("both", "uncut"))))


def fixtures(profile):
    assert profile in ("fast", "deep")
    assert hashlib.sha256(BASE.read_bytes()).hexdigest() == BASE_HASH
    grouped = defaultdict(dict)
    with lzma.open(BASE, "rt") as f:
        for row in map(json.loads, f):
            if row["type"] == "source":
                key = row["word"], row["first"]
                assert row["rep"] not in grouped[key]
                grouped[key][row["rep"]] = row
    assert len(grouped) == 16
    pairs = [grouped[key] for key in sorted(grouped)]
    assert all(set(p) == {0, 1} and p[0]["ticket"][1] != p[1]["ticket"][1] for p in pairs)
    assert len({s["ticket"][1] for p in pairs for s in p.values()}) == 32
    return pairs if profile == "deep" else pairs[:1]


def wire(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def inspect(row, pair):
    queue, mapping, initial, mode, rule = (row[k] for k in ("queue", "mapping", "initial", "mode", "rule"))
    parent = dict(zip("AB", row["parents"]))
    lines = dict(zip("AB", mapping))
    jobs = {}
    for i, role in enumerate("AB"):
        src = pair[i]
        assert parent[role] == src["ticket"][1] and src["fuel"] == 8
        ticket = src["ticket"].copy()
        ticket[1] += "@1"
        jobs[role] = dict(role=role, line=lines[role], parent=parent[role], ticket=ticket, D_fuel=7)
    state = dict(generation=1, jobs=[jobs[r] for r in queue], fuel=8, done=[])
    samples = iter(row["samples"])
    counts = dict(X=0, Y=0)
    cut = rule != "uncut"

    def sample(tag, line=None):
        delta = dict(X=0, Y=0)
        if line is not None:
            counts[line] += 1
            delta[line] = 1
        assert next(samples) == [tag, dict(counts=counts, delta=delta)]

    def ids(roles):
        return [jobs[r]["ticket"][1] for r in roles]

    def pulses(events, roles):
        for role in roles:
            line = lines[role]
            assert next(events) == [["pulse", line], "emitted"]
            state["fuel"] -= 1
            sample("pulse", line)

    def finish(step, events, done):
        state["done"] = ids(done)
        assert next(events) == [["done", state["done"]], None]
        assert step["exit"] == 0 and step["stored"] == wire(state)
        assert next(events, None) is None

    def first_phase(step, roles, kill):
        assert step["entry"] == wire(state)
        events = iter(step["events"])
        pulses(events, roles)
        sample("barrier")
        assert next(events) == [["before_journal"], None if kill else "continue"]
        if kill:
            assert next(events, None) is None
            assert step["exit"] == -9 and step["stored"] == wire(state)
            sample("killed")
        else:
            finish(step, events, roles)

    s1, s2, recovery = row["steps"]
    sample("start")
    first_phase(s1, queue, False)
    assert counts == {"X": 1, "Y": 1} and state["fuel"] == 6
    state["previous_done"] = ids(queue)
    state.update(generation=2, done=[])
    for r in queue:
        jobs[r]["D_fuel"] = 6
        jobs[r]["ticket"][1] = parent[r] + "@2"
    sample("generation2")
    baseline = counts.copy()
    early = queue if initial == "both" else "" if initial == "zero" else initial
    first_phase(s2, early, cut)
    view = None
    if cut:
        assert s2["stored"] == recovery["entry"] == wire(state)
        events = iter(recovery["events"])
        reads = []
        for line in "XY":
            bit = int(counts[line] > 0) if mode == "sticky" else counts[line] % 2
            msg = next(events)
            assert msg == [["read_bit", line], bit]
            reads.append(msg)
            state["fuel"] -= 1
        if mode == "toggle":
            seen = [r for r in queue if r in early]
            todo = [r for r in queue if r not in early]
        else:
            seen = []
            todo = {"none": "", "first": queue[:1], "second": queue[1:], "both": queue}[rule]
        plan = next(events)
        assert plan == [["plan", ids(seen), ids(todo)], "go"]
        view = (recovery["entry"], reads, plan)
        pulses(events, todo)
        finish(recovery, events, [r for r in queue if r in seen or r in todo])
    else:
        assert recovery is None
    sample("final")
    assert next(samples, None) is None and state["fuel"] >= 0
    outcome = tuple(counts[lines[r]] - baseline[lines[r]] for r in "AB")
    if mode == "toggle":
        assert outcome == (1, 1) and state["done"] == ids(queue)
        assert state["fuel"] == (2 if cut else 4)
    return outcome, view, cut


def verify(path, profile):
    pairs = fixtures(profile)
    scenarios = ((p, m, q, initial, mode, rule)
                 for mode, combinations in STAGES for p in pairs
                 for m, q in product(("XY", "YX"), ("AB", "BA")) for initial, rule in combinations)
    outcomes = defaultdict(Counter)
    matches = defaultdict(dict)
    totals = Counter()
    stopped_success = Counter()
    with lzma.open(path, "rt") as stream:
        rows = map(json.loads, stream)
        for pair, m, q, initial, mode, rule in scenarios:
            row = next(rows)
            expected = ([pair[i]["ticket"][1] for i in (0, 1)], m, q, initial, mode, rule)
            assert tuple(row[k] for k in ("parents", "mapping", "queue", "initial", "mode", "rule")) == expected
            result, view, cut = inspect(row, pair)
            group = "main" if initial in ("A", "B") else initial
            key = "/".join((mode, group, rule))
            outcomes[key]["".join(map(str, result))] += 1
            if group == "main":
                matches[tuple(expected[0]), m, q, mode, rule][initial] = view
                if mode == "toggle" and result == (1, 1):
                    stopped_success[initial] += 1
            totals["histories"] += 1
            totals["sigkills"] += cut
        assert next(rows, None) is None
    for (_, _, _, mode, _), pair_views in matches.items():
        a, b = pair_views["A"], pair_views["B"]
        assert a[0] == b[0]
        if mode == "sticky":
            assert a == b
        else:
            assert a[1] != b[1] and a[2] != b[2]
    n = 4 * len(pairs)
    assert totals == {"histories": n * 13, "sigkills": n * 12}
    assert stopped_success == {"A": n, "B": n}
    assert len(matches) == n * 5
    assert outcomes["sticky/main/none"] == {"10": n, "01": n}
    assert outcomes["sticky/main/both"] == {"21": n, "12": n}
    for rule in ("first", "second"):
        assert outcomes["sticky/main/" + rule] == {"11": n, "20": n // 2, "02": n // 2}
    return dict(**totals, preparations=n, after_first_success=dict(stopped_success),
                outcomes={k: dict(v) for k, v in outcomes.items()},
                evidence_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                assertions=dict(full_matrix=True, independent_pulses=True, durable_inputs=True,
                                fuel_and_ids=True, per_generation_once=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    parser.add_argument("--profile", required=True, choices=("fast", "deep"))
    args = parser.parse_args()
    print(wire(verify(args.path, args.profile)))
