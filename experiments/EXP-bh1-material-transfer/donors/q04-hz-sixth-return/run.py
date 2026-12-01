"""Test a conditional physical contact using the original receiver, output and shell meter."""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
from unittest.mock import patch
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "donor"))
import experiment as source
import shell_geometry as shell

Output = source.Output
PHASES = ((0, 0), (0, 1), (1, 1), (1, 0))
CUTS = {16, 17, 18, 20, 21, 22, 24, 38, 39, 40, 42, 43, 44, 46, 80}
MODES = ("coupled", "tip_contact_open", "memory_wire_open", "one_extra_link")
ROD_POINT = tuple(h + (i == 0) for i, h in enumerate(shell.HUB))
RAY_ROD = shell.radial_packet({"U": ROD_POINT})["U"]
AXIS_ROD = shell.axis_packet({"H": shell.HUB, "U": ROD_POINT}, "HU")["HU"][0]


def contact(bits, outgoing):
    """Return the detent and preserved output bit of a controlled local permutation."""
    y, z = bits
    return ((z, 1 - y) if outgoing else bits), outgoing


@lru_cache(None)
def read_cut(state):
    # #105 observes a stationary, independently readable copy of this configuration.
    tips = shell.vertices(state)
    packet = shell.radial_packet(tips)
    axes = shell.axis_packet({"H": shell.HUB, "Z": tips["Z"]}, "HZ")["HZ"]
    squared_hz = sum(t * t for t in axes) // (AXIS_ROD ** 2)
    assert sum(t * t for t in axes) == squared_hz * AXIS_ROD ** 2
    assert (packet["Z"] - 2) ** 2 < squared_hz * RAY_ROD ** 2 <= packet["Z"] ** 2
    volumes, faces = shell.surface_read(shell.gather(tips), AXIS_ROD)
    assert len(volumes) == 8 and faces == 16
    return dict(raw_echoes=packet, hz=packet["Z"] / RAY_ROD, hz_squared_axes=squared_hz,
                outer_radius=shell.radial_read(packet, RAY_ROD), axis_ticks_hz=axes)


class Tip:
    def __init__(self, initial):
        self.detent = initial
        self.sent = 0

    def step(self, bit):
        self.detent, bit_out = contact(self.detent, bit)
        assert bit_out == bit
        self.sent += bit_out


class Chain:
    """One full upstream source with counterfactual downstream copies; no feedback to it."""
    def __init__(self, phase, keep_cuts):
        self.step_number = -1
        self.live = Output()
        self.unwired = Output()
        self.tips = {mode: Tip(phase) for mode in MODES}
        self.delay = 0
        self.keep_cuts = keep_cuts
        self.cuts = {}
        self.pulses, self.splits, self.returns = [], [], []
        self.changes = {mode: [] for mode in MODES}

    def step(self, pulse):
        self.step_number += 1
        q = self.step_number
        split, name, returned = self.live.step(pulse)
        off_split, _, off_return = self.unwired.step(0)
        assert not off_split and not off_return and len(self.unwired.ring) == 3
        if pulse:
            self.pulses.append(q)
        if split:
            self.splits.append(q)
        if returned:
            self.returns.append(q)
        applied = (returned, 0, off_return, self.delay)
        self.delay = returned
        for (mode, tip), bit in zip(self.tips.items(), applied):
            old = tip.detent
            tip.step(bit)
            if old != tip.detent:
                self.changes[mode].append(dict(q=q, before=old, after=tip.detent,
                    echo_before=read_cut(old)["raw_echoes"]["Z"],
                    echo_after=read_cut(tip.detent)["raw_echoes"]["Z"]))
        if self.keep_cuts and q in CUTS:
            self.cuts[q] = dict(live_edges=len(self.live.ring), no_wire_edges=len(self.unwired.ring),
                modes={mode: dict(state=tip.detent, raw=read_cut(tip.detent)["raw_echoes"])
                       for mode, tip in self.tips.items()})
        return split, name, returned


def run_case(case, initial=(0, 0), keep_cuts=False, **opts):
    chain = Chain(initial, keep_cuts)
    with patch.object(source, "Output", return_value=chain):
        data = source.run(case, stop=80, **opts)
    assert data["hits"] == case["hits"]
    expected = [] if case["omitted"] else [case["hits"][5][0]]
    assert data["output"] == chain.pulses == expected
    assert [t for t, _ in data["named_splits"]] == chain.splits == [q + 1 for q in expected]
    assert chain.returns == [q + 4 for q in expected]
    for mode, tip in chain.tips.items():
        diff = chain.changes[mode]
        signed = [c["echo_after"] - c["echo_before"] for c in diff]
        if mode in ("coupled", "one_extra_link") and expected:
            assert [c["q"] for c in diff] == [expected[0] + 4 + (mode == "one_extra_link")]
            assert tip.sent == 1 and tip.detent == PHASES[(PHASES.index(initial) + 1) % 4]
            assert signed == [{(0,0):-5732, (0,1):0, (1,1):5732, (1,0):0}[initial]]
        else:
            assert not diff and tip.sent == 0 and tip.detent == initial
    row = dict(gap=case["gap"], mask=case["mask"], omitted=case["omitted"], initial=initial,
               hits=[a[0] for a in data["hits"]], pulses=chain.pulses, splits=chain.splits,
               return_at_b1=chain.returns, changes=chain.changes,
               final_echo={mode:read_cut(tip.detent)["raw_echoes"]["Z"] for mode,tip in chain.tips.items()})
    if keep_cuts:
        row["cuts"] = chain.cuts
    return row


def main(outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    cases = json.loads((ROOT / "donor/reference.json").read_text())
    assert RAY_ROD == AXIS_ROD == 2048
    assert sorted(contact(bits, q) for bits in PHASES for q in (0,1)) == sorted(product(PHASES, (0,1)))
    for i, phase in enumerate(PHASES):
        assert contact(phase, 1) == (PHASES[(i + 1) % 4], 1)
    def write(name, value):
        (outdir / name).write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n")

    selected = [c for c in cases if c["gap"] == 2 and (c["mask"], c["omitted"])
                in (("111111", []), ("011111", []), ("011111", [0]))]
    assert len(selected) == 3
    all_rows = [run_case(c) for c in cases]
    traces = [run_case(c, phase, keep_cuts=True) for phase in PHASES for c in selected]
    for c in selected:
        alternate = run_case(c, rotation=41, rename=183)
        assert alternate == next(row for row in all_rows if
            (row["gap"], row["mask"], row["omitted"]) == (c["gap"], c["mask"], c["omitted"]))
    counts = Counter(str(row["final_echo"]["coupled"]) for row in all_rows)
    assert len(all_rows) == 768 and counts == {"21284":192, "27016":576}
    assert all(row["final_echo"][key] == 27016 for row in all_rows
               for key in ("tip_contact_open", "memory_wire_open"))
    write("cases.json", all_rows)
    write("traces.json", traces)
    report = dict(rod_ticks=RAY_ROD, source_histories=len(cases), total_incoming=sum(len(row["hits"]) for row in all_rows),
                  connected_final_echo_counts=counts, phases={str(p):read_cut(p) for p in PHASES},
                  additional_full_runs=len(traces) + len(selected),
                  phase_gate_states=8, signed_change_per_trigger=[-5732,0,5732,0],
                  open_controls_unchanged_per_mode=len(all_rows))
    write("summary.json", report)
    print(json.dumps({k:v for k,v in report.items() if k != "phases"}, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", type=Path)
    main(parser.parse_args().outdir)
