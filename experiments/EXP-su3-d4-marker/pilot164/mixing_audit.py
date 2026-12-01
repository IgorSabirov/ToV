"""Diagnose the frozen #164 calibration snapshots without advancing a chain."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import NormalDist, median

import numpy as np

SEEDS = range(13501, 13505)
OBSERVABLES = ("plaquette", "polyakov_abs", "M_plus_density")
CADENCE = 8
LATEST_PRIMARY = (72, 72, 64, 64)
BUNDLED_PRIMARY = (64, 64, 64, 56)


def load_history(root, seed, final_cycle, geometry, beta):
    samples = []
    journal_hash = hashlib.sha256()
    for cycle in range(CADENCE, final_cycle + 1, CADENCE):
        path = root / str(seed) / f"sample-{cycle:05}.json"
        data = path.read_bytes()
        row = json.loads(data)
        if (row["role"], row["seed"], row["cycle"], row["sweep"], row["geometry"], row["beta"]) != (
            "calibration", seed, cycle, cycle, geometry, beta
        ):
            raise ValueError(f"Unexpected measurement at {path}")
        journal_hash.update(hashlib.sha256(data).digest())
        samples.append(row)
    return samples, journal_hash.hexdigest()


def scalar_streams(rows):
    raw_even = []
    for r in rows:
        cut, = [v for v in r["counts_by_cut"] if v["cut_rad"] == 0]
        axes = [cut["axes"][k] for k in "xyz"]
        raw_even.append(sum(a["M_plus"] for a in axes) / sum(a["accepted"] for a in axes))
    return np.array([[r["plaquette"] for r in rows], [r["polyakov_abs"] for r in rows], raw_even])


def direct_iat(stream):
    """Direct lag products, independently of the production FFT."""
    y = stream - np.mean(stream)
    n = len(y)
    variance = np.dot(y, y) / n
    if n < 8 or variance <= 0:
        raise ValueError("Unresolved autocorrelation")
    def acf(lag):
        return np.dot(y[:-lag], y[lag:]) / ((n-lag)*variance)
    tau, previous, window = 0.5, math.inf, 0
    for k in range(1, min(n//2, n-1), 2):
        pair = acf(k) + acf(k+1)
        if pair <= 0:
            break
        previous = min(previous, pair)
        tau += previous
        window = k+1
        if window >= 5*tau:
            break
    return float(tau), window


def diagnose(x):
    tau, window = direct_iat(x)
    halves = [direct_iat(p)[0] for p in np.array_split(x, 2)]
    return dict(tau=tau, window=window, halves=halves, ess=len(x)/(2*tau),
                length_ok=len(x) >= 50*tau, halves_ok=all(min(t,tau) >= .5*max(t,tau) for t in halves))


def strata(p, cuts):
    low, high = p <= cuts[0], p >= cuts[1]
    labels = np.where(low, -1, np.where(high, 1, 0))
    extremes = labels[labels != 0]
    return dict(low=int(low.sum()), high=int(high.sum()), middle=int((labels==0).sum()),
                switches_ignoring_middle=int(np.count_nonzero(np.diff(extremes))))


def checkpoint(root, row):
    file = root / str(row["seed"]) / f"links-{row['cycle']:05}.npy"
    field = np.load(file, allow_pickle=False, mmap_mode="r")
    if field.shape != (*row["geometry"],4,3,3) or field.dtype != np.dtype("<c16") or not field.flags.c_contiguous:
        raise ValueError("Unexpected checkpoint layout")
    digest = hashlib.sha256(memoryview(field).cast("B")).hexdigest()
    state = row["state"]
    if digest != row["source_sha256"] or len(state)!=4 or not all(type(s) is int and 0<=s<2**64 for s in state) or not any(state):
        raise ValueError("Checkpoint or random state mismatch")
    return digest


def run(root, bundled=False):
    reference = root / ("DIAGNOSTICS.json" if bundled and (root / "DIAGNOSTICS.json").exists() else "extension_diagnostics.json")
    archived = json.loads(reference.read_text())
    data, inputs = {}, {}
    for seed in SEEDS:
        rows, inputs[seed] = load_history(root/"run", seed, 4096, [4,24,24,24], 5.69275)
        data[seed] = scalar_streams(rows[256:])
    cuts = np.quantile(np.concatenate([v[0] for v in data.values()]), [.25,.75], method="linear")
    small = {}
    for seed, streams in data.items():
        p = streams[0]
        estimates = {name: diagnose(x) for name, x in zip(OBSERVABLES, streams)}
        for name, d in estimates.items():
            ref = archived["mixing"][f"pilot164-L24-{seed}"][name]
            if (not np.allclose([d["tau"], *d["halves"]], [ref["tau_int"], *ref["half_estimates"]], rtol=1e-10, atol=1e-10)
                or d["window"] != ref["window"] or (d["halves_ok"] and d["length_ok"]) != ref["stable"]):
                raise AssertionError(f"Independent IAT disagrees for {seed}, {name}")
        occupancy = {}
        for side, visits in (("low", p <= cuts[0]), ("high", p >= cuts[1])):
            halves = np.array_split(visits, 2)
            if any(np.ptp(v.astype(int)) == 0 for v in halves):
                occupancy[side] = dict(status="CONSTANT_STREAM_OR_HALF", count=int(visits.sum()))
            else:
                occupancy[side] = diagnose(visits.astype(float))
        small[seed] = dict(diagnostics=estimates, strata=strata(p, cuts), occupancy=occupancy,
                           quarters=[dict(means=q.mean(axis=1).tolist(), **strata(q[0], cuts)) for q in np.split(streams,4,axis=1)],
                           correlation_matrix=np.corrcoef(streams).tolist(), journal_hash=inputs[seed])
    tau_max = max(d["tau"] for item in small.values() for d in item["diagnostics"].values())
    primary = {}
    durations = []
    for seed, cycle in zip(SEEDS, BUNDLED_PRIMARY if bundled else LATEST_PRIMARY):
        rows, journal_hash = load_history(root/"primary_run", seed, cycle, [8,48,48,48], 6.06239)
        durations.extend(r["seconds"] for r in rows)
        # The public summary can be reproduced from JSON even when full primary checkpoints are stored separately.
        primary[seed] = dict(cycles=cycle, saves=len(rows), start=rows[0]["start"], journal_hash=journal_hash,
                             last_source_hash=rows[-1]["source_sha256"])
        if not bundled:
            primary[seed]["verified_restart_hash"] = checkpoint(root/"primary_run",rows[-1])
    n = min(v["saves"] for v in primary.values())
    remaining = 4*(2048//8)-len(durations)
    quantiles = NormalDist().inv_cdf(0.975)+NormalDist().inv_cdf(.9)
    return dict(cadence=CADENCE, L24=dict(chains=small, provisional_cuts=cuts.tolist(), retained_per_chain=256,
                tau_max=tau_max, burn_required_cycles=math.ceil(20*tau_max*CADENCE),
                length_floor_if_tau_persists=math.ceil(50*tau_max)),
                L48=dict(chains=primary, common_saves=n, snapshots=sum(v["saves"] for v in primary.values()),
                common_after_half=n-n//2, remaining_blocks_to_initial_2048=remaining,
                median_timed_seconds_per_8=median(durations), serial_timed_hours_to_initial_2048=remaining*median(durations)/3600),
                planning_normal_approximation=dict(se_ceiling_H6=.0005/quantiles, se_ceiling_D4=.001/quantiles,
                                                   empirical_power=None),
                heldout_opened=False, field_D4_measured=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="extracted pilot164 directory")
    parser.add_argument("--bundled", action="store_true", help="use the earlier primary prefix in the 4096 ZIP, without requiring external primary checkpoints")
    parser.add_argument("--donor", type=Path, help="published Nt8_Ns24b606239.txt, descriptive control only")
    args = parser.parse_args()
    output = run(args.root, args.bundled)
    if args.donor:
        expected = "46c6c7a01b73fd8a0c4dea6cfbd0ace9e1f29b567a64099003f3471162c7c858"
        if hashlib.sha256(args.donor.read_bytes()).hexdigest() != expected:
            raise ValueError("Unexpected external control archive")
        data = np.loadtxt(args.donor)
        if data.shape != (1000, 2):
            raise ValueError("Unexpected external table")
        output["external_scalar_control"] = {
            "input_sha256": expected,
            "geometry": [8, 24, 24, 24],
            "beta": 6.06239,
            "units": "file rows; cadence and independent-chain histories not certified",
            "second_half": {name: diagnose(values) for name, values in zip(("polyakov_abs", "plaquette"), data[500:].T)}
        }
    print(json.dumps(output, ensure_ascii=False, indent=2, allow_nan=False))
