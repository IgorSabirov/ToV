"""Freeze eta-prime decay tags, then read the recoil and remaining photon modes."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from math import acos, degrees, dist, hypot, isfinite, sqrt
from os import link
from pathlib import Path
from tempfile import NamedTemporaryFile

ETA, ETAPRIME, PION = 547.862, 957.78, 139.57039  # MeV, c = 1
H = ETAPRIME / sqrt(15)
PORTS = ("2-3", "4-5")
VERSION = "eta-double-tag-v1"


def keys(record, expected):
    if not isinstance(record, dict) or set(record) != set(expected.split()):
        raise ValueError(f"expected fields: {expected}")


def number(value):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError("expected a finite number")
    return value


def vector(value, size):
    if not isinstance(value, list) or len(value) != size:
        raise ValueError(f"expected a vector of length {size}")
    return tuple(number(v) for v in value)


def indexed(rows, key):
    if not isinstance(rows, list):
        raise ValueError("expected a list")
    result = {}
    for row in rows:
        name = row[key]
        if not isinstance(name, str) or not name.strip() or name in result:
            raise ValueError(f"empty or duplicate {key}")
        result[name] = row
    return result


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON field: {key}")
        result[key] = value
    return result


def read_file(path):
    data = path.read_bytes()
    return json.loads(data, object_pairs_hook=unique_keys), sha256(data).hexdigest()


def sum4(*vectors):
    return tuple(sum(component) for component in zip(*vectors, strict=True))


def mass(p):
    return sqrt(max(0, p[0]**2 - sum(v*v for v in p[1:])))


def prepare(event, cuts):
    """Build lists compatible with each independently measured input vertex."""
    keys(event, "trial_id mask vertices tracks clusters")
    if type(event["mask"]) is not int or event["mask"] not in (3, 5):
        raise ValueError("expected prepared mask 3 or 5 on both seams")
    keys(event["vertices"], "2-3 4-5")
    tracks = indexed(event["tracks"], "id")
    clusters = indexed(event["clusters"], "id")
    if tracks.keys() & clusters.keys():
        raise ValueError("track and cluster ids must be disjoint")
    ports = {}
    for port in PORTS:
        ct, *v = vector(event["vertices"][port], 4)
        pions, photons = {}, {}
        for name, row in tracks.items():
            keys(row, "id charge origin p")
            if type(row["charge"]) is not int or row["charge"] not in (-1, 1):
                raise ValueError("invalid pion charge")
            t, *x = vector(row["origin"], 4)
            momentum = vector(row["p"], 3)
            if abs(ct-t) <= cuts["track_ct_mm"] and dist(x, v) <= cuts["track_vertex_mm"]:
                pions[name] = (row["charge"], (hypot(PION, *momentum), *momentum))
        for name, row in clusters.items():
            keys(row, "id hit energy")
            t, *x = vector(row["hit"], 4)
            e = number(row["energy"])
            if e <= 0:
                raise ValueError("cluster energy must be positive")
            length = dist(x, v)
            if length > 0 and t > ct and abs(t-ct-length) <= cuts["photon_ct_mm"]:
                photons[name] = (e, *(e*(a-b)/length for a, b in zip(x, v)))
        ports[port] = (pions, photons)
    return ports


def decay_candidates(pions, photons, eta_window):
    eta_pairs = []
    for g1, g2 in combinations(sorted(photons), 2):
        eta = sum4(photons[g1], photons[g2])
        if abs(mass(eta) - ETA) <= eta_window:
            eta_pairs.append((g1, g2, eta))
    candidates = []
    for plus in sorted(k for k in pions if pions[k][0] == 1):
        for minus in sorted(k for k in pions if pions[k][0] == -1):
            pair = sum4(pions[plus][1], pions[minus][1])
            for g1, g2, eta in eta_pairs:
                if abs(mass(sum4(pair, eta)) - ETAPRIME) <= 5:
                    candidates.append((plus, minus, g1, g2))
    return candidates


def assign_tags(left, right):
    unique = None
    for a, b in product(left, right):
        if set(a).isdisjoint(b):
            if unique is not None:
                return {"status": "ambiguous_tags"}
            unique = dict(zip(PORTS, (list(a), list(b))))
    if unique is None:
        return {"status": "no_disjoint_double_tag"}
    return {"status": "double_tag", "daughters": unique}


def freeze(run, raw_hash):
    keys(run, "origin calibration events")
    if run["origin"] not in ("synthetic_control", "detector"):
        raise ValueError("unknown sample origin")
    cuts = run["calibration"]
    keys(cuts, "id track_ct_mm track_vertex_mm photon_ct_mm eta_window_MeV")
    if not isinstance(cuts["id"], str) or not cuts["id"].strip():
        raise ValueError("missing calibration identity")
    if any(number(v) <= 0 for k, v in cuts.items() if k != "id"):
        raise ValueError("calibrated windows must be positive")
    tags = {}
    for tid, row in indexed(run["events"], "trial_id").items():
        ports = prepare(row, cuts)
        candidates = [decay_candidates(*ports[p], cuts["eta_window_MeV"]) for p in PORTS]
        tags[tid] = assign_tags(*candidates)
    return {"version": VERSION, "raw_sha256": raw_hash, "origin": run["origin"],
            "calibration_id": cuts["id"], "trials": tags}


def read_modes(run, tags, auxiliary):
    keys(auxiliary, "origin events")
    if auxiliary["origin"] != run["origin"]:
        raise ValueError("sample origins disagree")
    aux = indexed(auxiliary["events"], "trial_id")
    raw = indexed(run["events"], "trial_id")
    if aux.keys() - raw.keys():
        raise ValueError("unmatched readout trial")
    for tid, row in aux.items():
        keys(row, "trial_id pol")
        pol = row["pol"]
        if not isinstance(pol, dict) or pol.keys() - indexed(raw[tid]["clusters"], "id").keys():
            raise ValueError("unmatched polarimeter cluster")
        if any(v not in ("y", "z", "other", "unknown") for v in pol.values()):
            raise ValueError("invalid calibrated polarization readout")

    results = {}
    for tid, tag in tags["trials"].items():
        result = {"tag_status": tag["status"], "mask": raw[tid]["mask"]}
        results[tid] = result
        if tag["status"] != "double_tag":
            continue
        ports = prepare(raw[tid], run["calibration"])
        used = set()
        result["recoil"] = {}
        for port, (plus, minus, g1, g2) in tag["daughters"].items():
            pions, photons = ports[port]
            p = sum4(pions[plus][1], pions[minus][1], photons[g1], photons[g2])
            result["recoil"][port] = {
                "p4_over_h": [x/H for x in p],
                "in_registered_window": abs(p[0]/H-4) <= 0.05 and abs(p[1]/H-1) <= 0.05,
            }
            used.update((plus, minus, g1, g2))
        result["extra_tracks"] = sorted(indexed(raw[tid]["tracks"], "id").keys() - used)
        remaining = sorted(indexed(raw[tid]["clusters"], "id").keys() - used)
        result["remaining_clusters"] = remaining
        if len(remaining) != 2:
            result["photon_status"] = "missing" if len(remaining) < 2 else "extra"
            continue
        matches = [(a, b) for a, b in (remaining, remaining[::-1])
                   if a in ports[PORTS[0]][1] and b in ports[PORTS[1]][1]]
        if len(matches) != 1:
            result["photon_status"] = "ambiguous" if matches else "unassigned"
            continue
        result["photon_status"] = "assigned"
        result["photons"] = {}
        for port, name in zip(PORTS, matches[0]):
            e, px, py, pz = ports[port][1][name]
            norm = hypot(px, py, pz)
            direction = [x/norm for x in (px, py, pz)]
            mode = {"id": name, "energy_over_h": e/H, "direction": direction,
                    "polarization": aux.get(tid, {}).get("pol", {}).get(name, "unknown")}
            sign = 1 if raw[tid]["mask"] == 5 else -1
            angle = degrees(acos(max(-1., min(1., sign*direction[0]))))
            mode["angle_to_prediction_deg"] = angle
            mode["within_one_degree"] = angle <= 1
            if mode["polarization"] != "unknown":
                mode["matches_y"] = mode["polarization"] == "y"
            result["photons"][port] = mode
    return {"version": VERSION, "origin": run["origin"], "trials": results,
            "tag_counts": dict(Counter(t["status"] for t in tags["trials"].values()))}


def save_new(path, obj):
    data = (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False)+"\n").encode()
    tmp = NamedTemporaryFile(dir=path.parent, delete=False)
    try:
        with tmp:
            tmp.write(data)
        link(tmp.name, path)  # Publish a complete new file, never overwrite a prior seal.
    finally:
        Path(tmp.name).unlink(missing_ok=True)
    return sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    tag = sub.add_parser("tag")
    tag.add_argument("raw", type=Path)
    tag.add_argument("manifest", type=Path)
    read = sub.add_parser("readout")
    for arg in ("raw", "manifest", "auxiliary", "report"):
        read.add_argument(arg, type=Path)
    read.add_argument("--tag-sha256", required=True)
    args = parser.parse_args()
    run, raw_hash = read_file(args.raw)
    expected = freeze(run, raw_hash)
    if args.action == "tag":
        print(save_new(args.manifest, expected))
        return
    manifest, tag_hash = read_file(args.manifest)
    if tag_hash != args.tag_sha256 or manifest != expected:
        parser.error("tag manifest or underlying reconstruction changed")
    auxiliary, aux_hash = read_file(args.auxiliary)
    report = read_modes(run, manifest, auxiliary)
    report["tag_sha256"] = tag_hash
    report["auxiliary_sha256"] = aux_hash
    print(save_new(args.report, report))


if __name__ == "__main__":
    main()
