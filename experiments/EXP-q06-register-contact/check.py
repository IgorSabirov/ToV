"""Quadratures on full graph/register states; verify separately from the event-count forecast."""
import argparse
import csv
import hashlib
import io
import json
import sys
from pathlib import Path

import contact

sys.path.insert(0, str(contact.EXPERIMENTS / "EXP-q06-calibrated-exchange"))
import calibrate as meter

KETS = {
    "chi": (0.5, -0.5j, -0.5, 0.5j),
    "uniform": (0.5, 0.5, 0.5, 0.5),
    "conjugate": (0.5, 0.5j, -0.5, -0.5j),
    "s0": (1, 0, 0, 0),
}
EIGENVALUES = {"chi": 1j, "uniform": 1, "conjugate": -1j, "s0": 0}
FIRST_EDGE = {"00": None, "10": 1, "01": 19, "11": 1}
TOL = 1e-11


def quadratures(ref, probe, ket, offset):
    assert len(set(ref)) == len(set(probe)) == len(ket)
    out = []
    for plate in (1, -1j):
        amplitudes = dict(zip(ref, (a/2 for a in ket)))
        for state, a in zip(probe, ket):
            amplitudes[state] = amplitudes.get(state, 0j) + a*plate*offset/2
        out.append(sum(abs(a)**2 for a in amplitudes.values()))
    return out


def serialize(header, rows):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return stream.getvalue()


def readout(frames, t):
    raw = []
    unit = {}
    max_error = 0.
    settings = 0
    for case, (g, p, q) in meter.cases():
        settings += 1
        for connected in (False, True):
            for label, ket in KETS.items():
                values, probabilities = {}, {}
                for prep in contact.PREPS:
                    x, y = map(int, prep)
                    phase = g * p**x * q**y
                    probabilities[prep] = quadratures(frames[prep,t,False], frames[prep,t,connected], ket, phase)
                    values[prep] = meter.amplitude(probabilities[prep])
                    hit = connected and FIRST_EDGE[prep] is not None and t >= FIRST_EDGE[prep]
                    target = phase * (EIGENVALUES[label] if hit else 1)
                    max_error = max(max_error, abs(values[prep] - target))
                denom = values["10"] * values["01"]
                if label == "s0" and connected:
                    assert abs(denom) < TOL
                    ratio = None
                else:
                    assert abs(denom) > 1-TOL
                    z = values["11"]*values["00"]/denom
                    target_k = EIGENVALUES[label].conjugate() if connected and t >= 19 else 1
                    max_error = max(max_error, abs(z-target_k))
                    ratio = meter.encode(z)
                if case == "q00":
                    unit.setdefault("attached" if connected else "free", {})[label] = dict(
                        K=ratio, P={s:[round(v, 14) for v in pair] for s,pair in probabilities.items()})
                raw.append([case, int(connected), label, *(format(v, ".12g") for s in contact.PREPS for v in probabilities[s])])
    assert settings == 65 and max_error < TOL
    header = ["case","contact","ket",*(s+suffix for s in contact.PREPS for suffix in ("_P0","_Ppi2"))]
    return unit, serialize(header, raw), max_error, len(raw)*8


def run():
    orbit = contact.cycle()
    tracks = contact.host_tracks()
    frames, basis = contact.frames(tracks, orbit)
    inserted, grafts = contact.inserted_contacts(tracks, orbit)
    raw = {
        "basis.csv": serialize(["prep","step","contact","initial_ket","before_ket","after_ket","edge_at_input"], basis),
        "insertions.csv": serialize(["prep","step","input_cut","start","ket","free_match","target_match","mixed_names"], grafts),
    }
    units, worst, count = {}, 0., 0
    for t in contact.READS:
        units[t], raw[f"C8-F{t}.csv"], err, n = readout(frames, t)
        worst, count = max(worst, err), count+n
    packet = dict(producer="Q-06", recipient="Q10", interface="IF-Q06-Q10-FOCK",
                  native_separate_relative_shift=0, native_one_step_insertions=inserted,
                  attached_cell_definition="Extension. At the unique b2 an oriented 9,4 advances the internal C2 once before the free advance. No scalar phase in either branch.",
                  carrier_orbit=[[(contact.trigger.echo.name_text(u),w) for u,w in s] for s in orbit],
                  K_definition="A11*A00/(A10*A01); null if unresolved",
                  readouts_unit_plates=units, settings=65, probabilities=count, max_error=worst,
                  raw_sha256={k:hashlib.sha256(v.encode()).hexdigest() for k,v in raw.items()},
                  bare_R130_other_encodings=None, physical_contact=None, physical_probabilities=None)
    assertions = dict(period_four=len(orbit)==4, named_basis=len(basis)==704,
                      exhaustive_selected_cuts=all(r["trials"]==8*(r["host_length"]-1) for r in inserted.values()),
                      all_quadratures=worst<TOL and count==12480)
    return dict(outputs={"q06_register_contact":packet}, assertions=assertions), raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=["fast","deep"], default="fast")
    parser.add_argument("--raw-dir", type=Path)
    args = parser.parse_args()
    report, raw = run()
    if args.raw_dir is not None:
        args.raw_dir.mkdir(parents=True, exist_ok=True)
        for name, data in raw.items():
            (args.raw_dir/name).write_bytes(data.encode())
    print(json.dumps(report, ensure_ascii=False))
