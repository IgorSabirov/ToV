"""Stationary round trips from local lattice propagation, a second meter."""
import argparse
import json
from pathlib import Path
from math import dist, prod
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent / "donor"))
from apparatus import Exchange, DETENTS, decode
from shell_geometry import HUB, vertices

ON = (True,) * 4


def integer_latch(offset, window):
    # K_n(m)=4^(-n) binom(2n,n+m). Compare product K_(n+1) / product K_n to 1.
    for n in range(max(map(abs, offset)), window):
        base = (n + 1) * (2*n + 1)
        denom = prod(2 * ((n + 1)**2 - m**2) for m in offset)
        if base**len(offset) < denom:
            return n + 1
    raise ValueError("No positive peak in the measurement window")


def shots(medium, start, end, axes):
    raw = []
    returns = []
    for offset, (a, b) in enumerate(((start, end), (end, start))):
        outgoing = medium.send(a, b, axes)
        back = medium.send(b, a, axes)
        if outgoing is None or back is None:
            raw.append(None)
            returns.append(None)
        else:
            # Independent clock origins at the two transmitters cancel in the readout.
            zero = (offset + 1) * 137
            if all(axes):
                scaled = tuple(medium.refinement * (x-y) for x,y in zip(a, b, strict=True))
                assert outgoing == back == integer_latch(scaled, medium.window)
            raw.append([zero, zero + outgoing + back])
            returns.append(outgoing + back)
    return raw, returns


def run():
    results = []
    for refinement in (1, 2, 4):
        medium = Exchange(refinement)
        rod_end = tuple(x + 14 * (i == 0) for i, x in enumerate(HUB))
        _, rod = shots(medium, HUB, rod_end, ON)
        assert rod[0] == rod[1] and medium.mass_error < 1e-12
        rows = []
        for yz in DETENTS:
            tip = vertices(yz)["Z"]
            clocks, times = shots(medium, HUB, tip, ON)
            disconnected, _ = shots(medium, HUB, tip, (True, True, True, False))
            assert times[0] == times[1] and disconnected == [None, None]
            measured = decode({"clocks":{"HZ":clocks}}, rod[0])["HZ"]
            truth = dist(HUB, tip)  # Comparison after decoding; independent of forward trace and latch.
            rows.append(dict(detent=yz, clocks=clocks, roundtrip=times[0], distance=measured,
                             analytic_distance=truth, relative_error=(measured / truth - 1),
                             blocked_fourth_axis=disconnected))
        times = [r["roundtrip"] for r in rows]
        assert times[0] == times[3] > times[1] == times[2]
        results.append(dict(refinement=refinement, rod_roundtrip=rod[0], phases=rows,
                            propagation_mass_error=medium.mass_error))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    rows = run()
    args.dest.write_text(json.dumps(rows, indent=2, ensure_ascii=False) + "\n")
    for row in rows:
        print(row["refinement"], row["rod_roundtrip"],
              [(p["roundtrip"], round(p["distance"], 7)) for p in row["phases"][:2]])
