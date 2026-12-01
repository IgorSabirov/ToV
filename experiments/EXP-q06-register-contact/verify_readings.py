"""Independent arithmetic check of every exported column and probability."""
import argparse
import csv
from itertools import product
from pathlib import Path


def verify(folder):
    phase_triples = list(product((1, 1j, -1, -1j), repeat=3))
    phases = {f"q{i:02}": values for i, values in enumerate(phase_triples)}
    phases["off_grid"] = ((3+4j)/5, (5+12j)/13, (-8+15j)/17)
    preps = {"00": None, "10": 1, "01": 19, "11": 1}
    kets = {"chi": (1,-1j,-1,1j), "uniform": (1,1,1,1),
            "conjugate": (1,1j,-1,-1j), "s0": (1,0,0,0)}

    with (folder/"basis.csv").open() as file:
        wanted = set(product(preps, range(1,23), (0,1), range(4)))
        for row in csv.DictReader(file):
            prep, t, connected, j = (row["prep"], int(row["step"]), int(row["contact"]), int(row["initial_ket"]))
            wanted.remove((prep, t, connected, j))
            trigger = preps[prep]
            earlier = int(connected and trigger is not None and trigger < t)
            advance = int(connected and trigger == t)
            before = (j+t-1+earlier) % 4
            assert int(row["before_ket"]) == before
            assert int(row["edge_at_input"]) == int(trigger == t)
            assert int(row["after_ket"]) == (before+1+advance) % 4
        assert not wanted

    worst, count = 0., 0
    for t in (18,19,22):
        wanted = set(product(phases, (0,1), kets))
        with (folder/f"C8-F{t}.csv").open() as file:
            for row in csv.DictReader(file):
                case, on, ket = row["case"], int(row["contact"]), row["ket"]
                wanted.remove((case, on, ket))
                g, p, q = phases[case]
                coeff = kets[ket]
                norm2 = sum(abs(z)**2 for z in coeff)
                for prep, trigger in preps.items():
                    d = int(on and trigger is not None and trigger <= t)
                    overlap = sum(coeff[j].conjugate()*coeff[(j-d) % 4] for j in range(4)) / norm2
                    x, y = map(int, prep)
                    amplitude = g * p**x * q**y * overlap
                    for col, component in (("_P0", amplitude.real), ("_Ppi2", amplitude.imag)):
                        worst = max(worst, abs(float(row[prep+col])-(1+component)/2))
                        count += 1
        assert not wanted
    assert count == 12480 and worst < 1e-11
    print(f"704 named basis transitions, {count} probabilities, maximum CSV error {worst:.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    verify(parser.parse_args().directory)
