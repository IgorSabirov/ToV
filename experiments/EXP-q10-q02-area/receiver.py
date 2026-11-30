"""Instrument simulation. Its only input is the native endpoint stream on stdin."""
import argparse
from fractions import Fraction
import json
import sys


def matrix(entries):
    return [[complex(float(Fraction(real)), float(Fraction(imag))) for real, imag in row]
            for row in entries]


def name_key(name):
    return json.dumps(name, separators=(",", ":"))


def analyzer(event):
    """One reference copy stays at the mark; its partner traverses the links."""
    rows = event["rows"]
    mark = name_key(event["mark"])
    route = {}
    for i, row in enumerate(rows):
        source = name_key(rows[(i+1) % len(rows)]["name"])
        route[source] = (name_key(row["name"]), matrix(row["link"]))
    if len(route) != 3 or mark not in route:
        raise ValueError("Expected three distinct sites including the mark")
    reference = [row[0] for row in matrix(event["spinor"])]
    traveler = reference[:]
    current = mark
    arrivals = [current]
    for _ in rows:
        current, link = route[current]
        traveler = [sum(a*b for a, b in zip(row, traveler)) for row in link]
        arrivals.append(current)
    if current != mark or len(set(arrivals[:-1])) != 3:
        raise ValueError("Incomplete named round trip")
    a, b = reference
    c, d = traveler
    singlet = abs(a*d-b*c)**2 / 2
    triplet = abs(a*c)**2 + abs(b*d)**2 + abs(a*d+b*c)**2 / 2
    return dict(arrivals=[json.loads(n) for n in arrivals], singlet=singlet, triplet=triplet)


def trace_ray(position, momentum, curvature, steps):
    # Hamilton's equations for a transverse null ray, using s as its affine parameter.
    def rhs(y):
        x1, x2, p1, p2 = y
        return (p1, p2, -0.5*curvature*x1, -0.5*curvature*x2)
    step = 1.0 / steps
    y = (*position, *momentum)
    for _ in range(steps):
        k1 = rhs(y)
        k2 = rhs(tuple(a + 0.5*step*b for a, b in zip(y, k1)))
        k3 = rhs(tuple(a + 0.5*step*b for a, b in zip(y, k2)))
        k4 = rhs(tuple(a + step*b for a, b in zip(y, k3)))
        y = tuple(a + step*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4))
    return y[:2]


def snapshot(curvature, steps):
    front = [(-0.5,-0.5),(0.5,-0.5),(0.5,0.5),(-0.5,0.5)]
    back = [trace_ray(p, (0.0,0.0), curvature, steps) for p in front]
    return dict(front=front, back=back)


def instrument(events, steps):
    records=[]
    for event in events:
        signals = analyzer(event)
        channels = {mode:snapshot(curvature, steps) for mode, curvature in (
            ("singlet", signals["singlet"]), ("triplet", signals["triplet"]), ("off", 0.0))}
        records.append(dict(case=event["case"], frame=event["frame"], order=event["order"],
                            signals=signals, screens=channels))
    return records


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--steps", type=int, required=True)
    args=parser.parse_args()
    if args.steps <= 0:
        raise ValueError("Positive integration step count required")
    print(json.dumps(instrument(json.load(sys.stdin),args.steps)))
