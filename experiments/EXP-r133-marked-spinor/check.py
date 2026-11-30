"""Exact two-history experiment. Both profiles exhaust the same finite preparation."""
import argparse
from dataclasses import dataclass, replace
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path
import runpy

reference = runpy.run_path(str(Path(__file__).resolve().parents[1]
                               / "EXP-r130-crosscheck/r130_reference.py"))
left, right, join = (reference[key] for key in ("left", "right", "join"))


@dataclass(frozen=True)
class Gaussian:
    re: F = F(0)
    im: F = F(0)

    def __add__(self, other):
        return Gaussian(self.re + other.re, self.im + other.im)

    def __sub__(self, other):
        return Gaussian(self.re - other.re, self.im - other.im)

    def __mul__(self, other):
        return Gaussian(self.re * other.re - self.im * other.im,
                        self.re * other.im + self.im * other.re)

    def conj(self):
        return Gaussian(self.re, -self.im)

    def norm2(self):
        return self.re ** 2 + self.im ** 2

    def data(self):
        return [str(self.re), str(self.im)]


def mul(a, b):
    return tuple(tuple(sum((v * w for v, w in zip(row, col)), Gaussian())
                       for col in zip(*b)) for row in a)


def adj(a):
    return tuple(tuple(v.conj() for v in col) for col in zip(*a))


def su2(a, b, c, d, den=1):
    """(a I + i b X + i c Y + i d Z)/den in the Pauli convention."""
    def entry(u, v):
        return Gaussian(F(u, den), F(v, den))
    return ((entry(a, d), entry(c, b)), (entry(-c, b), entry(a, -d)))


identity = su2(1, 0, 0, 0)
minus_identity = su2(-1, 0, 0, 0)
e1 = ((Gaussian(F(1)),), (Gaussian(),))
x, y, z = su2(3, 4, 0, 0, 5), su2(3, 0, 0, 4, 5), su2(3, 0, 4, 0, 5)
h, contact_b = su2(4, 3, 0, 0, 5), su2(4, 0, 3, 0, 5)
initial = reference["named"]((1, 2, 12))
A, B, C = (name for name, label in initial)
J = join(A, B)


@dataclass(frozen=True)
class State:
    # Each ordered row contains the name, label and outgoing link.
    rows: tuple
    mark: tuple
    psi: tuple
    contact: tuple


def rotate(rows, name):
    pos = next(i for i, row in enumerate(rows) if row[0] == name)
    return rows[pos:] + rows[:pos]


def merge(state, defect=None):
    a, b, *rest = rotate(state.rows, A)
    assert (a[:2], b[:2], state.mark) == ((A, 1), (B, 2), B)
    u = a[2]
    if defect == "omit":
        u = identity
    elif defect == "sign":
        u = mul(minus_identity, u)
    rows = ((J, 3, mul(a[2], b[2])), *rest)
    return State(rows, J, mul(u, state.psi), mul(u, state.contact))


def split(state, first):
    c, *rest = rotate(state.rows, C)
    assert c[:2] == (C, 12) and state.mark != C
    rows = ((left(C), 8, first), (right(C), 4, mul(adj(first), c[2])), *rest)
    return replace(state, rows=rows)


def finish(state):
    named = tuple((u, label) for u, label, link in state.rows)
    shifted = reference["transport"](named, 2)
    links = tuple((u, label, old[2]) for (u, label), old in zip(shifted, state.rows))
    mark = dict(zip((row[0] for row in state.rows), (row[0] for row in shifted)))[state.mark]
    return replace(state, rows=rotate(links, mark), mark=mark)


def history(start, first, order, defect=None):
    state = start
    for action in order:
        state = merge(state, defect) if action == "M" else split(state, first)
    state = replace(state, rows=rotate(state.rows, state.mark))
    return state, finish(state)


def readings(state, q, eta):
    return mul(state.psi, adj(state.psi)), mul(adj(q), mul(state.contact, eta))[0][0]


def projector_distance(p, r):
    # For two normalized qubit projectors the difference is traceless Hermitian.
    # Its spectral norm squared equals half its Frobenius norm squared.
    delta2 = sum((a - b).norm2() for s, t in zip(p, r) for a, b in zip(s, t)) / 2
    n, d = isqrt(delta2.numerator), isqrt(delta2.denominator)
    assert n*n == delta2.numerator and d*d == delta2.denominator
    return F(n, d)


def refine_control():
    # After S, AB and L(C)R(C) have disjoint endpoints. Split both interiors.
    links = {"AB": (x,), "BL": (y,), "LR": (h,), "RA": (mul(adj(h), z),)}
    def refine(order):
        state = dict(links)
        for edge, first in order:
            old, = state[edge]
            state[edge] = (first, mul(adj(first), old))
        return state
    order = [("AB", z), ("LR", y)]
    a, b = refine(order), refine(order[::-1])
    back = {edge: mul(*v) if len(v) == 2 else v[0] for edge, v in a.items()}
    return a == b and all(back[k] == links[k][0] for k in links) and mul(back["AB"], e1) == mul(x, e1)


def matrix_data(m):
    return [[g.data() for g in row] for row in m]


def run():
    ka, kb, kc, kr, kp = y, z, x, h, contact_b
    def changed(left_frame, link, right_frame):
        return mul(left_frame, mul(link, adj(right_frame)))
    raw = State(tuple((*row, link) for row, link in zip(initial, (x, y, z))), B, e1, contact_b)
    new_links = (changed(ka, x, kb), changed(kb, y, kc), changed(kc, z, ka))
    gauged = State(tuple((*row, link) for row, link in zip(initial, new_links)),
                   B, mul(kb, e1), changed(kb, contact_b, kp))
    hp = changed(kc, h, kr)
    expected = reference["forward"](initial, (1, -1))
    before, after = {}, {}
    frames_ok, rotations_ok, names_ok = True, True, True
    inherited = (ka, kc, kr)
    for order in ("MS", "SM"):
        before[order], after[order] = history(raw, h, order)
        base = after[order]
        for name, _ in initial:
            rotated = replace(raw, rows=rotate(raw.rows, name))
            rotations_ok &= history(rotated, h, order) == (before[order], base)
        rows = tuple(row[:2] for row in base.rows)
        names_ok &= reference["equal"](rows, expected) and base.mark == join(right(J), left(left(C)))
        _, moved = history(gauged, hp, order)
        p, m = readings(base, e1, e1)
        pp, mp = readings(moved, mul(ka, e1), mul(kp, e1))
        frames_ok &= (moved.mark == base.mark and tuple(row[:2] for row in moved.rows) == rows
                      and pp == changed(ka, p, ka) and mp == m
                      and moved.psi == mul(ka, base.psi)
                      and moved.contact == changed(ka, base.contact, kp))
        for i, row in enumerate(moved.rows):
            frames_ok &= row[2] == changed(inherited[i], base.rows[i][2], inherited[(i+1) % 3])

    p1, m1 = readings(after["MS"], e1, e1)
    p2, m2 = readings(after["SM"], e1, e1)
    distance = projector_distance(p1, p2)
    negatives = {}
    for defect in ("omit", "sign"):
        _, bad = history(raw, h, "SM", defect)
        p_bad, m_bad = readings(bad, e1, e1)
        negatives[defect] = (projector_distance(p1, p_bad), m_bad, bad.rows == after["SM"].rows)
    k = su2(0, 1, 0, 0)
    local = [mul(adj(e1), state)[0][0].norm2()
             for state in (e1, mul(k, e1), mul(k, mul(adj(k), e1)))]
    checks = {
        "unitary_inputs": all(mul(adj(g), g) == identity for g in (x, y, z, h, contact_b)),
        "normalized_at_both_ends": all(mul(adj(s.psi), s.psi) == ((Gaussian(F(1)),),) for s in after.values()),
        "noncommuting_links": mul(x, y) != mul(y, x),
        "named_archival_step": names_ok,
        "all_cyclic_starts": rotations_ok,
        "common_decorated_end_before_and_after_Q": before["MS"] == before["SM"] and after["MS"] == after["SM"],
        "exact_projector_norm_zero": distance == 0,
        "exact_contact_agreement_and_two_quadratures": m1 == m2 and m1.re != 0 and m1.im != 0,
        "local_frames_including_probes": frames_ok,
        "disjoint_refinements": refine_control(),
        "fixed_coordinates_then_rotated": local == [1, 0, 1],
        "omitted_transport_detected": negatives["omit"][0] > 0 and negatives["omit"][1] != m1 and negatives["omit"][2],
        "relative_sign_detected_only_by_contact": negatives["sign"] == (0, Gaussian() - m1, True)
    }
    histories = {}
    for order, s in after.items():
        p, m = readings(s, e1, e1)
        histories[order] = {
            "pre_Q_names_and_labels": [row[:2] for row in before[order].rows],
            "final_name_label_link": [(n, l, matrix_data(g)) for n, l, g in s.rows],
            "mark": s.mark, "psi": matrix_data(s.psi), "projector": matrix_data(p),
            "contact_block": matrix_data(s.contact), "m": m.data(),
        }
    return {
        "assertions": checks, "encoding": "Each complex entry is [Re, Im] in rational strings; atom indices 0,1,2 denote A,B,C.",
        "histories": histories, "projector_operator_norm": str(distance), "delta_m_MS_minus_SM": (m1-m2).data(),
        "fixed_frame_control": list(map(str, local)),
        "defective_SM_against_intact_MS": {k: {"projector_distance": str(v[0]), "m_SM": v[1].data(),
                                                "same_graph": v[2]} for k, v in negatives.items()}
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), default="fast")
    parser.parse_args()
    result = run()
    print(json.dumps(result, ensure_ascii=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
