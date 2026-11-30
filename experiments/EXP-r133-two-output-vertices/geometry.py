"""Independent two-output code and named admission, with no matrix arithmetic."""
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import runpy

ref = runpy.run_path(str(Path(__file__).resolve().parents[1] / "EXP-r130-crosscheck/r130_reference.py"))
left, right, join = (ref[key] for key in ("left", "right", "join"))
A, B, C = (u for u, _ in ref["named"]((1, 2, 12)))
EPS = (1, -1)
MERGES = {(1, 2): 3, (8, 4): 12}
SPLITS = {parent: children for children, parent in MERGES.items()}


def rotate(rows, name):
    i = next(i for i, row in enumerate(rows) if row[0] == name)
    return rows[i:] + rows[:i]


def children(rows, index, labels):
    u = rows[index][0]
    return rows[:index] + ((left(u), labels[0]), (right(u), labels[1])) + rows[index+1:]


def rotations(rows):
    return (rows[i:] + rows[:i] for i in range(len(rows)))


@dataclass(frozen=True)
class Trace:
    graph: tuple
    initial_mark: tuple
    between: tuple
    between_mark: tuple
    final: tuple
    mark: tuple
    consumed_on_right: bool


def follow(graph, name):
    """Follow a right-hand payload through an actual I then Q, independently of the code."""
    view = rotate(graph, name)
    prev, last_label = view[-1]
    swallowed = (last_label, view[0][1]) in MERGES
    between_mark = join(prev, name) if swallowed else name
    between = ref["interact"](graph, EPS)
    shifted = ref["transport"](between, 2)
    i = next(i for i, row in enumerate(between) if row[0] == between_mark)
    return Trace(graph, name, between, between_mark, shifted, shifted[i][0], swallowed)


@dataclass(frozen=True)
class Encoded:
    graph: tuple
    previous: tuple
    first: tuple
    middle: tuple
    mark: tuple


def encode_output(graph, mark, tag):
    """Read only the two adjacent coarse output rows. No inverse or fine F here."""
    p = rotate(graph, mark)[-1][0]
    rows = rotate(graph, p)
    (p, d), (q, e) = rows[:2]
    assert q == mark and p != q
    payload = (d & 5) | (e & 10)
    first = join(left(p), left(right(p)))
    middle = join(right(right(p)), left(left(q)))
    last = join(right(left(q)), right(q))
    labels = ((d & 10) | (tag & 5), (tag & 10) | (payload & 5), (payload & 10) | (e & 5))
    fine = tuple(zip((first, middle, last), labels)) + rows[2:]
    return Encoded(fine, p, first, middle, last)


def admission(pair, spectator, tag):
    g = ref["named"]((*pair, spectator))
    fine = children(g, 1, (tag, pair[1]))
    coarse_trace = follow(g, B)
    actual = follow(fine, right(B))
    target = encode_output(coarse_trace.final, coarse_trace.mark, tag)
    graph_ok = ref["equal"](actual.final, target.graph)
    reverse_ok = ref["equal"](ref["backward"](target.graph, EPS), fine)
    if graph_ok != reverse_ok:
        raise ValueError("Forward and reverse named comparisons disagree")
    views_ok = all(encode_output((tr := follow(rot, B)).final, tr.mark, tag) == target for rot in rotations(g))
    for rot in rotations(fine):
        tr = follow(rot, right(B))
        views_ok &= ref["equal"](tr.final, actual.final) and tr.mark == actual.mark
    if not views_ok:
        raise ValueError("Admission depends on the start of a cyclic list")
    mark_ok = (coarse_trace.consumed_on_right and actual.consumed_on_right
               and all(name != tr.initial_mark for tr in (coarse_trace, actual) for name, _ in tr.between)
               and actual.mark == target.mark and rotate(actual.final, actual.mark)[-1][0] == target.middle)
    return graph_ok, mark_ok, coarse_trace, actual, target


def one_vertex_control():
    g = ref["named"]((1, 2, 12))
    variants = tuple(product(range(16), repeat=2))
    inputs = [children(g, i, labels) for i in (0, 1) for labels in variants]
    input_keys = {ref["canonical"](s) for s in inputs}
    result = {}
    for name, forward, inverse in (("I", ref["interact"], ref["interact"]),
                                   ("F", ref["forward"], ref["backward"])):
        coarse = forward(g, EPS)
        targets = [children(coarse, i, labels) for i in range(len(coarse)) for labels in variants]
        keys = {ref["canonical"](s) for s in targets}
        forward_count = sum(ref["canonical"](forward(s, EPS)) in keys for s in inputs)
        backward_count = sum(ref["canonical"](inverse(s, EPS)) in input_keys for s in targets)
        result[name] = dict(inputs=len(input_keys), targets=len(keys), forward=forward_count, backward=backward_count)
    return result
