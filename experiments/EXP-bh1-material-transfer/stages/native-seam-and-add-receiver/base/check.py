"""BH1 fixed-address input on named rings. Python 3.11+, no network dependencies."""
import ast
import hashlib
import json
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE / "donor"))
import r130 as r
from memory import Receiver

BLOBS = {"r130": "f60f2f07bdedaac5ecd8557bb4b85b08d9d7b951",
         "q03": "9a5f7dc9babef141402d27ff2f211119ab9fc484",
         "register": "69e0cf865aaaf1dbf9bf5ba21bc47e467c9b2c0a",
         "add3": "4074f734e803268c7e7fed76e0da39fc86966f82",
         "phase": "df5b2dae88a660c3fe87af9c8e41d3ca1ca5dfec"}
for key, blob in BLOBS.items():
    data = (BASE / "donor" / (key + ".py")).read_bytes()
    assert hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest() == blob


def source_functions(file, names, env):
    nodes = ast.parse((BASE / "donor" / (file + ".py")).read_text()).body
    parts = []
    for node in nodes:
        if isinstance(node, ast.FunctionDef) and node.name in names:
            parts.append(node)
        if file == "add3":
            if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") in ("DR", "DL"):
                parts.append(node)
            elif isinstance(node, ast.For) and getattr(node.target, "id", "") == "z":
                parts.append(node)
    exec(compile(ast.Module(body=parts, type_ignores=[]), file, "exec"), env)
    return env


reg = source_functions("register", {"direction_swap", "cross_swap", "flip_from_neighbour"},
                       {"MAT": 1, "OUT": 8, "BACK": 4})
collision = source_functions("add3", {"mirror", "collision"}, {})["collision"]
hosts = source_functions("q03", {"coordinate", "anchor", "hosts"},
                         {"cache": cache, "HALF": Fraction(1, 2)})["hosts"]
LOCAL = "RQTQRTR"
RING = "QXTWDDTWQ"
OPS = {"R": r.r2, "T": reg["direction_swap"], "W": reg["cross_swap"],
       "X": reg["flip_from_neighbour"]}


def encode(ring, program, inverse=False):
    for op in reversed(program) if inverse else program:
        if op == "Q":
            ring = r.transport(ring, 2, inverse)
        elif op == "D":
            values = collision(r.word(ring), inverse)
            ring = tuple((u, new) for (u, _), new in zip(ring, values, strict=True))
        else:
            ring = OPS[op](ring)
    return ring


def set_word(ring, site, value):
    return tuple((u, value if u == site else w) for u, w in ring)


class Readout(Receiver):
    """Record the physical incoming bit before the unmodified transport of the donor."""
    def advance(self):
        self.inlet = self.cells[0].incoming
        return super().advance()


def pred(ring, name):
    nodes = [u for u, _ in ring]
    return nodes[nodes.index(name) - 1]


def seam(a, b):
    return r.join(r.right(a), r.left(b))


def input_cycle(ring, host, box, program, connected=True):
    middle = encode(ring, program)
    at_host = dict(middle)[host]
    out, _, spill = box.step(at_host if connected else 0)
    assert not spill
    if connected:
        middle = set_word(middle, host, out)
    return encode(middle, program, inverse=True), at_host


def seed_shot(labels, rotation):
    seed = tuple((("atom", i), w) for i, w in zip(labels, (1, 2, 12), strict=True))
    return seed[rotation:] + seed[:rotation]


def shot(program, mode="on", labels=(0,1,2), rotation=0):
    ring = seed_shot(labels, rotation)
    box = Readout()
    rows = []
    for t in (1,2):
        half = r.interact(ring, (1,-1))
        host, = hosts(half, ((labels[2], Fraction(7,8)),))
        tag, = [u for u, value in half if value & 4]
        longitudinal, = [u for u, value in half if value & 8]
        k = seam(longitudinal, tag)
        if t == 2 and mode == "source_off":
            half = set_word(half, tag, dict(half)[tag] & ~4)
        if t == 2 and mode == "reader_off":
            half = set_word(half, host, dict(half)[host] & ~2)
        restored, at_host = input_cycle(half, host, box, program, mode != "inlet_off")
        if t == 1:
            assert r.equal(restored, half) and not box.inlet
        expected = set_word(half, tag, dict(half)[tag] & ~4) if box.inlet else half
        assert r.equal(restored, expected)
        ring = r.transport(restored, 2)
        val = dict(ring)[k]
        rows.append({"host_before": dict(half)[host], "host_while_read": at_host,
                     "O0": box.inlet, "O1": box.cells[1].incoming,
                     "a2_K": int(bool(val & 4)), "b2_K": int(bool(val & 8))})
    tail = []
    for _ in range(5):
        _, _, spill = box.step(0)
        assert not spill
        tail.append([(i, slot) for i, c in enumerate(box.cells)
                     for slot in ("incoming","stored") if getattr(c, slot)])
    assert tail == ([[(2,"incoming")],[(3,"incoming")],[(4,"incoming")],
                     [(5,"incoming")],[(5,"stored")]] if rows[-1]["O0"] else [[]]*5)
    return rows, tail


def source_difference(program):
    full = r.named((8,4,3))
    blank = r.named((8,0,3))
    L,S,M = [u for u, _ in full]
    names = {L:"L",S:"S",M:"M",seam(L,S):"J(L,S)",seam(S,M):"J(S,M)",seam(M,L):"J(M,L)"}
    path = []
    for op in program:
        full, blank = encode(full, op), encode(blank, op)
        delta = [(u,w ^ dict(blank)[u]) for u,w in full if w != dict(blank)[u]]
        assert len(delta) == 1 and delta[0][1].bit_count() == 1
        path.append((op,names[delta[0][0]],delta[0][1]))
    return path


def independent_topology_tests():
    basis = 0
    widened = {}
    for n in range(3,17):
        for site, bit in product(range(n), (1,2,4,8)):
            ring = r.named(tuple(bit if i == site else 0 for i in range(n)))
            mid = dict(encode(ring, LOCAL))
            for i in range(n):
                w = mid["atom",i]
                assert bool(w&1) == (bit == 4 and site == (i-1)%n)
                assert bool(w&8) == (bit == 2 and site == i)
            assert sum(w.bit_count() for w in mid.values()) == 1
            assert r.equal(encode(tuple(mid.items()), LOCAL, True), ring)
            basis += 1
        widened[n] = {}
        for prog in (LOCAL, RING):
            vals = []
            for c, d in product((0,1), repeat=2):
                words = [8,4*d,1+2*c] + [0]*(n-3)
                current = r.named(words)
                value = dict(encode(current, prog))["atom",2]
                vals.append(value)
                assert r.equal(encode(encode(current,prog),prog,True), current)
            widened[n][prog] = vals
            if prog == RING and n > 3:
                assert vals == [4]*4
    # All four-bit backgrounds, all marked sites and both values in the mouth at exchange.
    # An arbitrary incoming bit here is a diagnostic preparation at the input instant.
    truth_cases = 0
    for words in product(range(16), repeat=3):
        current = r.named(words)
        mid = encode(current, LOCAL)
        for i, stored in product(range(3), (0,1)):
            host = ("atom",i)
            p = pred(current,host)
            c = int(bool(dict(current)[host]&2))
            d = int(bool(dict(current)[p]&4))
            value = dict(mid)[host]
            assert (int(bool(value&8)), value&1) == (c,d)
            box = Readout()
            box.cells[0].incoming = stored
            out, _, spill = box.step(value)
            assert not spill
            restored = encode(set_word(mid,host,out), LOCAL, True)
            expected = set_word(current,p,(dict(current)[p]&~4) | (stored<<2)) if c else current
            assert r.equal(restored,expected)
            assert box.inlet == (d if c else stored)
            truth_cases += 1
    return {"one_bit_preparations":basis, "exchange_truth_cases":truth_cases,"extended_rings":widened}


def common_seam():
    rows = []
    for c, d in product((0,1), repeat=2):
        current = r.named((8,4*d,1+2*c))
        boundary = seam(("atom",1),("atom",2))
        native = dict(encode(current,"Q"))[boundary]
        donor = dict(encode(current,"DQ"))[boundary]
        after_turn = dict(encode(current,"RQ"))[boundary]
        assert native == donor == 1
        assert after_turn == 2*d + 4*c
        rows.append({"b1_M":c,"a2_S":d,"Q":native,"D_then_Q":donor,"R_then_Q":after_turn})
    return rows


def main():
    log = {"geometry":independent_topology_tests(),"common_seam":common_seam(),"circuits":{}}
    for prog in (LOCAL,RING):
        controls = {}
        for mode in ("on","inlet_off","source_off","reader_off"):
            cuts, tail = shot(prog,mode)
            assert cuts[1]["O0"] == cuts[1]["O1"] == int(mode == "on")
            assert cuts[1]["b2_K"] == 1
            assert cuts[1]["a2_K"] == int(mode in ("reader_off","inlet_off"))
            for lab in permutations(range(3)):
                for k in range(3):
                    assert shot(prog,mode,lab,k) == (cuts,tail)
            controls[mode] = {"cuts":cuts, "tail":tail}
        if prog == RING:
            for name, modified in (("D_off",prog.replace("D","")),("single_D",prog.replace("DD","D")),
                                   ("X_off",prog.replace("X",""))):
                cuts,tail = shot(modified)
                assert (cuts[-1]["O0"],cuts[-1]["a2_K"],cuts[-1]["b2_K"]) == (0,1,1)
                controls[name] = {"cuts":cuts, "tail":tail}
        log["circuits"][prog] = {"controls":controls, "path":source_difference(prog),
                                 "permutations_and_rotations_per_main_control":18}
    print(json.dumps(log,ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
