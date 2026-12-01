"""Compare a local port with the native a2 carrier on the published BH1 launch.

Run: python check.py (bundled frozen sources), or python check.py /path/to/ToV.
Requires numpy and scipy. The second form also requires git and commit PIN.
"""
import argparse
import hashlib
from itertools import permutations, product
from pathlib import Path
import json
import runpy
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp

PIN = "551dc974c35fc785419e173fbdf48f15f2e0afec"
REF = "experiments/EXP-r130-crosscheck/r130_reference.py"
COLLISION = "experiments/EXP-add-contact-law/check.py"
MODEL = "experiments/EXP-q02-receiver-rewrite/model.py"
DATA = "closure/inputs/q02_paired_orientation.json"
SOURCES = [REF, COLLISION, MODEL, DATA, "experiments/EXP-add-port-energy/check.py",
           "experiments/EXP-q02-port-energy/check.py"]
EPS = (1, -1)
TOL = 1e-10


def tag(ring, mask):
    (name,) = [name for name, word in ring if word & mask]
    return name


def native_trial(r, ring):
    left, right, join = (r[k] for k in ("left", "right", "join"))

    def seam(parent):
        return join(right(left(parent)), left(right(parent)))

    c = tag(ring, 4)
    y, k = seam(c), seam(seam(c))
    launch = r["interact"](ring, EPS)
    after_q1 = r["transport"](launch, 2)
    after_i2 = r["interact"](after_q1, EPS)
    after_q2 = r["transport"](after_i2, 2)
    for state, owner_a, owner_b in [
        (launch, right(c), left(c)), (after_q1, y, y),
        (after_i2, right(y), left(y)), (after_q2, k, k),
    ]:
        assert tag(state, 4) == owner_a and tag(state, 8) == owner_b
    assert dict(after_q1)[y] == dict(after_q2)[k] == 12
    return after_q1, after_q2, y, k


def spinor_trial(m, event, r, native, stats):
    reference, next_reference, y, k = native
    rows, incoming, link = m["initial"](event)
    base = tuple((name, word) for name, word, _ in rows)
    assert r["equal"](reference, base) and rows[1][:2] == (y, 12)
    assert np.linalg.norm(incoming[6:]) == 0
    terms = m["parts"](rows)
    h = sum(terms.values())
    pos = [name for name, _, _ in rows].index(y)
    nodes = slice(2*pos, 2*pos+2)
    ports = slice(6+2*pos, 6+2*pos+2)
    assert np.allclose(h[ports, nodes], .7*np.eye(2))
    # Turn off only Y-node <-> Y-port. All ring hopping and the X/Z contacts stay.
    off = h.copy()
    off[ports, nodes] = 0
    off[nodes, ports] = 0
    assert np.count_nonzero(h-off) == 4 and np.array_equal(off, off.conj().T)
    assert np.linalg.matrix_rank(h-off) == 4
    populations = {}
    next_ports = {}
    for mode, ham in (("on", h), ("off", off)):
        evolved = expm(-1j*ham) @ incoming
        alt = solve_ivp(lambda t, v: -1j*(ham@v), (0,1), incoming,
                        rtol=1e-12, atol=1e-14, method="DOP853")
        assert alt.success
        error = np.max(np.abs(alt.y[:, -1]-evolved))
        stats["max_ode_error"] = max(stats["max_ode_error"], float(error))
        assert error < TOL and abs(np.vdot(evolved, evolved)-1) < TOL
        populations[mode] = float(np.linalg.norm(evolved[ports])**2)
        # Read the native lineage on the very rows used to build the spinor operator.
        for order in ("MS", "SM"):
            intermediate, shifted = m["rewrite_rows"](rows, link, order)
            assert tag([(n,s) for n,s,_ in intermediate], 4) == r["right"](y)
            actual = tuple((n,s) for n,s,_ in shifted)
            assert r["equal"](actual, next_reference) and tag(actual,4) == tag(actual,8) == k
            assert actual[0] == (k,12) and actual[1][1] == 1 and actual[1][0] != k
            after = m["local_steps"](rows, evolved, link, order)
            daughter_pop = [float(x/m["EP"]) for x in m["readings"](after)[:2]]
            assert np.allclose(daughter_pop, populations[mode]/2, atol=1e-13, rtol=0)
            # On a separate copy condition on a projective detection in Y before I.
            conditional = None
            if mode == "on":
                assert populations[mode] > .01
                selected = np.zeros_like(evolved)
                selected[ports] = evolved[ports] / np.sqrt(populations[mode])
                post = m["local_steps"](rows, selected, link, order)
                conditional = [float(x/m["EP"]) for x in m["readings"](post)]
                assert np.allclose(conditional,[.5,.5,0,0],atol=1e-13,rtol=0)
            else:
                assert populations[mode] < 1e-24
            next_ports[mode] = dict(named_slots=[actual[0],actual[1]],
                                    daughter_populations=daughter_pop,
                                    all_slots_given_pre_detection=conditional)
    # Frozen pre-rewrite readout. Do not call I on these modified preparations.
    variants = {}
    for label in (0,4,8,12):
        changed = [(name, label if name==y else word, edge) for name, word, edge in rows]
        test = sum(m["parts"](changed).values())
        assert np.array_equal(test,h)
        variants[str(label)] = float(np.linalg.norm((expm(-1j*test)@incoming)[ports])**2)
    return dict(port_population=populations, frozen_word_controls=variants, next_ports=next_ports,
                at_next_Q={"on":{"a2":1,"b2":1},"off":{"a2":1,"b2":1}})


def main(root):
    r = runpy.run_path(str(root/REF))
    rules = runpy.run_path(str(root/COLLISION))
    model = runpy.run_path(str(root/MODEL))
    original = r["named"]((1,2,12))
    native = native_trial(r, original)
    for labels in permutations([0,1,2]):
        x = tuple((("atom",i),s) for i,s in zip(labels,(1,2,12)))
        for j in range(3):
            native_trial(r, x[j:]+x[:j])
    collision_checked = 0
    for prev, nxt in product(range(16), repeat=2):
        assert rules["collision"]((prev,12,nxt))[1] == 12
        collision_checked += 1
    donor_positive = rules["collision"]((3,1,0,0,0,0))
    assert donor_positive != (3,1,0,0,0,0)
    actual_rows = native[0]
    words = r["word"](actual_rows)
    assert rules["collision"](words) == words
    assert all(dict(rules["contact"](actual_rows, policy))[native[2]] == 12
               for policy in ("first","middle","last"))
    data = json.loads((root/DATA).read_text())
    assert r["equal"](tuple((model["name"](n),s) for n,s in data["initial_ring"]),original)
    stats = {"max_ode_error":0.}
    all_rows = []
    for event in data["realizations"]:
        result = spinor_trial(model, event, r, native, stats)
        all_rows.append(dict(case=event["case"],order=event["order"],frame=event["frame"],**result))
    assert len({(s["case"],s["order"],s["frame"]) for s in all_rows}) == 8
    cases = {}
    for case in ("A","B"):
        group = [s for s in all_rows if s["case"]==case]
        values = [s["port_population"]["on"] for s in group]
        assert np.ptp(values) < TOL
        cases[case] = dict(on=values[0],off=group[0]["port_population"]["off"])
    assert abs(.5*cases["A"]["on"]-.00813929)<5e-9
    assert abs(.5*cases["B"]["on"]-.02317365)<5e-9
    return dict(source_commit=PIN, initial=original, after_Q1=native[0], after_Q2=native[1],
                launch_rotations_and_renamings=18, donor_neighborhoods=collision_checked,
                donor_positive_control=donor_positive, donor_at_launch=words, cases=cases,
                stats=stats, all_trials=all_rows)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repository",nargs="?",type=Path)
    repo=parser.parse_args().repository
    local=Path(__file__).resolve().parent
    hashes=json.loads((local/"sources.json").read_text())["sha256"]
    with TemporaryDirectory() as temp:
        folder=Path(temp)
        for filename in SOURCES:
            dest=folder/filename
            dest.parent.mkdir(parents=True,exist_ok=True)
            blob=(local/"upstream"/filename).read_bytes() if repo is None else subprocess.check_output(
                ["git","-C",str(repo),"show",PIN+":"+filename])
            if hashlib.sha256(blob).hexdigest() != hashes[filename]:
                raise ValueError("Unexpected source contents: "+filename)
            dest.write_bytes(blob)
        print(json.dumps(main(folder),indent=2,allow_nan=False))

