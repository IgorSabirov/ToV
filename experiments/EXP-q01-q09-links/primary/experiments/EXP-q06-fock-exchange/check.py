"""Occupation thermodynamics and named exchange in two specified finite models."""
import argparse
import json
import math
import sys
from collections import Counter
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-r130-crosscheck"))
import r130_reference as add

EPS = (1, -1)  # Channel 2 is empty throughout the port experiment.


def thermal_rows():
    levels = [0.0] * 2 + [1.0] * 4 + [math.sqrt(3)] * 4 + [2.0] * 2
    states = [(mask.bit_count(), math.fsum(e for i, e in enumerate(levels) if mask >> i & 1))
              for mask in range(1 << len(levels))]
    rows, errors = [], []
    for beta in (0, 0.25, 1, 4):
        weights = [math.exp(-beta * energy) for _, energy in states]
        z = math.fsum(weights)
        mean_e = math.fsum(w * state[1] for w, state in zip(weights, states)) / z
        entropy = math.log(z) + beta * mean_e
        # Mode product from the Fourier symbol of the incidence map.
        xs = [math.exp(-2 * beta * abs(math.sin(math.pi*k/6))) for k in range(6) for _ in range(2)]
        product_z = math.prod(1 + x for x in xs)
        mode_s = math.fsum(math.log1p(x) - x*math.log(x)/(1+x) for x in xs)
        z2 = math.fsum(w for w, (n, _) in zip(weights, states) if n == 2)
        z2_modes = (math.fsum(xs)**2 - math.fsum(x*x for x in xs)) / 2
        errors.append((abs(product_z / z - 1), abs(mode_s - entropy), abs(z2_modes - z2)))
        rows.append(dict(beta=beta, Z=z, entropy_nats=entropy, Z_N2=z2))
    return rows, [max(column) for column in zip(*errors)]


def ladder(i, create, state):
    mask, sign = state
    bit = 1 << i
    if not sign or bool(mask & bit) == create:
        return 0, 0
    parity = (mask & (bit - 1)).bit_count() % 2
    return mask ^ bit, (-sign if parity else sign)


def car_check(modes):
    # Test the three families of CAR on every occupation ket.
    checks = 0
    for mask in range(1 << modes):
        ket = mask, 1
        for i, j in product(range(modes), repeat=2):
            for ci, cj in ((False, True), (False, False), (True, True)):
                u, s = ladder(i, ci, ladder(j, cj, ket))
                v, t = ladder(j, cj, ladder(i, ci, ket))
                if ci != cj and i == j:
                    assert (u == mask and s == 1 and t == 0) or (v == mask and t == 1 and s == 0)
                else:
                    assert s == t == 0 or (u == v and s == -t)
                checks += 1
    return checks


def tags_for(ring):
    return {(name, bit): (name, bit) for name, label in ring for bit in (1, 2) if label & bit}


def tagged_forward(ring, tags):
    """Route occupied ports through I then Q. Tags keep track of paths."""
    middle = add.interact(ring, EPS)
    after_i = {}
    for i, (name, word) in enumerate(ring):
        for bit in (1, 2):
            if not word & bit:
                continue
            dest = name
            if word == 3:
                dest = add.left(name) if bit == 1 else add.right(name)
            elif bit == 1 and ring[(i+1) % len(ring)][1] == 2:
                dest = add.join(name, ring[(i+1) % len(ring)][0])
            elif bit == 2 and ring[i-1][1] == 1:
                dest = add.join(ring[i-1][0], name)
            after_i[dest, bit] = tags[name, bit]
    assert after_i.keys() == tags_for(middle).keys()
    final = add.forward(ring, EPS)
    after_q = {}
    for i, (name, _) in enumerate(middle):
        following = middle[(i+1) % len(middle)][0]
        edge = add.join(add.right(name), add.left(following))
        for source, bit in ((following, 1), (name, 2)):
            if (source, bit) in after_i:
                after_q[edge, bit] = after_i[source, bit]
    assert after_q.keys() == tags_for(final).keys()
    assert Counter(after_q.values()) == Counter(tags.values())
    return final, after_q


def port_census(max_length):
    counts = Counter()
    for length in range(2, max_length + 1):
        for word in product(range(4), repeat=length):
            ring = add.named(word)
            new, _ = tagged_forward(ring, tags_for(ring))
            assert add.equal(add.backward(new, EPS), ring)
            change = len(new) - length
            counts["grow" if change > 0 else "shrink" if change < 0 else "same"] += 1
    return dict(counts)


def port_witnesses():
    seeds = {"vacuum": (0,)*6, "a0": (1,0,0,0,0,0), "b0": (2,0,0,0,0,0),
             "b1": (0,2,0,0,0,0), "merge": (1,2,0,0,0,0), "split": (3,0,0,0,0,0)}
    data = {}
    for name, seed in seeds.items():
        ring = add.named(seed)
        out, tags = tagged_forward(ring, tags_for(ring))
        data[name] = dict(seed=seed, after=add.word(out), length=len(out), particles=len(tags))
    return data


def sign_in_order(labels):
    order = [labels[k] for k in sorted(labels)]
    inversions = sum(x > y for i, x in enumerate(order) for y in order[i+1:])
    return (-1)**inversions


def closed_exchange(length, bit):
    starts = (0, length//2)
    ring = add.named(tuple(bit if i in starts else 0 for i in range(length)))
    initial = ring
    tags = tags_for(ring)
    slots = sorted(tags)
    # Two independent single-particle histories determine the Slater minor.
    singles = [add.named(tuple(bit if i == j else 0 for i in range(length))) for j in starts]
    rows = []
    for step in range(1, 2*length+1):
        ring, tags = tagged_forward(ring, tags)
        singles = [add.forward(single, EPS) for single in singles]
        if step not in (length, 2*length):
            continue
        assert add.equal(ring, initial)
        occupied = [next(iter(tags_for(single))) for single in singles]
        minor = [[int(end == slot) for end in occupied] for slot in slots]
        det = minor[0][0]*minor[1][1] - minor[0][1]*minor[1][0]
        sign = sign_in_order(tags)
        assert det == sign == (-1 if step == length else 1)
        rows.append(dict(steps=step, target_from_source=minor, CAR_amplitude=sign,
                         unsigned_amplitude=1, P_plus_CAR=(1+sign)**2/4, P_plus_unsigned=1))
    return dict(L=length, port="a1" if bit == 1 else "b1", occupied_sites=starts, returns=rows)


def main(profile):
    therm, errors = thermal_rows()
    census_max = 5 if profile == "deep" else 4
    census = port_census(census_max)
    witnesses = port_witnesses()
    loops = [closed_exchange(length, bit) for length in (2, 4, 6, 8) for bit in (1, 2)]
    car = car_check(8)
    packet = dict(producer="Q-06", recipient="Q10", interface="IF-Q06-Q10-FOCK",
                  thermal={"graph": "C6", "H": "dGamma(|D|)", "mu": 0, "full_fock_dimension": 4096,
                           "N2_dimension": 66, "rows": therm},
                  port_model="R130 eps=(+1,-1), a1 and b1 active, channel 2 empty",
                  named_rewrites=witnesses, named_exchange=loops,
                  phase_convention="Unit one-particle routing amplitudes; identity arm phase +1.",
                  readout="Balanced coherent control against identity, zero relative arm phase. Conditional probabilities.",
                  physical_exchange_amplitude=None, physical_geometry_response=None)
    assertions = dict(thermal_checks=max(errors) < 1e-12,
                      port_census=sum(census.values()) == sum(4**n for n in range(2, census_max+1)),
                      dimension_obstruction=[witnesses[k]["length"] for k in
                                             ("vacuum","a0","b0","b1","merge","split")] == [6,6,6,6,5,7],
                      CAR_on_C4_ports=car == 3*8**2*2**8,
                      loop_checks=len(loops) == 8 and all(len(x["returns"]) == 2 for x in loops))
    print(json.dumps(dict(outputs={"q06_fock_exchange": packet}, car_basis_checks=car,
                          thermal_max_errors_Z_relative_S_abs_Z2_abs=errors,
                          census=dict(max_L=census_max, **census), assertions=assertions), indent=2))
    return all(assertions.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=["deep", "fast"], default="deep")
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
