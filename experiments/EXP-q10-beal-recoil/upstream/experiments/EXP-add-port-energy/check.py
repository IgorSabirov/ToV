"""Exact finite controls on named ADD transport, contact energy and kinetic support."""
import argparse
from collections import Counter
from itertools import product
import json
import math
from pathlib import Path
import runpy

REFERENCE = Path(__file__).resolve().parents[1] / 'EXP-r130-crosscheck' / 'r130_reference.py'
R = runpy.run_path(str(REFERENCE))
EPS = (1, -1)
# Same named contact 0,1; ordered by the required radiation increment.
PREPARATIONS = ('121011101', '121011011', '121101011', '121110011')


def occupations(word):
    return tuple(sum(bool(s & mask) for s in word) for mask in (1, 2, 4, 8))


def n4(word):
    return sum(all(word[(i+j) % len(word)] & 1 for j in range(4))
               for i in range(len(word)))


def energy(word):
    return len(word) + n4(word) + sum(occupations(word)[2:])


def native_checks(max_length):
    counts = Counter()
    for length in range(1, max_length+1):
        for word in product(range(16), repeat=length):
            x = R['named'](word)
            intermediate = R['interact'](x, EPS)
            s = R['word'](intermediate)
            y = R['forward'](x, EPS)
            v = R['word'](y)
            counts['states'] += 1
            counts['port_charge_failures'] += not (occupations(word) == occupations(s) == occupations(v))
            counts['free_n4_failures'] += n4(s) != n4(v)
            counts['inverse_failures'] += not R['equal'](R['backward'](y, EPS), x)
            # The edge i -> i+1 after I labels site i of Q's output.
            for i, (u, label) in enumerate(intermediate):
                neighbour, following = intermediate[(i+1) % len(s)]
                name, out = y[i]
                expected_name = R['join'](R['right'](u), R['left'](neighbour))
                counts['flux_failures'] += not (name == expected_name and
                    (out & 12) == ((label & 8) | (following & 4)))
    return dict(counts)


def shell_map(q):
    """Maximum partial injection between labelled 4-bit and 2-bit port shells."""
    pairs = {}
    for k in range(5):
        incoming = [x for x in range(16) if x.bit_count() == k]
        outgoing = [y for y in range(4) if y.bit_count() == k+q]
        pairs.update(zip(incoming, outgoing))
    return pairs


def predicted_exchange(word):
    """The deleted b-only matter site is 1 in this rotation. Count new windows across it."""
    def occupied(offset):
        return word[(1+offset) % len(word)] & 1
    crossing = sum(all(occupied(-i) for i in range(1, j+1)) and
                   all(occupied(i) for i in range(1, 5-j)) for j in range(1, 4))
    return 1-crossing


def prediction_census():
    errors = total = 0
    for n in range(5, 10):
        for rest in product((0, 1), repeat=n-2):
            w = (1, 2) + rest
            observed = R['word'](R['forward'](R['named'](w), EPS))
            errors += predicted_exchange(w) != energy(w)-energy(observed)
            total += 1
    return dict(preparations=total, prediction_errors=errors)


def parallel_ledger(word, starts):
    """Contractions only: retain the left site of each 12 and delete its zero a-bit neighbour."""
    n = len(word)
    deleted = {(i+1) % n for i in starts}
    kept = [i for i in range(n) if i not in deleted]
    seam = [(i+1) % n in deleted for i in kept]
    windows = [0]*4
    for j in range(len(kept)):
        if all(word[kept[(j+b) % len(kept)]] & 1 for b in range(4)):
            crossed = sum(seam[(j+b) % len(kept)] for b in range(3))
            windows[crossed] += 1
    local_sum = sum(predicted_exchange(word[i:]+word[:i]) for i in starts)
    predicted = local_sum - windows[2] - windows[3]
    actual = energy(word) - energy(R['word'](R['forward'](R['named'](word), EPS)))
    return dict(starts=starts, windows_by_seam_count=windows, sum_isolated=local_sum,
                predicted_parallel=predicted, observed_required=actual)


def parallel_census(max_length):
    total = failures = nonadditive = 0
    for n in range(6, max_length+1):
        for word in product((0, 1, 2), repeat=n):
            starts = [i for i in range(n) if word[i] == 1 and word[(i+1) % n] == 2]
            if len(starts) < 2 or n-len(starts) < 4:
                continue
            row = parallel_ledger(word, starts)
            total += 1
            failures += row['predicted_parallel'] != row['observed_required']
            nonadditive += row['sum_isolated'] != row['observed_required']
    return dict(preparations=total, nonadditive=nonadditive, errors=failures,
                witness_111212=parallel_ledger((1, 1, 1, 2, 1, 2), [2, 4]))


def marked_contact(x, u, v):
    """Selected oriented contact. Split is aligned to its left child, up to rotation."""
    joined = R['join'](u, v)
    for i, (name, s) in enumerate(x):
        ring = x[i:] + x[:i]
        if name == joined and s & 3 == 3:
            unmerged_matter = (1, 2) + R['word'](ring[1:])
            reverse = {dst: src for src, dst in shell_map(predicted_exchange(unmerged_matter)).items()}
            if s >> 2 not in reverse:
                return x
            ports = reverse[s >> 2]
            return ((u, 1 | ((ports & 3) << 2)), (v, 2 | (ports & 12))) + ring[1:]
        if name == u and len(x) > 1 and ring[1][0] == v:
            t = ring[1][1]
            ports = (s >> 2) | (t & 12)
            pairs = shell_map(predicted_exchange(R['word'](ring)))
            if s & 3 == 1 and t & 3 == 2 and ports in pairs:
                return ((joined, 3 | (pairs[ports] << 2)),) + ring[2:]
    return x


def contact_checks():
    witnesses = []
    controls = []
    for index, digits in enumerate(PREPARATIONS):
        word = tuple(map(int, digits))
        x = R['named'](word)
        u, v = x[0][0], x[1][0]
        y = R['forward'](x, EPS)
        after = R['word'](y)
        q = predicted_exchange(word)
        witnesses.append(dict(before=digits, after=''.join(map(str, after)),
            length=len(word), input_ports=occupations(word), input_n4=n4(word),
            delta_length=len(after)-len(word), delta_n4=n4(after)-n4(word),
            delta_radiation=sum(occupations(after)[2:])-sum(occupations(word)[2:]),
            required_radiation=q, native_delta_energy_over_h=energy(after)-energy(word)))
        holds = True
        moved = 0
        for ports in range(16):
            # Independent occupied spectator is unchanged during contact, then travels by Q.
            decorated = list(x)
            decorated[0] = (u, 1 | ((ports & 3) << 2))
            decorated[1] = (v, 2 | (ports & 12))
            name, s = decorated[5]
            decorated[5] = (name, s | 4)
            initial = tuple(decorated)
            merged = marked_contact(initial, u, v)
            moved += len(merged) < len(initial)
            transported = R['transport'](merged, 2)
            recovered = R['transport'](transported, 2, True)
            holds &= (energy(R['word'](transported)) == energy(R['word'](initial)) and
                      R['equal'](marked_contact(recovered, u, v), initial) and
                      R['equal'](merged, marked_contact(initial[3:]+initial[:3], u, v)))
        for dst in range(4):
            initial = ((R['join'](u, v), 3 | (dst << 2)),) + x[2:]
            after_contact = marked_contact(initial, u, v)
            holds &= (energy(R['word'](initial)) == energy(R['word'](after_contact)) and
                      R['equal'](marked_contact(after_contact, u, v), initial))
        # Independent of the rank pairing: exact upper bound in each occupation shell.
        capacity = sum(min(math.comb(4, k), math.comb(2, k+q))
                       for k in range(5) if 0 <= k+q <= 2)
        controls.append(dict(q=q, accepted=moved, maximum=capacity, incoming=16,
            selected_rule_roundtrip_and_energy=bool(holds and moved == capacity),
            expected_context=q == 1-index))
    return witnesses, controls


def kinetic_checks():
    length = 8
    changes = 0
    vacuum_rates = []
    for state in range(1 << length):
        word = tuple((state >> i) & 1 for i in range(length))
        for i in range(length):
            flipped = list(word)
            flipped[i] ^= 1
            delta = n4(flipped)-n4(word)
            fraction = 1/(1+math.exp(delta))  # beta J = 1, units of Gamma0
            changes += fraction > 0 and abs(sum(word)-sum(flipped)) == 1
            if state == 0:
                vacuum_rates.append(fraction)
    vacuum = R['named']((0,)*length)
    native_exits = sum(occupations(R['word'](R[step](vacuum, EPS)))[0] != 0
                       for step in ('forward', 'backward'))
    return dict(states=1 << length, positive_charge_changing_edges=changes,
                vacuum_exit_rate_over_Gamma0=sum(vacuum_rates), native_vacuum_exits=native_exits)


def main(profile):
    census = native_checks(4 if profile == 'deep' else 3)
    witnesses, guarded = contact_checks()
    kinetics = kinetic_checks()
    independent = prediction_census()
    simultaneous = parallel_census(9 if profile == 'deep' else 7)
    two = simultaneous['witness_111212']
    checks = {
        'four_charge_conservation': census['port_charge_failures'] == 0,
        'named_free_transport_and_inverse': census['flux_failures'] == census['free_n4_failures'] == census['inverse_failures'] == 0,
        'matched_preparations': all((w['length'], w['input_ports'], w['input_n4'], w['delta_length'], w['delta_radiation'])
                                    == (9, (6, 1, 0, 0), 0, -1, 0) for w in witnesses),
        'prediction_from_incoming_ports': independent == dict(preparations=248, prediction_errors=0) and
                                          all(w['native_delta_energy_over_h'] == -w['required_radiation'] for w in witnesses),
        'four_exchange_prices': [w['delta_n4'] for w in witnesses] == [0, 1, 2, 3] and all(row['expected_context'] for row in guarded),
        'overlapping_contact_windows': simultaneous['errors'] == 0 and simultaneous['nonadditive'] > 0
                                       and (two['sum_isolated'], two['observed_required']) == (0, -2),
        'optimal_guarded_marked_contact': all(row['selected_rule_roundtrip_and_energy'] for row in guarded)
                                         and [row['accepted'] for row in guarded] == [2, 4, 4, 4],
        'glauber_support_conflict': kinetics['positive_charge_changing_edges'] == 2048
                                   and kinetics['vacuum_exit_rate_over_Gamma0'] == 4 and kinetics['native_vacuum_exits'] == 0,
    }
    print(json.dumps(dict(assertions=checks, native=census, matched_named_contacts=witnesses,
                          prediction_census=independent, simultaneous_contacts=simultaneous, marked_contact_controls=guarded, kinetic_support=kinetics), indent=2))
    return all(checks.values())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast', 'deep'), required=True)
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
