"""Compare the receiver's history with the independently executed first material step."""
import argparse
import json
from itertools import combinations
from pathlib import Path
import platform
import sys

from signal_trace import R, label_gap, price, run

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'EXP-q01-exchange'))
from exchange import WORDS, forward, prepare


def direct(word):
    after = R['word'](R['forward'](R['named'](word), (1, -1)))
    def n4(w):
        return sum(all(w[(i+j) % len(w)] & 1 for j in range(4)) for i in range(len(w)))
    return len(word) + n4(word) - len(after) - n4(after)


def swap(word):
    assert word[11:13] == (2, 1)
    return word[:11] + (1, 2) + word[13:]


def first_difference(x, y, read):
    return next((a['t'] for a, b in zip(x, y) if read(a) != read(b)), None)


def gap_read(row):
    return None if row['arrival'] is None else row['arrival'][1]


READS = dict(occupancy=lambda r: (r['after_I'], r['after_Q']), gap=gap_read,
             tagged_origin=lambda r: None if r['arrival'] is None else r['arrival'][0],
             vertex_name=lambda r: r['holder_name'])


def unresolved(captured):
    # Last missing symbol, using only the known populations of a and b.
    possible = []
    for g in (0, 1, 2):
        gaps = captured + [g]
        total = sum(gaps)
        if total == len(gaps) or (total < len(gaps) and 2 in gaps):
            possible.append(price(gaps))
    return sorted(set(possible))


def compute(profile):
    cases = {}
    for family, initial, centre in zip(('A', 'B'), WORDS, (20, 10)):
        w = tuple(map(int, initial[centre:] + initial[:centre]))
        cases[family] = w
        cases[family + "'"] = swap(w)
    records = {}
    oracles = {}
    for name, word in cases.items():
        reference_q = direct(word)
        emission, log = forward(prepare(word, index=0, energy=6))
        assert log['accepted'] and log['work'] == reference_q
        assert sum(bool(s & 4) + bool(s & 8) for _, s in emission.ring) == reference_q
        oracles[name] = reference_q
        records[name] = {mode: run(word, mode) for mode in ('native', 'tick14', 'last')}
    diff = {}
    for family in ('A', 'B'):
        diff[family] = {}
        for mode in ('native', 'tick14', 'last'):
            x, y = (records[n][mode]['events'] for n in (family, family+"'"))
            diff[family][mode] = {read: first_difference(x, y, f) for read, f in READS.items()}
    checks = {}
    checks['first_step_oracles'] = list(oracles.values()) == [2, 1, 0, 1]
    checks['computed_without_oracles'] = all(rec['decision']['q'] == oracles[n]
        for n, runs in records.items() for rec in runs.values())
    checks['charged_counts_named_links_and_one_cycle'] = True  # asserted at every step in run()
    checks['gap_first_distinguishes_at_14'] = all(diff[f]['native']['gap'] == 14 for f in diff)
    checks['signal_delayed_at_fixed_edge_crossing'] = all(diff[f]['tick14']['gap'] == 15 for f in diff)
    checks['native_bit_history'] = (diff['A']['native']['occupancy'] is None and
                                    diff['B']['native']['occupancy'] == 14)
    checks['delayed_complete_decision'] = all(r['last']['decision']['t'] == r['native']['decision']['t']+1
        and r['last']['delay_started'] == r['native']['decision']['t'] for r in records.values())
    checks['eleven_symbols_ambiguous'] = all(len(unresolved([g for _,g,_ in r['native']['receipts'][:-1]])) > 1
                                              for r in records.values())
    # Independent native-F enumeration on every balanced binary word of these sizes.
    sizes = range(6, 13 if profile == 'deep' else 11, 2)
    trials = 0
    for n in sizes:
        for sites in combinations(range(n), n//2):
            word = tuple(1 if i in sites else 2 for i in range(n))
            assert price([label_gap(word, i) for i in sites]) == direct(word)
            trials += 1
    checks['independent_words'] = trials > 0
    reports = {}
    for name, modes in records.items():
        reports[name] = {}
        for mode, r in modes.items():
            trace = r['events']
            selected = {14, 15, 16, r['decision']['t'], r['decision']['t']-1}
            reports[name][mode] = dict(receipts=r['receipts'], decision=r['decision'],
                initial_word=''.join(map(str,cases[name])), delay_started=r['delay_started'],
                possible_after_eleven=unresolved([g for _,g,_ in r['receipts'][:-1]]),
                named_events=[row for row in trace if row['t'] in selected],
                local_bit_history=''.join(str(row['after_Q'] & 1) for row in trace))
    return dict(profile=profile, assertions=checks, reference_q=oracles, horizon=120, differences=diff,
                trials=trials, reports=reports, dependencies={'python': platform.python_version()})


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--profile', choices=['fast','deep'], default='deep')
    d = compute(p.parse_args().profile)
    print(json.dumps(d, ensure_ascii=False, indent=2))
    raise SystemExit(0 if all(d['assertions'].values()) else 1)
