"""Compare the word projection to the pinned named R130 step."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EPS = (1, -1)


def calculate(max_length):
    reference = HERE / 'r130_reference.py'
    source = json.loads((ROOT / 'provenance/SRC-R130/source.json').read_bytes())
    if hashlib.sha256(reference.read_bytes()).hexdigest() != source['sha256']:
        raise ValueError('R130 reference differs from its frozen source')
    named = runpy.run_path(str(reference))
    projected = runpy.run_path(str(HERE.parent / 'EXP-charge-orbits/check.py'))
    transitions = charge_changes = total = 0
    for length in range(1, max_length + 1):
        for word in itertools.product(range(16), repeat=length):
            result = named['word'](named['forward'](named['named'](word), EPS))
            transitions += projected['cycle'](result) != projected['cycle'](projected['step'](word))
            charge_changes += projected['charges'](result) != projected['charges'](word)
            total += 1

    states = set()
    periods = []
    for bit, position in itertools.product([1, 2, 4, 8], range(3)):
        word = tuple(bit if i == position else 0 for i in range(3))
        start = state = named['named'](word)
        period = None
        for t in range(1, 7):
            states.add(named['canonical'](state))
            state = named['forward'](state, EPS)
            if named['equal'](state, start):
                period = t
                break
        periods.append(period)
    return dict(assertions=dict(same_transition=transitions == 0, conserved=charge_changes == 0,
                                exact_named_period_six=periods == [6] * 12, distinct_states=len(states) == 24),
                words=total, mismatches=transitions, charge_changes=charge_changes, named_states=len(states),
                seed_periods=periods, reference_sha256=source['sha256'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast', 'deep'], required=True)
    result = calculate(3 if parser.parse_args().profile == 'deep' else 2)
    print(json.dumps(result, sort_keys=True))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
