"""Check the previously committed B prediction against a separately evolved probe."""
import argparse
import json
from pathlib import Path
from forecast import predict
from geometry import analytic_tide, levels, local_tide, prepare
from receiver import acquire, read

HERE = Path(__file__).resolve().parent


def covered(value, limits):
    return limits[0] <= value <= limits[1]


def accepts(packet, lock):
    ticks = packet['latched']
    try:
        d = read(ticks, packet['lost_ticks'])
    except ValueError:
        return False
    relative = [t-ticks[0] for t in ticks]
    return (covered(d, lock['B_ratio'])
            and all(covered(t, bounds) for t, bounds in zip(relative, lock['B_marks_from_launch']))
            and all(covered(y-x, bounds) for x, y, bounds
                    in zip(ticks, ticks[1:], lock['B_interval_ticks'])))


def run(profile):
    lock = json.loads((HERE/'forecast.json').read_text())
    a = acquire(0)
    b = acquire(2)
    off = acquire(2, uncoupled=True)
    flat = acquire(2, flat=True)
    lost = acquire(2, omit_pulse=100)
    wrong = dict(b, latched=b['latched'].copy())
    wrong['latched'][-1] += 128
    def agrees(packet, key):
        names = json.loads(json.dumps([e['name'] for e in packet['events']]))
        return names == [lock[key]['cuts'][str(i)] for i in (4, 2, 1)]
    checks = {
        'registered_forecast_replays_from_A_only':
            json.loads(json.dumps(predict(a['latched'][:2]))) == lock,
        'named_cuts_equal_survey_in_A_and_B': agrees(a, 'A_survey') and agrees(b, 'B_survey'),
        'same_ordered_distances': all([e['r'] for e in p['events']] == [4, 2, 1] for p in [a, b]),
        'curvature_A_and_B': all([s['E'] for s in p['trace']] == lock[k]['E']
                                  for p, k in [(a,'A_survey'), (b,'B_survey')]),
        'B_both_intervals_absolute_marks_and_ratio': accepts(b, lock),
        'flat_and_off': flat['latched'] == off['latched'] and not accepts(flat, lock)
                        and abs(2*(off['latched'][2]-off['latched'][1])-off['latched'][1]) <= 2,
        'switch_preserves_all_B_addresses': [e['name'] for e in off['events']] ==
            [e['name'] for e in flat['events']] == [e['name'] for e in b['events']],
        'shifted_last_latch_rejected': not accepts(wrong, lock),
        'flagged_lost_pulse_rejected': lost['lost_ticks'] == 1 and not accepts(lost, lock),
        'no_losses_in_primary_packets': a['lost_ticks'] == b['lost_ticks'] == 0,
    }
    variants = []
    if profile == 'deep':
        refined = [acquire(p, step=1/2048) for p in (0, 2)]
        checks['step_halving_same_latches'] = [p['latched'] for p in refined] == [a['latched'], b['latched']]
        for momentum, reference in [(0, a), (2, b)]:
            ring, _ = prepare(momentum)
            vals = levels(ring)
            checks[f'whole_mesh_tide_{momentum}'] = all(
                analytic_tide(vals, j) == local_tide(vals, j) for j in range(2*len(ring)))
            for shift in range(6):
                variant = acquire(momentum, rotation=shift, labels=(51, 7, 93, 28, 4, 69), initial_tick=913)
                marks = [t-913 for t in variant['latched']]
                variants.append({'momentum': momentum, 'rotation': shift, 'marks_from_launch': marks,
                                 'same': marks == reference['latched']
                                         and [e['r'] for e in variant['events']] == [4, 2, 1]
                                         and [e['E'] for e in variant['trace']] == [e['E'] for e in reference['trace']]})
        checks['rotations_renamings_counter_offset'] = all(row['same'] for row in variants)
    return {'assertions': checks, 'A': a, 'B': b, 'B_ratio': read(b['latched'], b['lost_ticks']),
            'B_uncoupled': off, 'B_flat': flat, 'flagged_loss': lost, 'variants': variants}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', required=True, choices=('fast','deep'))
    data = run(parser.parse_args().profile)
    print(json.dumps(data, ensure_ascii=False, indent=2))
    raise SystemExit(0 if all(data['assertions'].values()) else 1)
