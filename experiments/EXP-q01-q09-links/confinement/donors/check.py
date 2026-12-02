"""Reproduce the frozen prediction and compare it to independent clock records."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
Q04 = Path('results/RUN-20261130-b16829ba97a5/stdout.txt')


def simulate(steps, time, stations):
    args = [sys.executable, str(HERE/'photometer.py'), '--steps', str(steps),
            '--time', str(time), '--stations', *map(str, stations)]
    return json.loads(subprocess.check_output(args))


def estimate(events):
    values = {}
    for event in events:
        n = event['N']
        t0, t1, t2 = event['proper_times']
        if not t0 < t1 < t2:
            raise ValueError('Station clocks out of order')
        values[n] = n * (4*(t1-t0) - (t2-t0)) / 2
    n = max(values)
    extrapolated = (4*values[n] - values[n//2]) / 3
    return values, extrapolated


def compare(profile):
    lock = json.loads((HERE/'prediction.json').read_text())
    time = lock['proper_time']
    stations = lock['local_arc_denominators']
    steps = 1024 if profile == 'deep' else 512
    fine = simulate(steps, time, stations)
    coarse = simulate(steps//2, time, stations)
    repeated = json.loads(subprocess.check_output([sys.executable, str(HERE/'predict.py')]))
    q04 = json.loads(Q04.read_text())
    q04_control = q04['q10_input']['sol_coherence_control']
    checks = dict(q04_run_passed=all(v is True for v in q04['assertions'].values()))
    records = {}
    for tag in ('A','B'):
        target = lock['predictions'][tag]['length']
        values, observed = estimate(fine[tag]['events'])
        _, earlier = estimate(coarse[tag]['events'])
        _, fixed = estimate(fine['fixed_background'][tag])
        reductions = [abs((values[n]-values[2*n])/(values[2*n]-values[4*n])) for n in stations[:-2]]
        checks.update({
            'clock_addresses_'+tag: set(values)==set(stations),
            'frozen_forecast_'+tag: abs(repeated['predictions'][tag]['length']-target) < 1.e-11,
            'absolute_length_'+tag: abs(observed-target) <= lock['absolute_tolerance_per_length'],
            'arc_refinement_'+tag: all(3.5 < ratio < 4.5 for ratio in reductions),
            'time_integration_'+tag: abs(observed-earlier) < 1.e-8,
            'frozen_axis_'+tag: abs(fixed-lock['length0']) < 1.e-10,
            'hamiltonian_constraint_'+tag: fine[tag]['max_sampled_constraint'] < 1.e-8,
        })
        records[tag] = dict(predicted=target, from_clocks=observed,
                            change_from_start=observed-lock['length0'], error=observed-target,
                            raw_estimates=values, refinement_ratios=reductions,
                            integration_change=observed-earlier, measured_on_fixed_axis=fixed)
    contrast = records['A']['from_clocks']-records['B']['from_clocks']
    error = contrast-lock['contrast_A_minus_B']
    checks['signed_contrast'] = abs(error) <= lock['absolute_tolerance_contrast']
    checks['swapped_labels_rejected'] = all(abs(records[tag]['from_clocks']-records[other]['predicted'])
        > lock['absolute_tolerance_per_length'] for tag,other in [('A','B'),('B','A')])
    return dict(assertions=checks, clock_records=fine, length_by_preparation=records,
                proper_time=time, measured_contrast=contrast, contrast_error=error,
                q04_fixed_background_delta_im=q04_control['quarter_beat']['C'][1]-q04_control['initial']['C'][1])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    result = compare(parser.parse_args().profile)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
