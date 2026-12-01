"""Read the committed forecast, then propagate and score independent clock packets."""
import argparse
import json
from math import isclose, sqrt
from pathlib import Path

from predict import forecast
from receiver import record

HERE = Path(__file__).resolve().parent


def read(stamps):
    if len(stamps) != 3 or not all(isinstance(v,int) for v in stamps):
        raise ValueError('three integer stamps required')
    first,second = stamps[1]-stamps[0], stamps[2]-stamps[1]
    if min(first,second) <= 0:
        raise ValueError('unresolved interval')
    return [first,second]


def fits(intervals, bands):
    return all(lo <= t <= hi for t,(lo,hi) in zip(intervals,bands,strict=True))


def run(profile):
    cfg = json.loads((HERE/'setup.json').read_text())
    locked = json.loads((HERE/'forecast.json').read_text())
    steps = {'fast':2048,'deep':4096}[profile]
    packets = []
    by_case = {}
    for row in locked['rows']:
        branch = row['branch']
        rec = record(cfg['horizon_radii'][branch],row['outer'],cfg['probe_energy'],
                     row['coupling'],steps)
        intervals = read(rec['stamps'])
        result = dict(branch=branch,control=row['control'],outer=row['outer'],**rec,
                      intervals=intervals,D=intervals[1]/intervals[0],
                      observed_minus_expected_ticks=[v-q for v,q in zip(intervals,row['forecast_ticks'])],
                      in_bands=fits(intervals,row['interval_bands']))
        packets.append(result)
        by_case[row['control'],branch,row['outer']] = result

    r0 = cfg['primary_outer']
    last = min(cfg['common_outer'])
    comparisons = []
    for r in cfg['common_outer']:
        a = by_case['common','large',r]
        b = by_case['common','small',r]
        comparisons.append(dict(outer=r,D_large=a['D'],D_small=b['D'],
                                first_large_over_small=a['intervals'][0]/b['intervals'][0]))

    a = by_case['common','large',r0]
    b = by_case['common','small',r0]
    b_shift = by_case['by_horizon','small',r0/2]
    off_a = by_case['coupling_off','large',r0]
    off_b = by_case['coupling_off','small',r0]
    primary_b = next(row for row in locked['rows'] if
                     (row['control'],row['branch'],row['outer'])==('common','small',r0))
    shifted_ratio = a['intervals'][0]/b_shift['intervals'][0]
    off_ratio = off_a['intervals'][0]/off_b['intervals'][0]
    deepest = next(row for row in comparisons if row['outer']==last)
    q = cfg['deepest_D_tolerance']
    assertions = {
        'locked_forecast_reproduced_from_one_large_interval':
            locked == forecast(cfg,locked['calibration_stamps']),
        'calibration_replayed': abs(a['intervals'][0]-locked['calibration_large_first_ticks']) <= 3,
        'boundary_and_horizon_preparations_agree': all(isclose(
            horizon**2*(1+horizon**2),4*cfg['energies'][name]/3)
            for name,horizon in cfg['horizon_radii'].items()),
        'all_intervals_in_finite_forecast_bands': all(row['in_bands'] for row in packets),
        'timelike_first_integral_conserved': all(row['max_relative_constraint_error'] < 3e-7
                                                  for row in packets),
        'three_common_background_volumes': all(by_case['common','large',r]['surface_volumes']
                                               == by_case['common','small',r]['surface_volumes']
                                               for r in cfg['common_outer']),
        'deepest_internal_ratios_near_four': max(abs(deepest['D_large']-4),
                                                  abs(deepest['D_small']-4)) < q,
        'deepest_absolute_ratio_near_mass_prediction': abs(
            deepest['first_large_over_small']-sqrt(32/5)) < cfg['deepest_absolute_ratio_tolerance'],
        'wrong_mass_packet_rejected': not fits(a['intervals'],primary_b['interval_bands']),
        'horizon_normalized_spheres_reverse_contrast': shifted_ratio < 1
            and not fits(b_shift['intervals'],primary_b['interval_bands']),
        'switching_off_coupling_reverses_contrast': off_ratio < 1
            and not fits(off_b['intervals'],primary_b['interval_bands']),
        'origin_independence': all(read([v-78643 for v in row['stamps']])==row['intervals']
                                   for row in packets),
    }
    return dict(profile=profile, dependencies={}, assertions=assertions, packets=packets,
                calibration_large_first_ticks=locked['calibration_large_first_ticks'],
                primary_B=b['intervals'],primary_D_B=b['D'], comparisons=comparisons,
                by_horizon_first_ratio=shifted_ratio,coupling_off_first_ratio=off_ratio,
                max_relative_constraint_error=max(row['max_relative_constraint_error'] for row in packets))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    output = run(parser.parse_args().profile)
    print(json.dumps(output,indent=2,allow_nan=False))
    raise SystemExit(0 if all(output['assertions'].values()) else 1)
