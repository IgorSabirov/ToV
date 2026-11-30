"""Forecast a recoil-corrected ratio after registering the area trigger and port counts."""
import argparse
import ast
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import runpy

import scipy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REGISTER = HERE / 'registration.json'


def verified_bytes(path, digest):
    data = (ROOT / path).read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f'Changed registration input: {path}')
    return data


def trigger(setting):
    # Extract the receiver setting without running the donor or loading any times.
    source = verified_bytes(setting['calibration_path'], setting['calibration_sha256'])
    bundle, = (n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef)
               and n.name == setting['function'])
    radii, = (ast.literal_eval(n.value) for n in bundle.body
              if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
              and n.targets[0].id == setting['setting'])
    return Fraction(str(radii[setting['index']]))


def classify(counts):
    if counts is None:
        return ['left', 'right']
    if not isinstance(counts,(list,tuple)) or any(type(v) is not int for v in counts):
        raise ValueError('Expected integer hit counts after Q')
    if list(counts) == [0, 2]:
        return ['left']
    if list(counts) == [2, 0]:
        return ['right']
    raise ValueError('Incompatible post-Q counts for this prepared pair (right, left)')


def register_model(spec):
    """Read matter and verify the named transaction before opening the optical solver."""
    port = spec['port_register']
    saved = json.loads(verified_bytes(port['archive'], port['archive_sha256']))['full_steps']
    shell = runpy.run_path(str(HERE.parent / 'EXP-contact-shell-comparison/compare.py'))
    model = runpy.run_path(str(HERE.parent / 'EXP-contact-recoil/model.py'))
    prep = spec['preparation']
    initial = shell['prepare'](prep['word'], [tuple(p) for p in prep['carriers']])
    seams = [(initial.ring[a][0], initial.ring[b][0]) for a,b in prep['seams']]
    joined = {model['R']['join'](a,b) for a,b in seams}
    unchanged = {n for n,v in initial.ring} - {n for pair in seams for n in pair}
    tables = {'old':model['ARCHIVE']['shell'], 'absorption':model['absorption_shell']}
    receipts = {}
    for fixture in port['model_receipts']:
        key = fixture['archive_key']
        word = fixture['post_Q_word']
        if word != saved[key]['55']['word']:
            raise ValueError('Archived post-Q word differs')
        contact = model['contact'](initial, shell_for_cost=tables[key])
        if {n for n,v in contact.ring} != unchanged | joined:
            raise ValueError('The two named seams did not merge in one block')
        after = model['transport'](contact)
        if list(model['R']['word'](after.ring)) != word:
            raise ValueError('Replayed Q disagrees with the independent archived word')
        counts = [sum(bool(x & port[b]) for x in word) for b in ('bit_right','bit_left')]
        receipts[fixture['id']] = dict(named_input_seams=seams, phase=port['phase'],
                                      post_Q_word=word, counts_right_left=counts,
                                      direction=classify(counts)[0])
    return receipts


def optics(spec, switch, direction, coupled=True):
    jump = runpy.run_path(str(HERE.parent / 'EXP-source-jump-delay/jump.py'))
    setup = spec['delay_test']
    cuts = [float(Fraction(r)) for r in setup['receiver_cuts']]
    chi = float(Fraction(setup['chi']))
    before = float(Fraction(spec['preparation']['before_Rkk'])) if coupled else 0.
    after = float(Fraction(spec['port_register']['Rkk_by_direction'][direction])) if coupled else 0.
    s = float(switch)
    boundaries = sorted(set(cuts + ([s] if 0 < s < cuts[-1] else [])))
    zones = [(r, before if r <= s else after) for r in boundaries]
    solution = jump['DELAY']['CONTROL']['crossed_cuts'](zones, weyl=setup['W'])
    arrivals = {r:row['u'] for r,row in zip(boundaries,solution,strict=True)}
    detector = jump['DELAY']['read_detector'](arrivals,cuts,chi)
    exact = [jump['matched_cut'](r,s,before,after)[0] for r in cuts] if coupled else cuts
    j = (exact[2]-exact[1])/(exact[1]-exact[0])
    return dict(J=j, detector_J=detector['J'], delta_tau01=detector['tau1'],
                corrected_tau12=detector['corrected_second'],
                max_u_error=max(abs(arrivals[r]-t) for r,t in zip(cuts,exact,strict=True)),
                min_p=min(row['p'] for row in solution))


def score(prediction, measured):
    """Bounds for an independently measured, recoil-corrected J on the same trial."""
    if measured['trial'] != prediction['trial']:
        raise ValueError('Different prediction and measurement trial IDs')
    lo, hi = measured['J_bounds']
    if not all(math.isfinite(v) for v in (lo,hi)) or not 0 < lo <= hi:
        raise ValueError('Invalid positive interval for measured J')
    return {d:('compatible' if lo <= j <= hi else 'rejected')
            for d,j in prediction['J'].items()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast','deep'], default='deep')
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--trial', type=Path, help='trial ID, registered trigger and post-Q counts')
    modes.add_argument('--score', type=Path, nargs=2, metavar=('FORECAST','MEASUREMENT'))
    args = parser.parse_args()
    if args.score:
        forecast, measurement = (json.loads(p.read_bytes()) for p in args.score)
        print(json.dumps(score(forecast,measurement),indent=2))
        return True
    spec = json.loads(REGISTER.read_bytes())
    radius = trigger(spec['area_trigger'])
    area = radius**2
    if args.trial:
        trial = json.loads(args.trial.read_bytes())
        if set(trial) != {'trial','sheet','named_seams','phase','area_density','generator','counts_right_left'}:
            raise ValueError('Expected the trial ID, named seams, sheet, area, generator, phase and counts')
        if not isinstance(trial['trial'],str) or not trial['trial'].strip():
            raise ValueError('Missing trial identifier')
        if (trial['sheet'] != spec['area_trigger']['sheet'] or
            sorted(trial['named_seams']) != sorted(spec['preparation']['seams']) or
            trial['phase'] != spec['port_register']['phase'] or
            Fraction(str(trial['area_density'])) != area or
            trial['generator'] != spec['area_trigger']['generator_on_both_sides']):
            raise ValueError('Registration does not match the named event, cut, generator or Q phase')
        directions = classify(trial['counts_right_left'])
        print(json.dumps(dict(trial=trial['trial'], inputs=trial,
                              registration_sha256=hashlib.sha256(REGISTER.read_bytes()).hexdigest(),
                              J={d:optics(spec,radius,d)['J'] for d in directions}),indent=2))
        return True

    receipts = register_model(spec)
    forecasts = {key:optics(spec,radius,r['direction']) for key,r in receipts.items()}
    off = {key:optics(spec,radius,r['direction'],False) for key,r in receipts.items()}
    results = {r['direction']:forecasts[k] for k,r in receipts.items()}
    left, right = results['left'],results['right']
    delta = left['J'] - right['J']
    tolerance = spec['delay_test']['absolute_solver_tolerance']
    invalid_rejected = False
    try:
        classify([1,1])
    except ValueError:
        invalid_rejected = True
    candidates = {'trial':'numerical score control','J':{d:v['J'] for d,v in results.items()}}
    test_bounds = [left['J']-tolerance,left['J']+tolerance]
    verdict = score(candidates,dict(trial=candidates['trial'],J_bounds=test_bounds))
    checks = dict(
        independent_first_area_setting=area==Fraction(1,4) and
            radius not in [Fraction(x) for x in spec['delay_test']['receiver_cuts']],
        named_event_and_raw_ports=receipts['A']['counts_right_left']==[0,2]
            and receipts['B']['counts_right_left']==[2,0],
        missing_and_invalid_direction=classify(None)==['left','right'] and invalid_rejected,
        same_first_interval=left['delta_tau01']==right['delta_tau01'],
        two_optical_solutions=all(abs(v['detector_J']-v['J']) < tolerance
            and v['max_u_error'] < tolerance and v['min_p']>0 for v in [*forecasts.values(),*off.values()]),
        signed_prediction=delta>0 and left['corrected_tau12']>right['corrected_tau12'],
        coupling_off=off['A']['J']==off['B']['J'] and abs(off['A']['J']-1.2)<tolerance
            and off['A']['corrected_tau12']==off['B']['corrected_tau12'],
        separate_readout_scoring=verdict=={'left':'compatible','right':'rejected'})
    print(json.dumps(dict(assertions=checks,registration_sha256=hashlib.sha256(REGISTER.read_bytes()).hexdigest(),
          radius=str(radius),area_density=str(area),p_at_trigger=math.sqrt(1-3*float(area)/16),
          sheet=spec['area_trigger']['sheet'],generator_before_after=[spec['area_trigger']['generator_on_both_sides']]*2,
          qbar_before_after=[[[1,0],[0,1]]]*2,receipts=receipts,
          forecasts=forecasts,gravity_off=off,delta_J=delta,relative_J=delta/right['J'],
          independent_measurement=None,physical_table=None,dependencies={'scipy':scipy.__version__}),indent=2))
    return all(checks.values())


if __name__=='__main__':
    raise SystemExit(0 if main() else 1)
