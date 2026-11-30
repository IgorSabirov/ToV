"""One named contact and receiver in several longitudinal Lorentz frames."""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np
import scipy

from axis import ETA, K, REST, SEPARATION, W, boost, dot, matrix, projection, trial
from seams import audit_orders, preparation

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TOL = 1e-10
ARCHIVE = ROOT / 'results/RUN-20261130-ace22f66d754/stdout.txt'
REGISTRATION = HERE.parent / 'EXP-registered-contact/registration.json'


def tensor_readings(src, b):
    transform = boost(b)
    mat = transform @ matrix(src) @ transform.T
    k, w = transform @ K, transform @ W
    mixed = mat @ ETA
    return dict(components=[mat[0, 0], mat[0, 1], mat[1, 1]],
                trace=float(np.trace(mixed)), square=float(np.trace(mixed @ mixed)),
                eigen=sorted([*np.linalg.eigvals(mixed), 0., 0.]),
                Tkk=projection(mat, k), Tww=projection(mat, w), omega=-dot(w, k))


def main(profile):
    spec = json.loads(REGISTRATION.read_text())
    src, words = preparation(spec['preparation'])
    delay = spec['delay_test']
    settings = dict(radii=list(map(lambda s: float(Fraction(s)), delay['receiver_cuts'])),
                    chi=float(Fraction(delay['chi'])), switch_radius=0.5)
    a, f, d = map(float, src['A'])
    landau = 2*f/(a+d+math.sqrt((a+d)**2-4*f*f))
    tick = boost(-landau) @ REST
    speeds = {-.5, 0., .5, landau}
    if profile == 'deep':
        speeds.update(i/20 for i in range(-18, 19))
    reference = {(key, g):trial(0., src, key, settings, gravity=g)
                 for key in words for g in (False, True)}
    errors = {s:0. for s in ('events', 'intervals', 'J', 'source', 'switch_radius',
                               'seam_time_difference', 'landau_tick', 'mass', 'slopes')}
    readouts, logs = [], {}
    min_slope = math.inf
    for b in sorted(speeds):
        def record(name, *residuals):
            errors[name] = max(errors[name], *(abs(v) for v in residuals))

        inv = boost(-b)
        moving_tick = boost(b) @ tick
        record('landau_tick', dot(moving_tick, moving_tick)+1)
        for name, s in src.items():
            observed, base = tensor_readings(s, b), tensor_readings(s, 0.)
            for quantity in ('trace', 'square', 'eigen', 'Tkk', 'Tww', 'omega'):
                record('source', float(np.max(np.abs(np.subtract(observed[quantity], base[quantity])))))
        if b in (0., .5, landau):
            readouts.append(dict(b=b, tensor_A=tensor_readings(src['A'], b),
                                 tick= moving_tick.tolist()))
        for (key, g), base in reference.items():
            row = trial(b, src, key, settings, gravity=g)
            events = row['events']
            for label, point in events.items():
                record('events', *np.subtract(inv @ point, base['events'][label]))
            record('intervals', *np.subtract(row['tau'], base['tau']))
            record('J', row['J']-base['J'])
            record('slopes', *np.subtract(row['slopes'], base['slopes']))
            record('mass', row['final_mass']-math.sqrt(1+2*settings['chi']))
            record('switch_radius', row['switch_rho']-settings['switch_radius'])
            dt = events['I(4,5)'][0]-events['I(2,3)'][0]
            record('seam_time_difference', dt+b*boost(b)[0,0]*SEPARATION)
            min_slope = min(min_slope, *row['slopes'])
            if g and b in (-.5, 0., .5, landau):
                logs[f'{key}@{b:.12g}'] = row
    anchor = reference['A', True]
    reset_near, reset_far = [trial(.5, src, 'A', settings, reset=i) for i in (0, 1)]
    half = logs['A@0.5']
    wrong_clock = trial(0., src, 'A', settings, receiver=REST)
    shifted_far = np.subtract(reset_near['events']['I(4,5)'], half['events']['I(4,5)'])
    half_tensor = tensor_readings(src['A'], .5)
    wrong_k = half_tensor['components'][0]-2*half_tensor['components'][1]+half_tensor['components'][2]
    controls = dict(reset_k_ratio=wrong_k/half_tensor['Tkk'],
                    reset_through_near=dict(J=reset_near['J'], far_event_shift=shifted_far.tolist()),
                    reset_through_far=dict(J=reset_far['J'], rho=reset_far['switch_rho']),
                    different_receiver_tau01=wrong_clock['tau'][0])
    orders = audit_orders()
    # Only now read the independent, already published interval predictions.
    past = json.loads(ARCHIVE.read_text())
    archive_error = 0.
    for (key, g), row in reference.items():
        old = past['forecasts' if g else 'gravity_off'][key]
        archive_error = max(archive_error, abs(row['J']-old['J']), abs(row['tau'][0]-old['delta_tau01']),
                            abs(row['tau'][1]/math.sqrt(1+2*settings['chi'])-old['corrected_tau12']))
    tensor = tensor_readings(src['A'], 0.)
    veto = orders['veto_control']
    checks = dict(
        original_preparation=words == {item['id']:item['post_Q_word'] for item in spec['port_register']['model_receipts']}
            and {k:v[0]-2*v[1]+v[2] for k,v in src.items()} ==
                {'before':Fraction(3,8), 'A':Fraction(17,32), 'B':Fraction(9,32)},
        exact_A=(src['A']==(Fraction(5,8), Fraction(1,4), Fraction(13,32))
                 and tensor['trace']==-7/32 and tensor['square']==441/1024),
        flow_sign=(tensor['components'][1]>0 and abs(tensor_readings(src['A'],landau)['components'][1])<TOL
                   and half_tensor['components'][1]<0),
        all_frames=all(v<TOL for v in errors.values()) and min_slope>0,
        transported_receiver=archive_error<TOL,
        gravity_off=all(abs(reference[key,False]['J']-1.2)<TOL for key in words),
        wrong_ray=abs(controls['reset_k_ratio']-3)<TOL,
        far_reset_changes_delay=abs(reset_far['J']-anchor['J'])>TOL
                                and abs(reset_far['switch_rho']-.5)>TOL,
        near_reset_changes_far_event=abs(reset_near['J']-anchor['J'])<TOL and abs(shifted_far[0])>TOL,
        receiver_substitution=abs(wrong_clock['tau'][0]/anchor['tau'][0]-math.sqrt(2))<TOL,
        shared_gate=all(orders[key]['orders']==800 and orders[key]['mismatches']==0 for key in words)
                    and [orders[key]['accepted'] for key in ('A','B')]==[324,400],
        independent_gate=(veto['local_length'],veto['native_length'])==(5,6)
                and veto['partial_joins']==[('v',('atom',2),('atom',3))])
    print(json.dumps(dict(assertions={k:bool(v) for k,v in checks.items()}, boosts=sorted(speeds),
                          words=words, source_tx={k:[str(x) for x in v] for k,v in src.items()},
                          max_abs_error=errors, archive_max_error=archive_error, min_cut_slope=min_slope,
                          tensor_and_tick=readouts, event_logs=logs, negative_controls=controls,
                          discrete=orders, physical_trial=None,
                          dependencies={'numpy':np.__version__,'scipy':scipy.__version__}),
                     ensure_ascii=False, indent=2, allow_nan=False))
    return all(checks.values())


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
