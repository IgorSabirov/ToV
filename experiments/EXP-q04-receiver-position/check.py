"""Compare clock-only position estimates to previously committed targets."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import random
import subprocess
import sys
import numpy
import scipy

HERE = Path(__file__).resolve().parent
BASELINE = Path('results/RUN-20261130-121e3f1a1382/stdout.txt')


def process(script, data):
    return json.loads(subprocess.check_output([sys.executable,'-I',str(HERE/script)],
                                             input=json.dumps(data).encode()))


def run(profile):
    spec = json.loads((HERE/'lock.json').read_text())
    reference = json.loads(BASELINE.read_text())['q10_input']['named_cut_momentum']
    rate = spec['ticks_per_time_unit']
    rates = (rate,) if profile=='fast' else (256,rate,4096)
    origins = (0,) if profile=='fast' else (0,0.75)
    treatments = [(channel,tag,origin,hz) for channel in ('b2','off','a2')
                  for tag in 'ABC' for origin in origins for hz in rates]
    trials = [dict(channel=ch,p=spec['preparations'][tag],origin=x,clock_rate=hz)
              for ch,tag,x,hz in treatments]
    acquisition = process('capture.py',dict(rest_energy=spec['rest_energy_over_h'],
        stations=spec['station_positions'], strobe_times=spec['strobe_lab_times'], trials=trials))
    # Reader gets a shuffled batch of anonymous two-strobe packets via stdin.
    ordering = list(range(len(trials)))
    random.Random(72).shuffle(ordering)
    decoded = process('read_positions.py',[acquisition[i]['station_packet'] for i in ordering])
    by_trial = dict(zip(ordering,decoded,strict=True))
    checks = dict(q04_preparations=reference['order']==list('ABC') and reference['first_Q_sum']==[4,4,4])
    rows = []
    max_balance = 0.
    for i,(ch,tag,origin,hz) in enumerate(treatments):
        observed = by_trial[i]
        capture = acquisition[i]
        expected = Fraction(spec['predicted_dx'][ch][tag])
        error = Fraction(observed['dx'])-expected
        max_balance = max(max_balance,*map(abs,capture['audit']['total_residuals']))
        t1,t2 = spec['strobe_lab_times']
        gain = expected / (t2-t1)
        bound_x = Fraction(spec['max_abs_displacement_error'])*rate/hz
        bound_t = Fraction(spec['max_abs_lab_interval_error'])*rate/hz
        time_error = abs(Fraction(observed['dt'])-(t2-t1))
        valid = abs(error) <= bound_x and time_error <= bound_t
        for (t,x),event_time in zip(observed['events'],(t1,t2),strict=True):
            valid &= abs(Fraction(x)-(Fraction(origin)+gain*event_time)) <= bound_x/2
            valid &= abs(Fraction(t)-event_time) <= bound_t/2
        rows.append(dict(channel=ch,preparation=tag,origin=origin,hz=hz,within_bound=bool(valid),
                         prediction=str(expected),error=str(error),**observed,
                         stamps=capture['station_packet']['ticks'],audit=capture['audit']))
    checks['both_positions_and_differences_within_clock_resolution']=all(r['within_bound'] for r in rows)
    checks['ring_plus_target_energy_and_momentum']=max_balance<1e-10
    primary = [r for r in rows if r['hz']==rate and r['origin']==0]
    grouped = {ch:[r for r in primary if r['channel']==ch] for ch in ('b2','off','a2')}
    checks['native_left_quanta']=[r['audit']['absorbed'] for r in grouped['b2']]==[[1,-1],[0,0],[1,-1]]
    checks['indistinguishable_primary_inputs']=(
        grouped['b2'][0]['stamps']==grouped['b2'][2]['stamps'] and
        grouped['b2'][1]['stamps']==grouped['off'][1]['stamps'])
    checks['native_right_quanta']=all(r['audit']['absorbed']==[1,1] for r in grouped['a2'])
    checks['disabled_receiver']=all(r['audit']['absorbed']==[0,0] and r['dx']=='0' for r in grouped['off'])
    checks['station_packets_blind']=all(set(r['station_packet'])=={'station_positions','ticks_per_time_unit','ticks'}
                                       for r in acquisition)
    checks['right_control_opposite_left']=Fraction(grouped['a2'][0]['dx'])==-Fraction(grouped['b2'][0]['dx'])>0
    receipt = dict(order=list('ABC'), lab_strobes=[t1,t2], ticks_per_time_unit=rate,
                   positions=[[event[1] for event in r['events']] for r in grouped['b2']],
                   observed_dx=[r['dx'] for r in grouped['b2']], right_control_dx=[r['dx'] for r in grouped['a2']],
                   off_dx=[r['dx'] for r in grouped['off']], tolerance=str(Fraction(1,rate)),
                   units='model c times one lab time unit', physical_pressure=None)
    return dict(assertions=checks,q10_input=dict(receiver_displacement=receipt),
                max_balance_error=max_balance,trial_count=len(rows),primary=primary,
                refinement=[{k:r[k] for k in ('channel','preparation','origin','hz','stamps','events','dx','error','within_bound')}
                            for r in rows if r not in primary],
                dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__})


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    result=run(parser.parse_args().profile)
    print(json.dumps(result,indent=2,allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
