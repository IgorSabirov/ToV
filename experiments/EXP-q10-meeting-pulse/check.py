"""Adjudicate the native reaction and compare a proposed lens with a decoupled pencil."""
import argparse
import json
import math
from fractions import Fraction
import numpy
import scipy

from native import history,body
from optics import run, Q_UNIT, R_BG


def compact(row):
    return dict(h=row['h'],phase=row['phase'],overlap=row['common'],
                word=row['reader']['word'],reader_carrier=row['reader']['carrier'],
                local_kk=row['reader']['plus_kk'],global_kk=row['global_kk'])


def audit_native():
    trajectories = {}
    report = {}
    for d in (2,3):
        for table in 'AB':
            for mode in ('native','cancel_j','add_a2'):
                rows,event = history(d,table,cancel=mode=='cancel_j',photon=mode=='add_a2')
                h,end = event['hit'],event['end']
                assert h==2*d-3
                expected_end = 2 if d==2 else (4 if mode=='add_a2' else 5)
                assert end==expected_end
                r = event['following_I']
                assert len(r['shell'])==1 and r['shell'][0]['cost']==(-1 if d==2 else 1)
                out = [(n['word'],n['carrier']) for n in r['post']]
                if d==2:
                    if mode=='add_a2':
                        expected = [(13,None),(2,(3,2))] if table=='A' else [(5,None),(6,(3,0))]
                    else:
                        expected = [(5,None),(2,(3,-1 if mode=='cancel_j' else 0))]
                elif mode=='add_a2':
                    expected = [(1,None),(2,(4,1))]
                else:
                    expected = [(3,(3,-1 if mode=='cancel_j' else 0))]
                assert out==expected
                if mode=='native':
                    right_on = [row['h'] for row in rows if row['reader']['right']]
                    assert right_on==(list(range(2,12)) if d==2 else list(range(18,22)))
                    trajectories[d,table] = (rows,event)
                amplitude = body(*rows[h]['source']['carrier'])
                if mode!='add_a2':
                    expected_a = ((Fraction(9,64),Fraction(1,4)) if d==2 else (Fraction(3,16),Fraction(1,3)))
                    assert amplitude==expected_a[mode=='cancel_j']
                report[f'{d}_{table}_{mode}'] = dict(first=event,carrier_kk_at_hit=str(amplitude),
                    trace=[compact(row) for row in rows])
    for d in (2,3):
        assert trajectories[d,'A']==trajectories[d,'B']
    return trajectories,report


def main(profile):
    trajectories, report = audit_native()
    output = {}
    error = 0.
    for d in (2,3):
        for iq in (1.,0.125):
            rows,event = trajectories[d,'A']
            key = f'd{d}_iq{iq}'
            off,on = [run(rows,event,iq,g) for g in (0,1)]
            output[key] = [off,on]
            assert off['first_pulse']['on']==on['first_pulse']['on']
            pulse = on['first_pulse']
            width = pulse['off']['u']-pulse['on']['u']
            assert abs(width-Q_UNIT*(iq if d==2 else 1+iq))<1e-13
            assert pulse['off']['area']<off['first_pulse']['off']['area']
            error = max(error,off['max_two_solver_difference'],on['max_two_solver_difference'])
            for radius,rec in on['receiver'].items():
                neutral = off['receiver'][radius]
                assert rec is not None and neutral is not None
                if d==3 and iq==1 and radius=='1.1':
                    assert rec==neutral
                else:
                    assert abs(rec['D_over_C']-neutral['D_over_C'])>1e-5
    # Varying the restored source momentum must matter to an enabled lens.
    if profile=='deep':
        for d in (2,3):
            rows,event=history(d,'B',cancel=True)
            ctrl=run(rows,event,0.125,1)
            base=output[f'd{d}_iq0.125'][1]
            assert ctrl['first_pulse']['on']==base['first_pulse']['on']
            assert ctrl['first_pulse']['off']['area']<base['first_pulse']['off']['area']
            output[f'cancel_d{d}'] = ctrl
            error=max(error,ctrl['max_two_solver_difference'])
    f=math.sqrt(R_BG/2)
    print(json.dumps(dict(assertions=dict(native_reaction_and_shells=True,local_global_sum=True,
                         one_quantum_control=True,duration_and_readout_history=True,
                         same_onset_distinct_response=True,late_generator_control=True,
                         exact_ODE_receiver_crosscheck=error<1e-9),
                         max_error=error,profile=profile,native=report,optical=output,
                         last_cut_clock_threshold={str(r):math.asin(r*f)/(f*Q_UNIT)-2 for r in (1.10,1.60)},
                         measurements=dict(physical_area=None,physical_ticks=None),
                         dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__}),
                     indent=2,ensure_ascii=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    main(parser.parse_args().profile)
