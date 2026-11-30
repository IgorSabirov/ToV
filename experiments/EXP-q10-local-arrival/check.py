"""Check the prospective crossing, interventions and local-detector census."""
import argparse
from collections import Counter
from itertools import product
from pathlib import Path
import json
import math
import numpy
import scipy

from arrival import TABLES, trace


def setup(distance, masks):
    left = 4-distance
    right = 4
    word = [1]*6
    for start, mask in zip((left,right),masks,strict=True):
        word[start] = 1 | ((mask & 3) << 2)
        word[start+1] = 2 | (mask & 12)
    return word,left,right


def local_hit(history):
    return next((step['h'] for step in history if step['stage']=='Q' and step['at_reader'][0] & 2),None)


def rename_tree(n):
    return ('atom',17-5*n[1]) if n[0]=='atom' else (n[0],*(rename_tree(child) for child in n[1:]))


def core(cal):
    traces = []
    covariant = 0
    for mask, distance, branch, reverse in product((1,5),(2,3),TABLES,(False,True)):
        word, left, right = setup(distance,(mask,mask))
        sender, reader = (right+1,left) if reverse else (left+1,right)
        h, baseline = trace(word,sender,reader,branch)
        expected = 3 if distance==3 else (5 if reverse else 1)
        assert h == expected == local_hit(baseline)
        for rotation in range(6):
            for rename in (False,True):
                other, hist = trace(word,sender,reader,branch,rotation=rotation,rename=rename)
                want = [{**row,'sender':rename_tree(row['sender']),'reader':rename_tree(row['reader'])}
                        for row in baseline] if rename else baseline
                assert other==h and hist==want
                covariant += 1
        rec = dict(mask=mask,distance=distance,direction='reverse' if reverse else 'forward',
                   table=branch,first=h,stage=baseline[h]['stage'],number_Q=baseline[h]['q_count'],
                   local_first=local_hit(baseline),trace=baseline)
        if mask==1:
            hh, ctrl = trace(word,sender,reader,branch,cancel=True)
            assert hh==h and local_hit(ctrl)==h
            diverged = next(i for i,(a,b) in enumerate(zip(baseline,ctrl,strict=True))
                            if a['at_reader'] != b['at_reader'])
            assert diverged==h
            for a,b in zip(baseline,ctrl,strict=True):
                assert a['sender']==b['sender'] and a['reader']==b['reader']
            nominal = baseline[h]['at_reader'][1]
            muted = ctrl[h]['at_reader'][1]
            assert nominal[0]==muted[0] and nominal[1]-muted[1]==1
            rec.update(control=ctrl,first_local_difference=diverged)
            if distance==3:
                assert [r['Tkk'] for r in baseline]==['9/32','9/32','3/8','3/8']
            if not reverse:
                expected_ref = (cal['table_A_and_B']['d2_masks_11']['first_half'] if distance==2
                                else cal['heldout_before_trace']['d3_masks_11']['first_half'])
                assert expected_ref==h
        traces.append(rec)
    return traces,covariant


def census(profile):
    totals = Counter()
    groups = {}
    failures = []
    impulses = range(-2,3) if profile=='deep' else (-1,0,1)
    for d, a, b, j, k, branch, rev in product((2,3),(1,3,5,7),(1,3,5,7),
                                             impulses,impulses,TABLES,(False,True)):
        word,l,r = setup(d,(a,b))
        sender, reader = (r+1,l) if rev else (l+1,r)
        h,hist = trace(word,sender,reader,branch,momenta=(j,k),require_joins=True)
        group = groups.setdefault(f'd{d}/'+('rev' if rev else 'fwd'),Counter())
        if not hist:
            outcome = 'launch_veto'
        else:
            local = local_hit(hist)
            if h is None or local is None:
                outcome = 'unresolved_or_missing'
            elif local < h:
                outcome = 'early'
            elif local > h:
                outcome = 'late'
            else:
                outcome = 'same_event'
            if outcome!='same_event' and len(failures)<10:
                failures.append(dict(d=d,masks=[a,b],j=[j,k],table=branch,reverse=rev,identity=h,local=local))
            if h is not None:
                oriented = (6-d) if rev else d
                assert hist[0]['forward_gap'] == oriented-1
                for old,new in zip(hist[:h],hist[1:h+1]):
                    assert new['forward_gap']==old['forward_gap']-(new['stage']=='Q')
                group['identity_h'+str(h)] += 1
        group[outcome] += 1
        totals[outcome] += 1
    assert sum(totals.values())==2*16*len(impulses)**2*2*2
    assert totals['same_event'] + totals['launch_veto'] == sum(totals.values())
    return dict(counts=totals,by_direction=groups,first_failures=failures)


def main(profile):
    cal = json.loads(Path(__file__).with_name('CALIBRATION.json').read_text())
    rows, n_cov = core(cal)
    broad = census(profile)
    f = math.sqrt(3/16)
    u0 = math.asin(0.5*f)/f
    assert abs(u0-cal['optical_anchor']['u0'])<1e-14
    result = dict(assertions=dict(two_edge_calibration=True,heldout_three_edge=True,rotation_renaming=True,
                                  counterfactual_difference_at_crossing=True,temporary_source=True,
                                  local_sensor_on_every_accepted_case=True,verified_gap_recurrence=True),
                  profile=profile,core=rows,rotation_renaming_checks=n_cov,census=broad,
                  optical_anchor=u0,old_radius_law_affine_ratio=math.asin(0.75*f)/(f*u0),
                  no_measured_optical_event=True,dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__})
    print(json.dumps(result,indent=2,ensure_ascii=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    main(parser.parse_args().profile)
