"""Verify the locked forecasts against independent synthetic clock records."""
import argparse
from collections import Counter
from itertools import product
import json
import math
from pathlib import Path

import numpy
import scipy

from calibration import ARCHIVE, area_records
from forecast import calibrated, forecasts
from instrument import TRIALS, synthetic_receipts
from readout import classify

HERE = Path(__file__).resolve().parent
STEPS = {'fine': .00001, 'coarse': .01}


def ticks(stamps, step, phase):
    return [13027+math.floor(t/step+phase+.5) for t in stamps]


def phase_classes(stamps, step, ratios):
    # floor is right-continuous. Only at these four phases can a tick change.
    edges = sorted({0., 1., *((.5 - t/step) % 1 for t in stamps)})
    return sorted({tuple(classify(ticks(stamps,step,(l+r)/2),ratios)['compatible'])
                   for l,r in zip(edges, edges[1:])})


def audit_stages():
    native = json.loads(ARCHIVE.read_text())['native']
    for d,hit,end in ((2,1,2), (3,3,5)):
        for table in 'AB':
            log = native[f'{d}_{table}_native']
            trace = log['trace']
            assert [a['h'] for a in trace[:end+1] if a['overlap']] == list(range(hit,end))
            assert log['carrier_kk_at_hit'] == ('9/64' if d == 2 else '3/16')
            if d == 3:
                assert next(a['h'] for a in trace[end:] if a['overlap']) == 17


def run(profile):
    audit_stages()
    areas = json.loads((HERE/'areas.json').read_text())
    locked = json.loads((HERE/'forecasts.json').read_text())
    for case, values in area_records().items():
        assert max(abs(a-b) for a,b in zip(values,areas[case],strict=True)) < 1e-11
    rederived = forecasts(areas)
    raw, truth, max_stamp_error, max_lock_error = {}, {}, 0., 0.
    decisions = {}
    for case, trials in TRIALS.items():
        for shape, row in rederived[case].items():
            saved = locked[case][shape]
            diffs = [abs(saved[k]-row[k]) for k in ('i','q','lambda')]
            for win, v in row['windows'].items():
                s = saved['windows'][win]
                diffs.extend(abs(a-b) for a,b in zip(s['stamps'],v['stamps'],strict=True))
                diffs.append(abs(s['D_over_C']-v['D_over_C']))
            max_lock_error = max(max_lock_error,*diffs)
        for code, shape in trials.items():
            windows = synthetic_receipts(case,shape)
            truth[code] = shape
            for win, stamps in windows.items():
                pred = locked[case][shape]['windows'][win]['stamps']
                max_stamp_error = max(max_stamp_error,*(abs(a-b) for a,b in zip(stamps,pred,strict=True)))
                ratios = {s: v['windows'][win]['D_over_C'] for s,v in locked[case].items()}
                experiment = f'{case}/{win}'
                for resolution,step in STEPS.items():
                    key = f'{experiment}/{resolution}'
                    four = ticks(stamps,step,.375)
                    result = classify(four,ratios)
                    raw.setdefault(code,{})[f'{win}/{resolution}'] = dict(ticks=four,**result)
                    choices = result['compatible']
                    assert shape in choices
                    if case == 'null' or win == '1.1':
                        assert len(choices) == 3
                    elif resolution == 'fine':
                        assert choices == [shape]
                    if profile == 'deep':
                        outcomes = phase_classes(stamps,step,ratios)
                        assert all(shape in group for group in outcomes)
                        if resolution == 'fine' and case != 'null' and win == '1.6':
                            assert outcomes == [(shape,)]
                        raw[code][f'{win}/{resolution}']['all_phase_classes'] = outcomes
                    decisions.setdefault(key,Counter())[len(choices)] += 1
                if case == 'reference' and shape == 'full' and win == '1.6':
                    damaged = ticks([*stamps[:3], stamps[3]+.4],STEPS['fine'],.375)
                    fault = dict(ticks=damaged,**classify(damaged,ratios))
                    assert fault['compatible'] == []
    assert max_lock_error < 1e-9 and max_stamp_error < 1e-9
    sensitivity = {}
    if profile == 'deep':
        for case in ('reference','second'):
            sensitivity[case] = {}
            for shape, ref in locked[case].items():
                variants = []
                for offsets in product((-.0001,0.,.0001),repeat=3):
                    altered = [a+e for a,e in zip(areas[case], offsets,strict=True)]
                    variants.append(calibrated(altered,shape)['windows']['1.6']['D_over_C'])
                sensitivity[case][shape] = [min(variants),max(variants)]
    print(json.dumps(dict(assertions=dict(replayed_named_bounds=True,area_only_lock=True,
            separate_ODE_and_clock=True,fine_active_identified=True,null_and_early_controls=True,
            damaged_record_rejected=True), profile=profile, areas=areas, step_in_model_units=STEPS,
            raw_synthetic=raw, synthetic_source_key=truth, classification_counts_by_set_size=decisions,
            shifted_fourth_control=fault, tested_area_grid=sensitivity, max_stamp_error=max_stamp_error,
            max_lock_error=max_lock_error, physical_areas=None,physical_ticks=None,
            dependencies=dict(numpy=numpy.__version__, scipy=scipy.__version__)),indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',required=True,choices=['deep','fast'])
    run(parser.parse_args().profile)
