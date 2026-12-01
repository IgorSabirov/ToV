"""Capture two adjacent cells at the actual post-I events of the active R130 triple."""
import argparse
from copy import deepcopy
import hashlib
import importlib.util
from itertools import combinations
import json
import math
from pathlib import Path

from transport import native_neighbours, capture, arrival_ruler
from readout import read, unit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def load_module(name, filename):
    spec = importlib.util.spec_from_file_location(name, HERE.parent/filename)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


native = load_module('registered_reunion', 'EXP-q04-named-cut-tail/check.py')
cycle = load_module('cycle_gram', 'EXP-space-ring-gram/check.py')
NORMAL = (1,2,1)
CLOSED = (0,4,0)
DEFORMED = (1,6,1)


def switched_weights(snapshot):
    # The added readout wires are armed by the separated b2 and a2 sources.
    radiation = native.radiation_pattern(snapshot)
    return (NORMAL, NORMAL if 8 in radiation else CLOSED, NORMAL if 4 in radiation else CLOSED)


def control_packets(steps, scale, primary):
    variants = dict(no_y=(NORMAL,CLOSED,NORMAL),no_z=(NORMAL,NORMAL,CLOSED),
                    native_axis=(NORMAL,CLOSED,CLOSED),slower_y=(NORMAL,DEFORMED,NORMAL))
    packets = {k:capture(steps,weights) for k,weights in variants.items()}
    bad_face = deepcopy(primary)
    bad_face['second']['XY'][1] += 1
    bad_cross = deepcopy(primary)
    bad_cross['cross'][1] *= 2
    packets.update(altered_common_edge=bad_face,altered_cross=bad_cross)
    return {k:dict(raw=p, read=read(p,scale)) for k,p in packets.items()}


def series(depth, labels=(0,1,2), rotation=0):
    R = native.R
    initial = tuple((('atom',label),v) for label,v in zip(labels,(1,2,12)))
    ring = initial[rotation:]+initial[:rotation]
    atom = initial[2][0]
    clock = native.ReunionClock()
    releases = 0
    elapsed = 0.
    journal, classes = [], {}
    scale = None
    for j in range(depth+1):
        middle = R['interact'](ring,(1,-1))
        clock.observe(native.radiation_pattern(middle))
        right, = (u for u,s in middle if s==4)
        prefix = native.address(right,atom)
        if prefix != '1'+'0'*j:
            raise ValueError('Lost the named a2 event')
        steps = native_neighbours(R, middle, right)
        weights = switched_weights(middle)
        raw = capture(steps,weights)
        if scale is None:
            scale = unit(raw['calibration'])
        view = read(raw,scale)
        digest = hashlib.sha256(json.dumps(raw,sort_keys=True).encode()).hexdigest()
        nxt = R['transport'](middle,2)
        if digest not in classes:
            controls = control_packets(steps,scale,raw)
            joined, = (u for u,s in nxt if s==12)
            after = capture(native_neighbours(R,nxt,joined),switched_weights(nxt))
            controls['after_reunion'] = dict(raw=after, read=read(after,scale))
            classes[digest] = dict(raw=raw,read=view,controls=controls,
                                   first_arrivals=arrival_ruler(steps,(True,True,True)),
                                   one_line_arrivals=arrival_ruler(steps,(True,False,False)))
        journal.append(dict(index=j,a2_prefix=prefix,reunions=clock.count,releases=releases,
                            oscillator_tick=math.floor(elapsed*native.RATE),
                            packet_sha256=digest,cell_pair_volume=view['volume']))
        if j < depth:
            for snapshot,label in [(middle,4),(nxt,12)]:
                e = native.field(snapshot,label)
                elapsed += native.discharge(e,native.DEVICE_GAIN,1/2048)
                releases += 1
            clock.observe(native.radiation_pattern(nxt))
            ring = nxt
    return dict(calibration=scale,classes=classes,journal=journal)


def run(profile):
    depth = {'fast':6,'deep':64}[profile]
    data = series(depth)
    classes = list(data['classes'].values())
    p = classes[0]
    g = p['read']
    controls = p['controls']
    rows = data['journal']
    outcomes = {k:s['read']['outcome'] for k,s in controls.items()}
    # Compare with the electronic clock captured before this apparatus was added.
    prior = json.loads((ROOT/'results/RUN-20261201-f9b940eca701/stdout.txt').read_text())
    earlier = {s['t']:s['electronic_mark'] for s in prior['active']['samples']}
    matched = [r['index'] for r in rows if r['index'] in earlier and r['oscillator_tick']==earlier[r['index']]]
    native_inertia = [cycle.exact_inertia(cycle.twice_gram_from_cycle(6,x))
                      for x in combinations(range(6),4)]
    checks = dict(
        same_named_readout_each_cut=len(classes)==1 and len(rows)==depth+1,
        separate_reunion_release_counters=all(r['reunions']==i and r['releases']==2*i for i,r in enumerate(rows)),
        original_clock_marks=matched==[i for i in sorted(earlier) if i<=depth],
        identical_shared_lengths=g['face_squared']==[2.,2.,2.],
        heldout_cross_excludes_fold=math.isclose(g['squared_cross'],3.) and
            math.isclose(g['same_side_prediction'],1/3) and math.isclose(g['opposite_side_prediction'],3.),
        positive_volumes=all(math.isclose(v,w) for v,w in zip(g['cell_volumes'],(1/6,1/3))),
        adjacent_sum_and_no_contraction=all(math.isclose(r['cell_pair_volume'],.5) for r in rows),
        disabled_links_unreachable=all(outcomes[k]=='unreachable' for k in ('native_axis','no_z','no_y')),
        material_gate_after_reunion=outcomes['after_reunion']=='unreachable',
        deformed_without_recalibrating=outcomes['slower_y']=='two_cells' and
            math.isclose(controls['slower_y']['read']['volume'], math.sqrt(math.log2(6))/2),
        disputed_face_rejected=outcomes['altered_common_edge']=='different_face',
        wrong_tenth_reading_rejected=outcomes['altered_cross']=='opposition_unverified',
        native_short_arc_positive_count=sum(x==(3,0,0) for x in native_inertia)==0,
    )
    travel = p['first_arrivals']
    checks['independent_first_arrival_face_degenerate'] = (
        travel['OX']==travel['OY']==travel['OZ']==1 and
        travel['XY']==travel['YZ']==travel['XZ']==2 and travel['OW']==3
        and all(travel[k]==2 for k in ('WX','WY','WZ')))
    checks['native_first_arrival_transverse_absent'] = (
        p['one_line_arrivals']['OX']==1 and
        all(p['one_line_arrivals'][k] is None for k in ('OY','OZ','OW')))
    if profile=='deep':
        rotated = series(depth,labels=(39,11,71),rotation=2)
        checks['covariant_under_rotation_and_atom_names'] = rotated==data
    return dict(assertions=checks,profile=profile,**data,prior_clock_matching_indices=matched,
                native_quadruples=(depth+1)*len(native_inertia),
                intrinsic_positive_tetrahedra=(depth+1)*native_inertia.count((3,0,0)),
                full_shell_volume=None, independent_areal_radius=None)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    result=run(parser.parse_args().profile)
    print(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
