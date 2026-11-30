"""Trace the silent contact stage and jointly score existing model area and clock records."""
import argparse
from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
PROFILE = ROOT/'experiments/EXP-q10-profile-readout'
sys.path[:0] = [str(ROOT/'experiments/EXP-q10-local-arrival'), str(PROFILE)]
from arrival import State, TABLES, contact, owners_at_I, owners_at_Q, prepare, transport
from readout import classify


def read(path):
    return json.loads(path.read_text())


def from_reader(state, sender, reader):
    j = next(j for j,(name,_) in enumerate(state.ring) if name == reader[0])
    sites = state.ring[j:]+state.ring[:j]
    return (tuple((name,word,state.carriers.get(name)) for name,word in sites),sender,reader)


def trace(distance, table, offset, relabel, added):
    word = [1]*6
    for j in (4-distance,4):
        word[j:j+2] = [5,2]
    init = prepare(word,[(3,0)]*2)
    names = {n:(('atom',19-7*n[1]) if relabel else n) for n,_ in init.ring}
    sender = (names[init.ring[5-distance][0]],2)
    reader = (names[init.ring[4][0]],1)
    cyclic = init.ring[offset:]+init.ring[:offset]
    state = State(tuple((names[n],w) for n,w in cyclic),{names[n]:v for n,v in init.carriers.items()})
    hit = 2*distance-3
    snapshots = []
    states = []
    for h in range(hit+3):
        if h%2 == 0:
            next_state = contact(state,shell_for_cost=TABLES[table])
            owners = owners_at_I(state,next_state)
        else:
            next_state = transport(state)
            owners = owners_at_Q(state,next_state)
        assert state.totals() == next_state.totals()
        sender,reader = owners[sender],owners[reader]
        if added and h == hit:
            assert sender[0] == reader[0] and not dict(next_state.ring)[reader[0]] & 4
            ring = tuple((n,w|4 if n==reader[0] else w) for n,w in next_state.ring)
            next_state = State(ring,next_state.carriers.copy())
        snapshots.append(from_reader(next_state,sender,reader))
        states.append(next_state)
        state = next_state
    common = [s[1][0] == s[2][0] for s in snapshots]
    assert common.index(True) == hit
    unchanged = snapshots[hit] == snapshots[hit+1]
    assert states[hit].same(states[hit+1]) == unchanged
    if distance == 3 and not added:
        assert unchanged and common[hit:hit+3] == [True,True,False]
        assert snapshots[hit-1] != snapshots[hit] and snapshots[hit+1] != snapshots[hit+2]
    else:
        assert not unchanged and not common[hit+1]
    return unchanged, snapshots[hit:hit+3]


def clock_from_onsets(area2,area3):
    # The +x pencil evolves in the common background before each first encounter.
    f = math.sqrt(3/16)
    q, far_on = (math.asin(f*math.sqrt(a))/f for a in (area2,area3))
    return q, far_on/q-2


def joint(area,area_error,ticks,rows):
    # Synthetic controls use the exact frozen forecasts and nearest-tick rounding.
    clock = classify(ticks,{k:v['D_over_C'] for k,v in rows.items()})
    by_area = sorted(k for k,v in rows.items() if abs(v['area_off']-area) <= area_error)
    return dict(area_compatible=by_area,clock_interval=clock['D_over_C_interval'],
                clock_compatible=clock['compatible'],joint=sorted(set(by_area)&set(clock['compatible'])))


def compare_archives():
    archive = read(ROOT/'results/RUN-20261130-fe055dbb1d65/stdout.txt')['optical']
    fine = read(ROOT/'results/RUN-20261130-b0d391119da4/stdout.txt')
    extra = read(PROFILE/'one_eighth.json')
    forecasts = read(PROFILE/'transfer.json')['cases']
    assert fine['synthetic_source_key']['M2'] == 'full'
    observations = []
    for setting in ('1.0','0.125'):
        far = archive['d3_iq'+setting][1]['first_pulse']
        near = archive['d2_iq'+setting][1]['first_pulse']
        q,ratio = clock_from_onsets(near['on']['area'],far['on']['area'])
        assert abs(ratio-float(setting)) < 1e-12
        schedule = Fraction(setting)
        I2_fraction = schedule/(1+schedule)
        mid = (q*(1+ratio))/2
        if setting == '1.0':
            ticks = fine['raw_synthetic']['M2']['1.6/fine']['ticks']
            source = 'RUN-20261130-b0d391119da4 / M2 / 1.6/fine'
        else:
            continuous = extra['profiles']['full']['independent_synthetic_stamps']['1.6']
            ticks = [round(t/1e-5) for t in continuous]
            source = 'one_eighth.json / independent_synthetic_stamps / 1.6, rounded here to 1e-5'
        rows = {k:v['far'][setting] for k,v in forecasts.items()}
        result = joint(far['off']['area'],1e-6,ticks,rows)
        assert result['area_compatible'] == result['clock_compatible'] == result['joint'] == ['full']
        crossed = joint(rows['early']['area_off'],1e-6,ticks,rows)
        assert crossed['area_compatible'] == ['early'] and crossed['clock_compatible'] == ['full']
        assert crossed['joint'] == []
        observations.append(dict(onset_areas=[near['on']['area'],far['on']['area']],
                                 q=q,i_over_q=ratio,I2_fraction=str(I2_fraction),delta_u_I2_minus_midpoint=ratio*q-mid,
                                 far_off_area=far['off']['area'],area_error_control=1e-6,
                                 four_ticks=ticks,tick_source=source,decision=result,
                                 artificial_crossed_area_and_clock=crossed))
    return observations


def main(profile):
    counts = Counter()
    witnesses = {}
    for d,added,key in [(3,False,'far_passive'),(2,False,'near_passive'),
                        (3,True,'far_added_right_quantum')]:
        for table in TABLES:
            for shift in (range(6) if profile=='deep' else (0,)):
                for rename in ((False,True) if profile=='deep' else (False,)):
                    same,snaps = trace(d,table,shift,rename,added)
                    counts[key] += 1
                    if table=='A' and shift==0 and not rename:
                        witnesses[key] = dict(same_after_I=same,
                            snapshots=[dict(rooted_ring=s[0],sender=s[1],reader=s[2]) for s in snaps])
    print(json.dumps(dict(assertions=dict(full_named_state_at_I=True,marked_paths_preserved=True,
                         genuine_changes_detected=True,clock_from_onsets=True,joint_model_check=True,
                         crossed_control_rejected=True),
                         representation_counts=dict(counts), witnesses=witnesses,
                         model_observations=compare_archives(), physical_observations=[],
                         origin='archived model controls',
                         profile=profile),indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',required=True,choices=['fast','deep'])
    main(parser.parse_args().profile)
