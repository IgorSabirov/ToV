"""Two adjoining tetrahedra from the archived #103 reciprocal echo latches."""
import argparse
import json
from itertools import combinations
from math import sqrt
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'EXP-q04-shared-face'))
from readout import cell, key

# Only identifiers are changed. The reconstruction procedure receives no coordinates.
# Shared X,Y,Z of the solver stand for actual O,X,P; the apices O,W for actual Y,Z.
NAMES = dict(X='O',Y='X',Z='P',O='Y',W='Z')


def squared(clocks,a,b,direction,rod):
    pulse = clocks.get(a+b) if a+b in clocks else clocks[b+a]
    start,stop = pulse[direction]
    return 14**2*(stop-start-2)/(rod-2)


def packet(row,rod):
    clocks=row['clocks']
    def distances(apex, direction):
        return {key(a,b):squared(clocks,NAMES[a],NAMES[b],direction,rod)
                for a,b in combinations(('X','Y','Z',apex),2)}
    left,right=distances('O',0),distances('W',1)
    keys=[key(a,b) for a,b in combinations('XYZ',2)]
    if any(left[k]!=right[k] for k in keys):
        raise ValueError('Independent common-face echoes disagree')
    va,ha,pa,metric=cell(left,'O')
    vb,hb,pb,_=cell(right,'W')
    proj=float((pa-pb) @ metric @ (pa-pb))
    pred=sqrt(proj+(ha+hb)**2)
    folded=sqrt(proj+(ha-hb)**2)
    held=sqrt(squared(clocks,'Y','Z',0,rod))
    return dict(state=row['state'],face_lengths=[sqrt(left[k]) for k in keys],
                volumes=[va,vb],volume=va+vb,predicted_YZ=pred,folded_YZ=folded,
                measured_YZ=held,absolute_residual=abs(pred-held),
                folded_residual=abs(folded-held))


def run(profile):
    src=json.loads((HERE/(profile+'-echo.json')).read_text())
    rows=[packet(row,src['rod_roundtrip']) for row in src['detents']]
    # Coordinates supplied with #103 are used solely for an external fixture comparison.
    fixture=[192,144,112,160]
    for r,v in zip(rows,fixture,strict=True):
        r['relative_fixture_error']=abs(r['volume']/v-1)
    native=json.loads((HERE.parents[1]/'results/RUN-20261201-ddf0444aac8c/stdout.txt').read_text())['journal']
    events=[]
    for prefix,i,last_echo in src['events']:
        j=len(events)
        native_row=native[j]
        if prefix!=native_row['a2_prefix']:
            raise ValueError('The two instruments refer to different material cuts')
        events.append(dict(prefix=prefix,detent=i,volume=rows[i]['volume'],releases=native_row['releases'],
                           reunions=native_row['reunions'],spring_tick=native_row['oscillator_tick'],
                           last_echo_time=last_echo*src['instrument_tick']))
    fixed=rows[0]['volume']
    checks=dict(four_detents=len(rows)==4 and [r['state'] for r in rows]==[[0,0],[0,1],[1,1],[1,0]],
                nine_lengths_give_two_positive_cells=all(min(r['volumes'])>0 for r in rows),
                opposite_side_supported=all(r['absolute_residual']<.25 and r['folded_residual']>1 for r in rows),
                fixture_control=all(r['relative_fixture_error']<.025 for r in rows),
                same_named_clock=all(e['releases']==2*j and e['reunions']==j for j,e in enumerate(events)),
                echoes_before_next_Q=all(e['last_echo_time']<src['native_wait_to_Q'] for e in events),
                repeats_same_setting=all(e['volume']==events[j%4]['volume'] for j,e in enumerate(events)))
    return dict(assertions=checks,profile=profile,source=src['source_path'],source_sha256=src['source_sha256'],
                rows=rows,events=events,held_pair_volume=fixed,closed_shell_volume=None)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile',choices=('fast','deep'),required=True)
    s=run(parser.parse_args().profile)
    print(json.dumps(s,ensure_ascii=False,indent=2,allow_nan=False))
    raise SystemExit(0 if all(s['assertions'].values()) else 1)
