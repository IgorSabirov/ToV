"""Replay two replies to the same link proposal from a common t=1 snapshot."""
import argparse
from fractions import Fraction as F
import json
from math import exp
from pathlib import Path

import numpy as np

from dynamics import balance_at_snapshot, cell_polygon, read_field, send_right, virtual_kick, weight_change
from mesh import CELLS, PATCH, corners, kick_and_drift, lifted, neutral_links, polygon, read_rim
from meter import cell_area

HERE = Path(__file__).resolve().parent


def inspect_geometry(q,p,deep):
    rim = read_rim(q)
    cells = [cell_polygon(q,site) for site in CELLS]
    positive = True
    for site in CELLS:
        points = lifted(q,corners(*site))
        positive &= all(polygon([points[i],points[(i+1)%4],points[(i+2)%4]])>0 for i in range(4))
    checks = dict(metric=sum(cell_area(q,site) for site in PATCH)==rim,
                  torus=sum(cells)==9, positive=positive,
                  zero_momentum=all(sum(v[j] for v in p.values())==0 for j in (0,1)))
    if deep:
        checks['other_diagonal'] = sum(cell_area(q,site,rotated=True) for site in PATCH)==rim
    return checks


def state_log(q,p):
    return [[x,y,*map(str,q[x,y]),*map(str,p[x,y])] for x,y in CELLS]


def perform(config, links, deep):
    g, threshold = F(config['g']), F(config['u'])
    start = {s:tuple(map(F,s)) for s in CELLS}
    rest = dict.fromkeys(CELLS,(F(0),F(0)))
    q1,p1 = virtual_kick(start,rest,links,g)
    common = state_log(q1,p1)
    areas = [cell_polygon(q1,s) for s in PATCH]
    trial = send_right(links)
    original_field, trial_field = read_field(links), read_field(trial)
    checks = inspect_geometry(q1,p1,deep)
    checks.update(first_kick_matches_parent=(q1==kick_and_drift(links,g)),
                  first_cell_areas=list(map(str,areas))==config['t1_cell_areas'],
                  first_rim=str(read_rim(q1))==config['t1_rim_area'],
                  named_preparation=(original_field['positive']==[config['positive']]
                                     and original_field['negative']==[config['negative']]),
                  single_link_move=(sum(np.count_nonzero(a!=b) for a,b in zip(links,trial))==1
                                    and trial_field['positive']==[config['proposed_destination']]
                                    and trial_field['negative']==original_field['negative']))
    rows, logs = {}, {}
    for name, coupling in [('feedback',g),('fixed_measure',F(0))]:
        target = config['branches'][name]
        zeros, gain, acceptance = weight_change(links,trial,areas,coupling)
        move = float(threshold) < acceptance
        field = trial if move else links
        q2,p2 = virtual_kick(q1,p1,field,g)
        reading = read_field(field)
        checks.update({name+'_'+k:v for k,v in inspect_geometry(q2,p2,deep).items()})
        checks[name+'_forecast'] = (zeros==0 and -gain==F(target['delta_action'])
            and abs(acceptance-target['acceptance'])<1e-14 and move==target['move']
            and reading['positive']==[target['positive']] and reading['negative']==[config['negative']]
            and reading['Re_W_left']==target['Re_W_left'] and reading['Re_W_patch']==target['Re_W_patch']
            and str(read_rim(q2))==target['t2_rim_area'])
        reverse = weight_change(trial,links,areas,coupling)[2]
        flat = weight_change(links,trial,[F(1),F(1)],coupling)[2]
        checks[name+'_controls'] = reverse==1 and flat==1 and acceptance>float(F(4,5))
        rows[name] = dict(delta_action=str(-gain),conditional_acceptance=acceptance,move=move,
                          field=reading,t2_rim_area=str(read_rim(q2)),
                          t2_area_from_lengths=str(sum(cell_area(q2,s) for s in PATCH)),
                          reverse_acceptance_same_geometry=reverse,flat_acceptance=flat)
        logs[name] = state_log(q2,p2)
    checks['same_snapshot_for_both'] = state_log(q1,p1)==common and read_field(links)==original_field
    contrast = F(rows['feedback']['t2_rim_area'])-F(rows['fixed_measure']['t2_rim_area'])
    differing = rows['fixed_measure']['conditional_acceptance']-rows['feedback']['conditional_acceptance']
    checks['paired_uniform_contrast'] = (abs(differing-(1-exp(-37/256)))<1e-14 and contrast==F(1711,4096))
    packet = dict(producer='Q-09',recipient='Q10',interface='IF-Q09-Q10-GAUGE',g=str(g),u=str(threshold),
                  initial_plus=config['positive'],stationary_minus=config['negative'],
                  offered_plus_destination=config['proposed_destination'],t1_areas=list(map(str,areas)),
                  t1_rim_area=str(read_rim(q1)),branches=rows,t2_area_contrast=str(contrast),
                  disagreement_probability_given_proposal_and_common_uniform_u=differing,
                  conditional_mean_paired_area_contrast=float(contrast)*differing,
                  units='squared initial edge; two model steps', physical_geometry_response=None)
    diag = dict(vertex_columns='original_x original_y x y px py',common_t1=common,t2=logs)
    return packet,diag,checks


def main(profile):
    config = json.loads((HERE/'forecast.json').read_text())
    prior = json.loads((HERE.parents[1]/'closure/inputs/q09_sheet_area.json').read_text())
    links = neutral_links(tuple(config['positive']),tuple(config['negative']))
    deep = profile=='deep'
    packet,diag,checks = perform(config,links,deep)
    checks['previous_input_replayed'] = (packet['t1_rim_area']==prior['instruments']['uniform']['single']
                                         and packet['g']==prior['impulse'])
    if deep:
        hx,vy = links
        local = np.array([[[0,2,1],[2,0,2],[1,1,0]]])
        changed = ((hx+local-np.roll(local,-1,axis=2))%3, (vy+local-np.roll(local,-1,axis=1))%3)
        repeat, repeat_log, repeat_checks = perform(config,changed,True)
        checks['local_gauge'] = (packet==repeat and repeat_log==diag and all(repeat_checks.values()))
        db = balance_at_snapshot(list(map(F,packet['t1_areas'])),F(packet['g']))
        checks['frozen_measure_balance'] = db['directed_proposals']==236196 and db['worst_relative_error']<1e-12
        diag['detailed_balance'] = db
    checks = {k:bool(v) for k,v in checks.items()}
    print(json.dumps(dict(assertions=checks,outputs={'q09_sheet_feedback':packet},diagnostics=diag,
                          dependencies={'numpy':np.__version__}),ensure_ascii=False,allow_nan=False,indent=2))
    return all(checks.values())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
