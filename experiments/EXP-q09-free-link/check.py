"""Replay all oriented link edits on a single published mechanical snapshot."""
import argparse
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / 'EXP-q09-sheet-feedback'))
from dynamics import virtual_kick
from mesh import CELLS, PATCH, corners, lifted, loop, neutral_links, polygon, read_rim
from meter import cell_area

RULES = ('feedback', 'fixed_measure')


def decimal(value):
    return D(value.numerator)/D(value.denominator)


def weight_terms(links, areas):
    flux = loop(*links, 1, 1)[0]
    empty = int(np.count_nonzero(flux == 0))
    excess = sum((a-1) for (x,y),a in zip(PATCH, areas) if flux[y,x])
    return empty, excess


def observe(q, p, links, g, rotate):
    q2,p2 = virtual_kick(q, p, links, g)
    lengths = sum(cell_area(q2, site, rotated=rotate) for site in PATCH)
    rim = read_rim(q2)
    if lengths != rim:
        raise ArithmeticError('Metric readouts disagree')
    area_sum = F(0)
    for site in CELLS:
        points = lifted(q2, corners(*site))
        if any(polygon([points[i], points[(i+1)%4], points[(i+2)%4]])<=0 for i in range(4)):
            raise ArithmeticError(f'Orientation lost at {site}')
        area_sum += polygon(points)
    if area_sum!=9 or any(sum(v[i] for v in p2.values())!=0 for i in range(2)):
        raise ArithmeticError('Torus area or momentum changed')
    left = F(-1,2) if loop(*links,1,1)[0,0,0] else F(1)
    return left, lengths


def enumerate_updates(q, p, links, g, rotate=False):
    areas = [cell_area(q, s, rotated=rotate) for s in PATCH]
    empty, excess = weight_terms(links, areas)
    distributions = {r:defaultdict(D) for r in RULES}
    accepted = dict.fromkeys(RULES,D(0))
    journal, signatures = [], set()
    disagreement = D(0)
    paired_area = D(0)
    changed = 0
    rejected = observe(q,p,links,g,rotate)
    snapshot = (q.copy(),p.copy(),tuple(z.copy() for z in links))
    first_flux = loop(*links,1,1)[0]
    for axis, label in enumerate(('h','v')):
        for x,y in CELLS:
            for sign in (-1,1):
                trial = tuple(z.copy() for z in links)
                trial[axis][0,y,x] = (int(trial[axis][0,y,x])+sign)%3
                flux = loop(*trial,1,1)[0]
                difference = (flux-first_flux)%3
                if sorted(difference[difference!=0].tolist()) != [1,2]:
                    raise ArithmeticError('One link must edit two opposite plaquette fluxes')
                signatures.add(tuple(int(v) for v in flux.flat))
                empty_after, excess_after = weight_terms(trial,areas)
                base_ratio = D(4)**(empty_after-empty)
                gain = g*(excess_after-excess)
                probabilities = (min(D(1),base_ratio*decimal(gain).exp()), min(D(1),base_ratio))
                changed += int(probabilities[0]!=probabilities[1])
                moved = observe(q,p,trial,g,rotate)
                endpoints = sorted({D(0), *probabilities, D(1)})
                local_contrast = D(0)
                for lo,hi in zip(endpoints,endpoints[1:]):
                    mass = (hi-lo)/36
                    midpoint = (lo+hi)/2
                    decisions = [midpoint<cut for cut in probabilities]
                    outputs = [moved if take else rejected for take in decisions]
                    for rule,take,reading in zip(RULES,decisions,outputs):
                        distributions[rule][reading] += mass
                        if take:
                            accepted[rule] += mass
                    if decisions[0]!=decisions[1]:
                        disagreement += mass
                    local_contrast += mass*decimal(outputs[0][1]-outputs[1][1])
                paired_area += local_contrast
                journal.append([label,x,y,sign,empty_after-empty,str(gain),
                                *map(float,probabilities),*map(str,moved),*map(str,rejected),
                                float(local_contrast)])
    summary, hist = {}, {}
    for rule in RULES:
        weights = distributions[rule]
        if abs(sum(weights.values())-1) > D('1e-45'):
            raise ArithmeticError('Invalid joint distribution')
        summary[rule] = dict(acceptance=float(accepted[rule]),
                             mean_Re_W_left=float(sum(m*decimal(w) for (w,a),m in weights.items())),
                             mean_area=float(sum(m*decimal(a) for (w,a),m in weights.items())))
        hist[rule] = [dict(Re_W_left=str(w),area=str(a),probability=float(m))
                      for (w,a),m in sorted(weights.items())]
    if not (q==snapshot[0] and p==snapshot[1] and all(np.array_equal(a,b) for a,b in zip(links,snapshot[2]))):
        raise ArithmeticError('Initial snapshot changed')
    result = dict(proposals=len(journal),changed_acceptance=changed,paired_disagreement=float(disagreement),
                  branches=summary,mean_paired_area_contrast=float(paired_area),joint_distributions=hist)
    if len(signatures)!=36:
        raise ArithmeticError('Duplicate or missing proposed flux fields')
    return result,journal


def main(deep):
    prediction = json.loads((HERE/'forecast.json').read_text())
    prior = json.loads((ROOT/'closure/inputs/q09_sheet_feedback.json').read_text())
    origin = json.loads((ROOT/'results'/prediction['snapshot']/'stdout.txt').read_text())
    q,p = {},{}
    for x,y,px,py,mx,my in origin['diagnostics']['common_t1']:
        q[x,y] = F(px),F(py)
        p[x,y] = F(mx),F(my)
    g = F(prior['g'])
    links = neutral_links(tuple(prior['initial_plus']),tuple(prior['stationary_minus']))
    result,rows = enumerate_updates(q,p,links,g)
    tol = prediction['absolute_tolerance']
    checks = dict(snapshot=(len(q)==9 and list(map(lambda site:str(cell_area(q,site)),PATCH))==prior['t1_areas']),
                  proposals=result['proposals']==prediction['proposals'],
                  changed=result['changed_acceptance']==prediction['changed_acceptance'],
                  paired_disagreement=abs(result['paired_disagreement']-prediction['paired_disagreement'])<tol,
                  contrast=abs(result['mean_paired_area_contrast']-prediction['mean_paired_area_contrast'])<tol)
    for rule in RULES:
        for k,v in prediction['branches'][rule].items():
            checks[rule+'_'+k]=abs(result['branches'][rule][k]-v)<tol
    fb,base=(result['branches'][rule] for rule in RULES)
    checks['joint_marginal_contrast'] = abs(fb['mean_area']-base['mean_area']-result['mean_paired_area_contrast'])<tol
    named = next(row for row in rows if row[:4]==['v',1,0,-1])
    checks['archived_proposal'] = (abs(named[6]-prior['branches']['feedback']['conditional_acceptance'])<tol
                        and named[7]==1 and named[9]==prior['branches']['fixed_measure']['t2_rim_area']
                        and named[11]==prior['branches']['feedback']['t2_rim_area'])
    if deep:
        gauge = np.array([[[0,2,1],[2,0,2],[1,1,0]]])
        copy = tuple((z+gauge-np.roll(gauge,-1,axis=ax))%3 for z,ax in zip(links,(2,1)))
        repeat,repeat_rows=enumerate_updates(q,p,copy,g,rotate=True)
        checks['alternate_triangulation_and_gauge'] = repeat==result and repeat_rows==rows
    packet = dict(producer='Q-09',recipient='Q10',interface='IF-Q09-Q10-GAUGE',
                  initial_snapshot=prediction['snapshot'],uniform_proposals='18 links times 2 signs',
                  threshold='one shared uniform u on [0,1]',read_time=2,
                  units='squared initial lattice edge',physical_geometry_response=None,**result)
    diag=dict(columns=['axis','x','y','sign','delta_empty','g_delta_B','p_feedback','p_fixed',
                       'W_L_if_accepted','area_if_accepted','W_L_if_rejected','area_if_rejected',
                       'contribution_to_mean_paired_area'],rows=rows)
    print(json.dumps(dict(assertions=checks,outputs={'q09_free_link_feedback':packet},diagnostics=diag,
                          dependencies={'numpy':np.__version__}),allow_nan=False,ensure_ascii=False,indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',required=True,choices=['fast','deep'])
    with localcontext() as ctx:
        ctx.prec=50
        raise SystemExit(0 if main(parser.parse_args().profile=='deep') else 1)
