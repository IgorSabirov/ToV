"""Two paired free Z3 updates; probability is recomputed on every reached state."""
import argparse
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from geometry import READ_DRIFT, geometry_journal
from mesh import CELLS, PATCH, loop, neutral_links
from meter import cell_area

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RULES = ('feedback','fixed','first_only')
EDITS = tuple(product(range(2), range(3), range(3), (-1,1)))  # axis, y, x, sign


def dec(value):
    return D(value.numerator)/D(value.denominator)


def links(field):
    return tuple(np.frombuffer(field,dtype=np.uint8).astype(int).reshape(2,1,3,3))


def edit(field, proposal):
    axis,y,x,sign = proposal
    i = 9*axis+3*y+x
    result = bytearray(field)
    result[i] = (result[i]+sign)%3
    return bytes(result)


@lru_cache(maxsize=4096)
def field_terms(field):
    flux = loop(*links(field),1,1)[0]
    if int(flux.sum())%3:
        raise ArithmeticError('Neutrality lost')
    occupancy = tuple(int(bool(flux[y,x])) for x,y in PATCH)
    return int(np.count_nonzero(flux==0)),occupancy


def accepted(current, candidate, areas, g):
    before,occ = field_terms(current)
    after,occ_new = field_terms(candidate)
    factor = D(4)**(after-before)
    extra = g*sum((a-1)*(j-i) for i,j,a in zip(occ,occ_new,areas))
    return min(D(1),factor*dec(extra).exp()), min(D(1),factor)


def partitions(cuts):
    edges = sorted({D(0), *cuts, D(1)})
    for left,right in zip(edges,edges[1:]):
        yield right-left, tuple(left<cut for cut in cuts)


def replay(q1,p1,g,initial,rotated):
    areas1 = tuple(cell_area(q1,s,rotated) for s in PATCH)
    # Obtain representatives from actual edits. Only the force evaluation uses this cache.
    reps = {}
    for field in [initial, *(edit(initial,a) for a in EDITS)]:
        reps.setdefault(field_terms(field)[1],links(field))
    if len(reps)!=4:
        raise ArithmeticError('Missing marked-cell load')
    first, geom = geometry_journal(q1,p1,reps,g,rotated)
    first_mean = [D(0)]*3
    hist = [defaultdict(D) for _ in RULES]
    paired = D(0)
    pair_classes, pair_index, class_ids = [], [], {}
    for proposal1 in EDITS:
        candidate1 = edit(initial,proposal1)
        feedback,fixed = accepted(initial,candidate1,areas1,g)
        paths = []
        for width,take in partitions((feedback,fixed,feedback)):
            fields = tuple(candidate1 if t else initial for t in take)
            patches = tuple(field_terms(f)[1] for f in fields)
            paths.append((width,fields,patches))
            for i,patch in enumerate(patches):
                first_mean[i] += width*dec(first[patch][0])/36
        row = []
        for proposal2 in EDITS:
            pair_mass,pair_delta = D(0),D(0)
            pair_means = [D(0)]*3
            for width,fields,patches in paths:
                candidates = tuple(edit(f,proposal2) for f in fields)
                cuts = []
                for i,(f,t,occ) in enumerate(zip(fields,candidates,patches)):
                    # The first-only control inherits feedback geometry and uses the old measure here.
                    rates = accepted(f,t,first[occ][1],g)
                    cuts.append(rates[0 if i==0 else 1])
                for length,take in partitions(cuts):
                    weight = width*length
                    pair_mass += weight
                    measured = []
                    for i,(f,t,occ) in enumerate(zip(fields,candidates,patches)):
                        state = t if take[i] else f
                        key = (occ,field_terms(state)[1])
                        val = geom[key][0]
                        measured.append(val)
                        hist[i][key] += weight/1296
                        pair_means[i] += weight*dec(val)
                    pair_delta += weight*dec(measured[0]-measured[1])
            if abs(pair_mass-1)>D('1e-45'):
                raise ArithmeticError('Incomplete threshold square')
            paired += pair_delta/1296
            summary = tuple(float(v) for v in (*pair_means,pair_delta))
            if summary not in class_ids:
                class_ids[summary]=len(pair_classes)
                pair_classes.append(summary)
            row.append(class_ids[summary])
        pair_index.append(row)

    def label(key):
        return '/'.join(''.join(map(str,pair)) for pair in key)

    branches = {}
    for i,rule in enumerate(RULES):
        distribution = hist[i]
        if abs(sum(distribution.values())-1)>D('1e-43'):
            raise ArithmeticError('Lost probability mass')
        if set(distribution)!=set(geom) or min(distribution.values())<=0:
            raise ArithmeticError('Unexpected mechanical support')
        mean = sum(weight*dec(geom[key][0]) for key,weight in distribution.items())
        lost = sum(weight for key,weight in distribution.items() if geom[key][2] is not None)
        branches[rule] = dict(mean_area_at_2=float(first_mean[i]),mean_area_at_readout=float(mean),
                              loss_probability_at_readout=0,loss_probability_by_3=float(lost),
                              history_probability={label(key):float(distribution[key]) for key in sorted(geom)})
    earliest,key = min((v[2],k) for k,v in geom.items() if v[2] is not None)
    lo,hi,cell,i,poly = earliest
    worst_key = min(geom, key=lambda k:geom[k][1])
    boundary = dict(first_loss_time=float(2+(lo+hi)/2),first_loss_bounds=[str(2+lo),str(2+hi)],
                    cell=list(cell),first_corner=i,patterns=label(key),polynomial=list(map(str,poly)),
                    min_triangle_area_through_readout=str(geom[worst_key][1]))
    outcomes = {label(k):dict(area=str(v[0]),loss_by_3=v[2] is not None) for k,v in sorted(geom.items())}
    diag = dict(proposal_order='axis h,v; then y=0..2, x=0..2, sign=-1,+1',
                table='row=first proposal; column=second; entries index classes starting from zero',
                class_columns=['feedback_area','fixed_area','first_only_area','feedback_minus_fixed'],
                classes=pair_classes, pair_class_index=pair_index,mechanical_readings=outcomes)
    return dict(branches=branches,mean_area_contrast=float(paired),orientation=boundary),diag


def main(deep):
    forecast = json.loads((HERE/'forecast.json').read_text())
    prior = json.loads((ROOT/'closure/inputs/q09_free_link_feedback.json').read_text())
    preparation = json.loads((ROOT/'closure/inputs/q09_sheet_feedback.json').read_text())
    journal = json.loads((ROOT/'results'/prior['initial_snapshot']/'stdout.txt').read_text())
    q,p = {},{}
    for x,y,px,py,mx,my in journal['diagnostics']['common_t1']:
        q[x,y] = F(px),F(py)
        p[x,y] = F(mx),F(my)
    g = F(preparation['g'])
    start = neutral_links(tuple(preparation['initial_plus']),tuple(preparation['stationary_minus']))
    def packed(arrays):
        return np.asarray(arrays,dtype=np.uint8).tobytes()
    out,diag = replay(q,p,g,packed(start),False)
    n_pairs = sum(len(row) for row in diag['pair_class_index'])
    boundary=out['orientation']
    tol=forecast['absolute_tolerance']
    checks=dict(snapshot=forecast['source_snapshot']==prior['initial_snapshot'] and len(q)==len(CELLS),
                pairs=n_pairs==forecast['ordered_proposal_pairs'],read_time=2+READ_DRIFT==F(forecast['read_time']),
                impulse=g==F(forecast['geometry_impulse']),
                contrast=abs(out['mean_area_contrast']-forecast['mean_area_contrast'])<tol,
                orientation=F(boundary['min_triangle_area_through_readout'])>0,
                first_time=abs(boundary['first_loss_time']-forecast['first_loss_time'])<tol,
                first_witness=boundary['cell']==forecast['first_loss_cell']
                   and boundary['patterns'].split('/')==forecast['first_loss_occupancies'])
    for name,previous in [('feedback','feedback'),('fixed','fixed_measure')]:
        b=out['branches'][name]
        checks[name+'_mean'] = abs(b['mean_area_at_readout']-forecast['mean_area'][name])<tol
        checks[name+'_parent'] = abs(b['mean_area_at_2']-prior['branches'][previous]['mean_area'])<tol
        checks[name+'_orientation_masses'] = (b['loss_probability_at_readout']==forecast['loss_probability_at_readout'][name]
                                      and abs(b['loss_probability_by_3']-forecast['loss_probability_by_3'][name])<tol)
    fb,base,control=(out['branches'][key] for key in RULES)
    checks['paired_equals_marginal'] = abs(fb['mean_area_at_readout']-base['mean_area_at_readout']-out['mean_area_contrast'])<tol
    checks['control_inherits_first_feedback'] = control['mean_area_at_2']==fb['mean_area_at_2']
    if deep:
        gauge = np.array([[[0,2,1],[2,0,2],[1,1,0]]])
        changed = [(v+gauge-np.roll(gauge,-1,axis=ax))%3 for v,ax in zip(start,(2,1))]
        repeat,repeat_diag = replay(q,p,g,packed(changed),True)
        checks['alternate_diagonal_and_gauge'] = out==repeat and diag==repeat_diag
    packet=dict(producer='Q-09',recipient='Q10',interface='IF-Q09-Q10-GAUGE',
                initial_snapshot=prior['initial_snapshot'],read_time='17/8',ordered_pairs=n_pairs,
                units='squared initial edge',thresholds='independent per step, common across rules',
                g=str(g),physical_geometry_response=None,**out)
    print(json.dumps(dict(assertions=checks,outputs={'q09_second_free_link':packet},diagnostics=diag,
                          dependencies={'numpy':np.__version__}),allow_nan=False,ensure_ascii=False,indent=2))
    return all(checks.values())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--profile',required=True,choices=['fast','deep'])
    with localcontext() as context:
        context.prec=50
        raise SystemExit(0 if main(parser.parse_args().profile=='deep') else 1)
