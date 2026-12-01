"""Measure the committed forecasts on both reserved fields and the full ensembles."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
import json
from pathlib import Path

import numpy as np

import calibrate
from mesh import (CELLS, IMPULSE, PATCH, RIM, corners, kick_and_drift, lifted, loop,
                  neutral_links, polygon, read_rim)
from meter import cell_area

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1] / 'closure/inputs/q09_centre_flux.json'
KEY = 'q09_sheet_area'
INSTRUMENTS = {'uniform': F(1), 'anisotropic': F(1,2)}


def compare_gauge(links):
    hx, vy = links
    gauge = np.array([[[0,2,1], [2,0,2], [1,1,0]]])
    return ((hx + gauge - np.roll(gauge,-1,axis=2)) % 3,
            (vy + gauge - np.roll(gauge,-1,axis=1)) % 3)


def variance(values):
    avg = sum(values)/len(values)
    return sum((a-avg)**2 for a in values)/len(values)


def instrument(mobility, forecast, parent, deep):
    table = []
    held = []
    checks = {'calibrated_levels': True, 'vertex_forecast': True, 'metric_readers': True,
              'total_area_and_orientation': True, 'momentum': True, 'coupling_off': True}
    if deep:
        checks.update(alternate_diagonal=True, gauge_transformation=True)
    areas = {'axial_pair':[], 'diagonal_pair':[]}
    wilson = {k:[] for k in areas}
    counts = {k:Counter() for k in areas}
    by_pair, half_levels = {}, {i:set() for i in range(3)}
    base, single = F(forecast['base_area']), F(forecast['one_area'])
    for plus, minus in permutations(CELLS,2):
        group = 'axial_pair' if plus[0]==minus[0] or plus[1]==minus[1] else 'diagonal_pair'
        hits = int(plus in PATCH) + int(minus in PATCH)
        links = neutral_links(plus,minus)
        phase = int(loop(*links,2,1)[0,0,0])
        wilson[group].append(F(1) if phase==0 else F(-1,2))
        positions = kick_and_drift(links, x_mobility=mobility)
        area = read_rim(positions)
        checks['metric_readers'] &= sum(cell_area(positions,p) for p in PATCH) == area
        full_cells = [polygon(lifted(positions,corners(*p))) for p in CELLS]
        checks['total_area_and_orientation'] &= sum(full_cells)==9 and all(
            polygon([points[j],points[(j+1)%4],points[(j+2)%4]])>0 for p in CELLS
            for points in [lifted(positions,corners(*p))] for j in range(4))
        checks['momentum'] &= sum((x-site[0])/(mobility if site==(1,1) else 1)
                                  for site,(x,y) in positions.items())==0
        checks['momentum'] &= sum(y-site[1] for site,(x,y) in positions.items())==0
        checks['coupling_off'] &= read_rim(kick_and_drift(links, F(0), mobility))==base
        if deep:
            checks['alternate_diagonal'] &= sum(cell_area(positions,p,rotated=True) for p in PATCH)==area
            checks['gauge_transformation'] &= kick_and_drift(compare_gauge(links),x_mobility=mobility)==positions
        half_levels[hits].add(read_rim(kick_and_drift(links, IMPULSE/2, mobility)))
        if hits < 2:
            checks['calibrated_levels'] &= area == (single if hits else base)
        else:
            coords = [[str(v) for v in point] for point in lifted(positions,RIM)]
            checks['vertex_forecast'] &= (coords == forecast['vertex_double_rim']
                                          and area == F(forecast['vertex_double']))
            held.append(dict(plus=plus,minus=minus,area=str(area),rim=coords))
        areas[group].append(area)
        counts[group][hits] += 1
        by_pair[plus,minus] = area
        table.append(f'{plus[0]}{plus[1]} {minus[0]}{minus[1]} {hits} {area}')
    checks['sign_reversal'] = all(a==by_pair[m,p] for (p,m),a in by_pair.items())
    checks['two_named_holdouts'] = [(v['plus'],v['minus']) for v in held] == [PATCH, PATCH[::-1]]
    checks['counts'] = (counts['axial_pair'] == Counter({0:22,1:12,2:2})
                        and counts['diagonal_pair'] == Counter({0:20,1:16,2:0}))
    prior = parent['W_real_by_transverse_area']
    checks['same_matter_preparations'] = all(sum(w)/len(w)==F(prior[k]['2']) for k,w in wilson.items())
    mixed = F(held[0]['area']) - (2*single-base)
    checks['half_dose_levels'] = all(len(values)==1 for values in half_levels.values())
    half_mixed = next(iter(half_levels[2])) - 2*next(iter(half_levels[1])) + next(iter(half_levels[0]))
    checks['half_dose_mixed_term'] = 4*half_mixed == mixed
    avgs = {k:sum(v)/len(v) for k,v in areas.items()}
    contrasts = variance(areas['axial_pair'])-variance(areas['diagonal_pair'])
    packet = dict(baseline=str(base), single=str(single), delta=str(single-base),
                  predicted_additive=forecast['scalar_double'], predicted_vertices=forecast['vertex_double'],
                  measured=[v['area'] for v in held], observed_minus_additive=str(mixed),
                  exact_area_additivity=(mixed==0), half_dose_observed_minus_additive=str(half_mixed),
                  counts_by_hits_0_1_2={k:[c[i] for i in range(3)] for k,c in counts.items()},
                  mean_area={k:str(v) for k,v in avgs.items()},
                  variance_area={k:str(variance(v)) for k,v in areas.items()},
                  variance_contrast_axial_minus_diagonal=str(contrasts),
                  additive_prediction_variance_contrast=forecast['scalar_variance_contrast'])
    return packet, dict(holdouts=held,columns='xy_plus xy_minus N A',readings=table), checks


def main(profile):
    fixed = json.loads((HERE/'forecast.json').read_text())
    prior = json.loads(PARENT.read_text())
    checks = {'locked_calibration': json.loads(json.dumps(calibrate.forecast()))==fixed,
              'parent_preparation': prior['periodic_shape_xyzt']==[3,3,2,2] and prior['matched_pair_density']=='2/9'}
    results, logs = {}, {}
    for name, mobility in INSTRUMENTS.items():
        results[name],logs[name],local = instrument(mobility,fixed[name],prior,profile=='deep')
        checks.update({f'{name}_{k}':bool(v) for k,v in local.items()})
    packet = dict(producer='Q-09',recipient='Q10',interface='IF-Q09-Q10-GAUGE',
                  held_pair_ids=['+00 -10','+10 -00'], read_time=1, impulse='1/4',
                  units='squared initial lattice edge', signed_flux_coupling='even',
                  support='pressure acts on the two marked cells only; sheets frozen until readout',
                  control='at (1,1) only, inverse x mass = 1/2', instruments=results,
                  physical_geometry_response=None)
    print(json.dumps(dict(assertions=checks,outputs={KEY:packet},diagnostics=logs,
                          dependencies={'numpy':np.__version__}),indent=2,ensure_ascii=False))
    return all(checks.values())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile',choices=['fast','deep'],required=True)
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
