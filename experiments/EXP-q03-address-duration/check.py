"""Exact finite-horizon current and stock under a crossed choice of two port addresses."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
FLUX = runpy.run_path(str(ROOT/'experiments/EXP-q03-moving-boundary-flux/check.py'))
M = FLUX['M']
DESIGN = json.loads(Path(__file__).with_name('design.json').read_bytes())
BIASES = M['DELTAS']
LAWS = [M['PREVIOUS']['weights'](bias,'independent') for bias in BIASES]


def path_measure(initial, path, addresses, ends):
    marks = tuple(M['anchor'](u,F(a)) for u,a in zip((path[0],path[-1]),addresses,strict=True))
    assert M['hosts'](initial,marks) == (path[0],path[-1])
    stock0 = M['inventory'](initial,marks)[0]
    stocks = [F(stock0) for _ in BIASES]
    # Each entry contains the number of histories and their masses at all five biases.
    frontier = {initial:(1,[F(1) for _ in BIASES])}
    totals = [[F(0),F(0)] for _ in BIASES]
    rows = []
    for end in ends:
        next_frontier = {}
        observed = [[F(0),F(0),F(0)] for _ in BIASES]
        for state,(count,masses) in frontier.items():
            for shot in FLUX['SHOTS']:
                child, log = FLUX['measured_period'](state,marks,end-4,shot)
                assert log['checks'] == 11
                final = log['reads'][-1]
                readings = [*final['Q'],final['stock']]
                n, acc = next_frontier.get(child,(0,[F(0) for _ in BIASES]))
                for j,(mass,law) in enumerate(zip(masses,LAWS,strict=True)):
                    w = mass*law[shot]
                    acc[j] += w
                    for i,value in enumerate(readings):
                        observed[j][i] += w*value
                next_frontier[child] = n+count,acc
        histories = sum(n for n,_ in next_frontier.values())
        assert histories == 4**(end//4)
        assert all(sum(mass[j] for _,mass in next_frontier.values()) == 1 for j in range(len(BIASES)))
        for j,(q_l,q_r,stock) in enumerate(observed):
            assert q_l-q_r == stock-stocks[j]
            stocks[j] = stock
            totals[j][0] += q_l
            totals[j][1] += q_r
            assert totals[j][0]-totals[j][1] == stock-stock0
        g = {}
        for d in map(F,DESIGN['absolute_biases']):
            pos, neg = BIASES.index(d), BIASES.index(-d)
            g[str(d)] = {
                'block':[str((observed[pos][i]-observed[neg][i])/(8*d)) for i in (0,1)],
                'cumulative':[str((totals[pos][i]-totals[neg][i])/(2*d*end)) for i in (0,1)]}
        means = {str(bias):[str(l/4),str(r/4),str(n)] for bias,(l,r,n) in zip(BIASES,observed,strict=True)}
        rows.append(dict(end=end,histories=histories,distinct_states=len(next_frontier),
                         transitions=len(frontier)*len(FLUX['SHOTS']),means=means,G=g))
        frontier = next_frontier
    return rows


def run(profile):
    rows, checks = [], {}
    ends = DESIGN['end_F'] if profile == 'deep' else [4,8]
    placements = DESIGN['placements'] if profile == 'deep' else DESIGN['placements'][:1]
    pairs = list(product(DESIGN['left_addresses'],DESIGN['right_addresses']))
    if profile == 'fast':
        pairs = [tuple(DESIGN['baseline_address'])]
    for placement in placements:
        free,paths = M['PREVIOUS']['reference'](placement)
        for pair in pairs:
            series = {name:path_measure(free[0],path,pair,ends) for name,path in paths.items()}
            rows.append(dict(placement=placement['name'],addresses=pair,paths=series))
            if placement['name']=='reference' and list(pair)==DESIGN['baseline_address']:
                for d,expected in DESIGN['eight_step_reference'].items():
                    intact, split = (series[k][1]['G'][d]['cumulative'] for k in ('intact','split'))
                    checks['archive/'+d] = all(F(a)/F(b)==F(expected) for a,b in zip(split,intact,strict=True))
    checks['complete_cases'] = len(rows)==len(pairs)*len(placements)
    return dict(profile=profile,mean_columns=['J_L_block','J_R_block','stock_end'],rows=rows,assertions=checks)


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--profile',choices=('fast','deep'),required=True)
    report=run(ap.parse_args().profile)
    print(json.dumps(report,separators=(',',':')))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
