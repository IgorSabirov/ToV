"""Paired C vs C² register comparison with the previous solver and rigorous bounds."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
solver = runpy.run_path(str(ROOT/'experiments/EXP-q05-two-contact-switch/check.py'))


def squared_contact_generator(graph, contacts):
    n = len(graph['sites'])
    na = graph['n_A']
    rows = [[] for _ in range(2*n)]
    imaginary = set(range(na)) | set(range(n+na, 2*n))

    def edge(i, j, twice_weight):
        assert (i in imaginary) != (j in imaginary)
        sign = 1 if i in imaginary else -1
        rows[i].append((j, sign*twice_weight))
        rows[j].append((i, -sign*twice_weight))

    for i, j in graph['bonds']:
        edge(i, j, 2)
        edge(i+n, j+n, 3 if (i,j) == contacts[0] else 2)
    endpoints = [i for pair in contacts for i in pair]
    assert len(set(endpoints)) == len(endpoints) == 4
    for i in endpoints:
        edge(i, i+n, 2)
    return rows


def short_time(graph, modes, edges):
    g, x, y = [modes[k] for k in ('common','old_bright','new_bright')]
    a, b = [j-graph['n_A'] for _, j in edges]
    probes = [(g[a],g[b]), (x[a],x[b])]
    assert probes[0][0]*probes[1][1] != probes[0][1]*probes[1][0]
    dot = solver['dot']
    gram = tuple(sum(F(v[i]*v[j], dot(v,v)) for v in (g,y)) for i,j in ((a,a),(a,b),(b,b)))
    bounds = [solver['render'](solver['enclose'](gram, (1,0,1), (0,0,0), (0,0,0), want_min))
              for want_min in (True, False)]
    pure = [str((gram[0]*u*u + 2*gram[1]*u*v + gram[2]*v*v)/(u*u+v*v)) for u,v in probes]
    return dict(target_on_b_bprime_00_01_11=list(map(str,gram)),
                conditional_min_max_intervals=bounds, conditional_g_x=pure)


def read(name):
    return json.loads((ROOT/'closure/inputs'/(name+'.json')).read_bytes())


def run():
    graph = read('q05_chiral_sector')
    modes = read('q05_sector_transport')['vectors_on_B']
    reference = read('q05_two_contact_switch')['two_contacts']
    sites = list(map(tuple,graph['sites']))
    edges = [(sites.index(i),sites.index(j)) for i,j in [((-1,-1),(-2,0)),((-1,1),(-2,2))]]
    assert list(map(list,edges)) == reference['contacts']
    original = solver['analyze'](graph,modes,edges)
    control = solver['analyze'](graph,modes,edges,generator=squared_contact_generator)
    small = short_time(graph,modes,edges)
    previous_max = list(map(F,original['conditional_target_min_max_intervals'][1]))
    control_min = list(map(F,control['conditional_target_min_max_intervals'][0]))
    gap = [control_min[0]-previous_max[1],control_min[1]-previous_max[0]]
    ordering = 'unresolved'
    if gap[0] > 0:
        ordering = 'control_min_above_reference_max'
    elif gap[1] < 0:
        ordering = 'control_min_below_reference_max'
    leak_max = control['min_max_probability_intervals']['switch_outside_target'][1]
    grid = solver['GRID']
    norm = solver['render'](solver['root_interval']([int(F(z)*grid) for z in leak_max]))
    checks = dict(reference_reproduced=json.loads(json.dumps(original)) == reference,
                  four_distinct_sites=len(set(i for pair in edges for i in pair)) == 4,
                  short_time_target=small['target_on_b_bprime_00_01_11'] ==
                      ['1056/9269','-1216/9269','1962/9269'],
                  first_order_both_directions=control['initial_coupling_rank_two'])
    output = dict(producer='Q-05', recipient='Q10', interface='IF-Q05-Q10-CHIRAL',
                  reference_input='q05_two_contact_switch', reference_arm='two_contacts',
                  control_contact='C^2 = sum of four endpoint site projectors',
                  register_preparation=0, time_t_tau_over_hbar=1, detuning=0, degree=solver['DEGREE'],
                  short_time=small, control=control, comparison=ordering,
                  reference_conditional_max_interval=original['conditional_target_min_max_intervals'][1],
                  conditional_probability_gap_interval=list(map(str,gap)),
                  leakage_operator_norm_interval=norm)
    return dict(assertions=checks, outputs={'q05_squared_contact':output} if all(checks.values()) else {})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    parser.parse_args()
    report = run()
    print(json.dumps(report, ensure_ascii=False))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
