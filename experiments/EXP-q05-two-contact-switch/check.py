"""Certified register and matter probabilities for the frozen two-contact experiment."""
import argparse
from fractions import Fraction as F
import json
from math import factorial, isqrt, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEGREE = 64
GRID = 10**14
ZERO = (0, 0, 0)  # Symmetric forms are stored as (00, 01, 11).


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def add(a, b, scale=1):
    return tuple(x+scale*y for x, y in zip(a, b))


def determinant(a):
    return a[0]*a[2]-a[1]**2


def positive(a):
    return a[0] > 0 and determinant(a) > 0


def joint_generator(packet, contacts):
    """Real generator in coordinates psi_A=-i u_A, psi_B=u_B on both sheets."""
    n = len(packet['sites'])
    na = packet['n_A']
    rows = [[] for _ in range(2*n)]

    def edge(i, j, twice_weight):
        assert i % n < na <= j % n
        rows[i].append((j, twice_weight))
        rows[j].append((i, -twice_weight))

    for i, j in packet['bonds']:
        edge(i, j, 2)
        edge(i+n, j+n, 3 if (i, j) == contacts[0] else 2)
    for i, j in contacts:
        edge(i, j+n, 2)
        edge(i+n, j, 2)
    return rows


def action(rows, v):
    return [sum(w*v[j] for j, w in row) for row in rows]


def evolve(rows, initial):
    # Numerator after order k has common denominator 2^k k!.
    term = list(initial)
    total = list(initial)
    denom = 1
    for k in range(1, DEGREE+1):
        term = action(rows, term)
        total = [2*k*x+y for x, y in zip(total, term)]
        denom *= 2*k
    return [F(x, denom) for x in total]


def bisect_probability(a, b, want_min):
    """Enclose a generalized extremum, clipped to [0,1], on an integer grid."""
    lo, hi = 0, GRID
    while hi-lo > 1:
        mid = (lo+hi)//2
        form = add(a, b, -F(mid, GRID))
        if want_min:
            above = positive(form)
        else:
            above = not (form[0] <= 0 and form[2] <= 0 and determinant(form) >= 0)
        if above:
            lo = mid
        else:
            hi = mid
    return lo, hi


def enclose(a, b, err_a, err_b, want_min):
    lower_b, upper_b = add(b, err_b, -1), add(b, err_b)
    assert positive(lower_b)
    lower = bisect_probability(add(a, err_a, -1), upper_b, want_min)[0]
    upper = bisect_probability(add(a, err_a), lower_b, want_min)[1]
    return lower, upper


def decimal(i):
    return f'{i//GRID}.{i%GRID:014d}'


def render(bounds):
    return [decimal(x) for x in bounds]


def root_interval(bounds):
    a, b = bounds
    lo, hi = isqrt(a*GRID), isqrt(b*GRID)
    return lo, hi+int(hi*hi != b*GRID)


def scalar_interval(a, b, ea, eb=0):
    assert b > eb
    lower = max(0, (a-ea)*GRID//(b+eb))
    upper = min(GRID, -((-(a+ea)*GRID)//(b-eb)))
    return int(lower), int(upper)


def analyze(packet, modes, contacts, *, generator=joint_generator):
    rows = generator(packet, contacts)
    n, na = len(packet['sites']), packet['n_A']
    vectors = [[0]*na + modes[k] for k in ('common', 'old_bright', 'new_bright')]
    g, x, y = vectors
    assert dot(g,x) == dot(g,y) == 0
    metric = (dot(g,g), 0, dot(x,x))
    initial = [u+[0]*n for u in (g,x)]
    first_order = [action(rows, u)[n:] for u in initial]
    first_gram = tuple(dot(first_order[i], first_order[j])/F(4) for i,j in ((0,0),(0,1),(1,1)))
    dark = not any(action(rows, initial[0]))
    norm_bound = F(max(sum(abs(w) for _, w in row) for row in rows), 2)
    tail = norm_bound**(DEGREE+1)/factorial(DEGREE+1)/(1-norm_bound/(DEGREE+2))
    assert norm_bound < DEGREE+2 and tail < F(1,10**26)
    effect_error = 2*tail+tail**2
    delta = tuple(effect_error*z for z in metric)
    full = [evolve(rows, u) for u in initial]
    # The same diagonal phase change is applied to both columns, so these
    # real dot products are their complex Hermitian Gram entries.
    switched = [u[n:] for u in full]
    pairs = ((0,0), (0,1), (1,1))
    s = tuple(dot(switched[i], switched[j]) for i,j in pairs)
    good = tuple(sum(dot(switched[i],w)*dot(w,switched[j])/dot(w,w) for w in (g,y))
                 for i,j in pairs)
    leak = add(s, good, -1)
    total = tuple(dot(full[i],full[j]) for i,j in pairs)
    for a, b, denom in zip(total, metric, (metric[0], max(metric[0], metric[2]), metric[2])):
        assert abs(a-b) <= effect_error*denom
    forms = {'switch': s, 'switch_and_target': good, 'switch_outside_target': leak}
    extrema = {}
    pure = {}
    normalized = {}
    for label, form in forms.items():
        bounds = [enclose(form, metric, delta, ZERO, want_min) for want_min in (True,False)]
        if dark:
            assert form[0] == form[1] == 0
            bounds[0] = (0,0)
        extrema[label] = bounds
        pure[label] = [render((0,0) if dark and i == 0 else
                              scalar_interval(form[i], metric[i], delta[i])) for i in (0,2)]
        normalized[label] = [float(form[0]/metric[0]), float(form[1])/sqrt(metric[0]*metric[2]),
                             float(form[2]/metric[2])]
    if dark:
        conditional = [scalar_interval(good[2], s[2], delta[2], delta[2])]*2
    else:
        assert positive(add(s, delta, -1)), 'conditional range needs a resolved positive switch form'
        conditional = [enclose(good, s, delta, delta, want_min) for want_min in (True,False)]
    singular = [root_interval(z) for z in extrema['switch']]
    return dict(contacts=contacts, exactly_dark_g=dark, initial_coupling_rank_two=positive(first_gram),
                norm_bound=str(norm_bound),
                amplitude_tail_bound=str(tail), normalized_effects_00_01_11=normalized,
                g_and_x_probability_intervals=pure,
                min_max_probability_intervals={k:list(map(render,r)) for k,r in extrema.items()},
                singular_value_intervals=list(map(render,singular)),
                conditional_target_min_max_intervals=list(map(render,conditional)),
                switch_positive_for_every_input=extrema['switch'][0][0] > 0,
                switch_certain_for_every_input_ruled_out=extrema['switch'][0][1] < GRID,
                exact_sector_transfer_ruled_out=extrema['switch_outside_target'][1][0] > 0,
                positive_joint_leakage_for_every_input=extrema['switch_outside_target'][0][0] > 0)


def run():
    def packet(name):
        return json.loads((ROOT/'closure/inputs'/name).with_suffix('.json').read_bytes())
    graph = packet('q05_chiral_sector')
    modes = packet('q05_sector_transport')['vectors_on_B']
    sites = list(map(tuple, graph['sites']))
    edges = [(sites.index(a),sites.index(b)) for a,b in
             [((-1,-1),(-2,0)), ((-1,1),(-2,2))]]
    assert edges[0] == (graph['ports']['A'], graph['ports']['B'])
    assert all(list(e) in graph['bonds'] for e in edges)
    one = analyze(graph, modes, edges[:1])
    two = analyze(graph, modes, edges)
    assertions = dict(pinned_edges=True, exact_one_contact_dark=one['exactly_dark_g'],
                      two_contact_initial_coupling=two['initial_coupling_rank_two'],
                      one_contact_reference=(.10202 < one['normalized_effects_00_01_11']['switch'][2] < .10204),
                      certified_probability_bounds=True)
    output = dict(producer='Q-05', recipient='Q10', interface='IF-Q05-Q10-CHIRAL',
                  time_t_tau_over_hbar=1, degree=DEGREE, reading='one joint final measurement',
                  register_preparation=0, contact_amplitudes_over_t=[1,1], detuning=0,
                  endpoint_input='q05_chiral_sector', mode_input='q05_sector_transport',
                  basis=['normalized common g', 'normalized old bright x'],
                  intervals='closed decimal bounds; min then max; effects given as approximate normalized Gram entries',
                  one_contact=one, two_contacts=two)
    return dict(assertions=assertions, outputs={'q05_two_contact_switch':output} if all(assertions.values()) else {})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast','deep'], required=True)
    parser.parse_args()
    result = run()
    print(json.dumps(result, ensure_ascii=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
