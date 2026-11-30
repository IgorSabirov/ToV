"""Finite chiral tight-binding experiment. All matrix and root counts are exact."""
import argparse
from fractions import Fraction
import json
from math import comb, gcd, lcm


CORNERS = [(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)]
SCALE = 4  # Entries of the integer matrix represent 4 H/t.
INTERFACE = "IF-Q05-Q10-CHIRAL"
OUTPUT = "q05_chiral_sector"


def flake(side):
    colors = [set(), set()]
    edges = set()
    for i in range(side):
        for j in range(side - i):
            face = [(3*i + x, i + 2*j + y) for x, y in CORNERS]
            for k, site in enumerate(face):
                colors[k % 2].add(site)
                edges.add(tuple(sorted((site, face[k-1]))))
    a, b = sorted(colors, key=len)
    sites = sorted(a) + sorted(b)
    bonds = sorted(tuple(sorted((sites.index(x), sites.index(y)))) for x, y in edges)
    assert not (a & b) and all(i < len(a) <= j for i, j in bonds)
    return sites, len(a), bonds


def matrix(n, bonds):
    h = [[0]*n for _ in range(n)]
    for i, j in bonds:
        h[i][j] = h[j][i] = SCALE
    return h


def rank(matrix):
    """Gaussian elimination over Q, independent of the spectral calculation."""
    a = [list(map(Fraction, row)) for row in matrix]
    r = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        for i in range(r + 1, len(a)):
            ratio = a[i][col] / a[r][col]
            if ratio:
                a[i] = [x - ratio*y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def spectral_data(h):
    """Faddeev–LeVerrier for det(xI-h). Keep q(h), where det=x^k q, q(0)!=0."""
    n = len(h)
    rows = [[(j, w) for j, w in enumerate(row) if w] for row in h]
    b = [[int(i == j) for j in range(n)] for i in range(n)]
    poly = [1]
    deflated, numerator = poly[:], b
    for order in range(1, n + 1):
        b = [[sum(w*b[k][j] for k, w in row) for j in range(n)] for row in rows]
        trace = sum(b[i][i] for i in range(n))
        assert trace % order == 0
        c = -trace // order
        poly.append(c)
        for i in range(n):
            b[i][i] += c
        if c:
            deflated, numerator = poly[:], b
    assert not any(any(row) for row in b)  # Cayley–Hamilton
    projector = [[Fraction(x, deflated[-1]) for x in row] for row in numerator]
    return n + 1 - len(deflated), deflated, projector


def roots_above(poly, x):
    """Sign variations of det((X+x)I-h), after deflation, count roots > x."""
    n = len(poly)-1
    p, d = x.numerator, x.denominator
    # Coefficient of X^k, multiplied by the positive denominator d^(n-k).
    ascending = poly[::-1]
    shifted = [sum(ascending[j]*comb(j, k)*p**(j-k)*d**(n-j)
                   for j in range(k, n+1)) for k in range(n+1)]
    signs = [c > 0 for c in shifted if c]
    return sum(a != b for a, b in zip(signs, signs[1:])), shifted[0] == 0


def gap_interval(poly, h):
    """Enclose the nearest nonzero |E|/t in a closed interval of width 1e-8."""
    unit = 10**8
    lo, hi = 0, max(sum(map(abs, row)) for row in h)*unit//SCALE + 1
    while hi - lo > 1:
        mid = (lo + hi)//2
        x = Fraction(mid*SCALE, unit)
        above_left, at_left = roots_above(poly, -x)
        above_right, _ = roots_above(poly, x)
        if above_left - above_right + int(at_left):
            hi = mid
        else:
            lo = mid
    return [f"{Fraction(value, unit)}" for value in (lo, hi)]


def characterize(h, na, edge_sites):
    n = len(h)
    r = rank([row[na:] for row in h[:na]])
    k, poly, projector = spectral_data(h)
    weights = [row[i] for i, row in enumerate(projector)]
    assert k == n-rank(h) == sum(weights) and all(0 <= w <= 1 for w in weights)
    chiral = all(not w or (i < na) != (j < na)
                 for i, row in enumerate(h) for j, w in enumerate(row))
    if chiral:
        assert k == n-2*r and sum(weights[:na]) == na-r
    return dict(rank_Q=r, ker_Q=n-na-r, ker_Q_adjoint=na-r, index_Q=n-2*na,
                chiral=chiral, zero_modes=k, gap_to_nonzero_t=gap_interval(poly, h),
                edge_projector_trace=str(sum(weights[i] for i in edge_sites)),
                port_weights=[str(w) for w in weights])


def basis_on_b(projector, na):
    """Two primitive integer columns spanning the rank-two nullspace on B."""
    columns = []
    for row in projector[na:]:  # Real symmetric, so a row also represents a column.
        if any(row[:na]):
            raise ValueError("Kernel is not supported on B")
        values = row[na:]
        scale = lcm(*(w.denominator for w in values))
        integers = [int(w*scale) for w in values]
        if rank(columns + [integers]) > len(columns):
            norm = gcd(*integers)
            columns.append([w//norm for w in integers])
        if len(columns) == 2:
            return columns
    raise ValueError("Expected two independent vectors")


def archive_control():
    # R143 C6+1, t=g=1. Real seam signs at flux 0 and pi.
    weights = []
    for phase in (1, -1):
        bonds = [(0, 3), (0, 5), (0, 6), (1, 3), (1, 4), (2, 4), (2, 5)]
        h = matrix(7, bonds)
        h[0][5] = h[5][0] = phase*SCALE
        k, _, projector = spectral_data(h)
        assert k == 1 and rank([row[3:] for row in h[:3]]) == 3
        weights.append(str(projector[-1][-1]))
    return weights


def run():
    sites, na, bonds = flake(3)
    n = len(sites)
    a, b = 0, na  # Fixed port coordinates in the lexicographic A,B basis.
    h0 = matrix(n, bonds)
    edge_sites = [i for i, row in enumerate(h0) if sum(map(bool, row)) == 2]
    cases = {}
    for name in ('clean', 'bond', 'isolate_A', 'onsite_A', 'onsite_B', 'mass'):
        h = [row[:] for row in h0]
        if name == 'bond':
            h[a][b] = h[b][a] = 6
        if name == 'isolate_A':
            for j in range(n):
                h[a][j] = h[j][a] = 0
        if name == 'onsite_A':
            h[a][a] = 1
        if name == 'onsite_B':
            h[b][b] = 1
        if name == 'mass':
            for i in range(n):
                h[i][i] = -1 if i < na else 1
        cases[name] = characterize(h, na, edge_sites)
        if name == 'mass':
            cases[name]['multiplicity_at_plus_quarter'] = n-rank([
                [v-int(i == j) for j, v in enumerate(row)] for i, row in enumerate(h)])
    h1 = [row[:] for row in h0]
    h1[a][b] = h1[b][a] = 6
    k0, _, p0 = spectral_data(h0)
    k1, _, p1 = spectral_data(h1)
    shared = n - rank(h0 + h1)
    overlap = sum(p0[i][j]*p1[j][i] for i in range(n) for j in range(n))
    quench = dict(shared_zero_modes=shared, initial_state='rho=P_clean/2', U='identity',
                  basis_encoding='two spanning vectors in B site order; all A amplitudes zero',
                  clean_basis=basis_on_b(p0, na), bond_basis=basis_on_b(p1, na),
                  observable='Tr(P_bond rho) immediately after the sudden bond change',
                  survival_probability=str(overlap/k0),
                  common_line_probability='1', orthogonal_line_probability=str(overlap-shared))
    onsite_counts = []
    for i in range(n):
        h = [row[:] for row in h0]
        h[i][i] = 1
        onsite_counts.append(n-rank(h))
    single_cuts = []
    for i, j in bonds:
        h = [row[:] for row in h0]
        h[i][j] = h[j][i] = 0
        single_cuts.append(n-rank(h))
    sizes = []
    for side in (2, 3, 4, 5):
        points, small, pairs = flake(side)
        m = matrix(len(points), pairs)
        r = rank([row[small:] for row in m[:small]])
        sizes.append([side, small, len(points)-small, r, len(points)-2*r])
    donor = archive_control()
    base = cases['clean']
    checks = dict(
        archive_port=donor == ['4/7', '0'],
        graph=(n, na, len(bonds), len(edge_sites), sites[a], sites[b]) ==
              (22, 10, 27, 12, (-1,-1), (-2,0)) and (a,b) in bonds,
        clean_core=base['chiral'] and base['ker_Q'] == 2 and base['ker_Q_adjoint'] == 0,
        edge_and_port=(base['edge_projector_trace'], base['port_weights'][b]) == ('20/11','2/11'),
        bond_moves_local_weight=cases['bond']['zero_modes'] == 2 and
                               cases['bond']['port_weights'][b] != base['port_weights'][b],
        rank_loss_adds_pair=(cases['isolate_A']['rank_Q'], cases['isolate_A']['ker_Q'],
                             cases['isolate_A']['ker_Q_adjoint']) == (9, 3, 1),
        sudden_change=(k0, k1, shared) == (2, 2, 1) and 1 < overlap < 2,
        local_breaking=onsite_counts == [2]*na + [1]*(n-na),
        all_single_bond_cuts=single_cuts == [2]*len(bonds),
        mass_breaking=cases['mass']['zero_modes'] == 0 and
                      cases['mass']['multiplicity_at_plus_quarter'] == 2,
        chirality_classes=[name for name, c in cases.items() if c['chiral']] ==
                          ['clean','bond','isolate_A'],
        size_controls=all(r == small and k == side-1 for side,small,large,r,k in sizes))
    output = dict(producer='Q-05', recipient='Q10', interface=INTERFACE,
                  model='Finite spinless [3]triangulene, open boundary, t>0, E=0 fixed',
                  basis_order='A then B; each sublattice sorted by (x,y)', sites=sites,
                  n_A=na, n_B=n-na, edge_sites=edge_sites, ports=dict(A=a, B=b),
                  bonds=bonds, units='E/t; squared projection of a unit site vector',
                  grading='Gamma=(-I_A,+I_B); Q maps B to A',
                  interventions=dict(clean='all listed bonds +t; zero diagonal',
                                     bond='replace bond (port A,port B) by +3t/2',
                                     isolate_A='zero all bonds at port A; keep site',
                                     onsite_A='add +(t/4)|a><a| at port A',
                                     onsite_B='add +(t/4)|b><b| at port B',
                                     mass='add (t/4)Gamma'),
                  cases=cases, sudden_bond_change=quench,
                  single_bond_cut_nullities=single_cuts, single_site_quarter_nullities=onsite_counts,
                  finite_sizes=dict(columns=['side','n_A','n_B','rank_Q','zero_modes'], rows=sizes),
                  scope='Finite one-particle Hamiltonian. Physical source and coupling to geometry open.')
    return dict(assertions=checks, archive_C6_plus_1=donor,
                outputs={OUTPUT: output} if all(checks.values()) else {})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast','deep'], required=True)
    parser.parse_args()  # Both profiles exhaust the same finite controls.
    result = run()
    print(json.dumps(result, ensure_ascii=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
