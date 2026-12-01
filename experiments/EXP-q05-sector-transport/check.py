"""Whole-sector transport on the two Q05 nullspaces, exact rational controls."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path


PACKET = Path(__file__).resolve().parents[2] / 'closure/inputs/q05_chiral_sector.json'


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def solve(a, b):
    """Gauss–Jordan elimination on an invertible rational matrix."""
    rows = [list(map(F, row)) + [F(y)] for row, y in zip(a, b)]
    for col in range(len(rows)):
        pivot = next(i for i in range(col, len(rows)) if rows[i][col])
        rows[col], rows[pivot] = rows[pivot], rows[col]
        divisor = rows[col][col]
        rows[col] = [v/divisor for v in rows[col]]
        for i, row in enumerate(rows):
            if i != col and row[col]:
                rows[i] = [v-row[col]*w for v, w in zip(row, rows[col])]
    return [row[-1] for row in rows]


def integer_modes(packet):
    """Read both B bases. Their first columns represent the bright lines at b."""
    change = packet['sudden_bond_change']
    x, second = change['clean_basis']
    y, other = change['bond_basis']
    b = packet['ports']['B'] - packet['n_A']
    common = [x[b]*v-second[b]*u for u, v in zip(x, second)]
    # Establish membership in the final basis and orthogonality to both bright lines.
    common_new = [y[b]*v-other[b]*u for u, v in zip(y, other)]
    assert dot(common, common)*dot(common_new, common_new) == dot(common, common_new)**2 > 0
    assert common[b] == dot(common, x) == dot(common, y) == 0
    assert x[b]*y[b] > 0
    return x, y, common


def cayley_midpoint(packet, x, y, common):
    """Act on x (real B input) by (I+iH/2)^-1(I-iH/2) at bond strength 5t/4."""
    na, nb = packet['n_A'], packet['n_B']
    a, b = packet['ports']['A'], packet['ports']['B']
    q = [[F(0)]*nb for _ in range(na)]
    for i, j in packet['bonds']:
        q[i][j-na] = F(5, 4) if (i, j) == (a, b) else F(1)
    assert all(dot(row, common) == 0 for row in q)
    cols = list(zip(*q))
    gram = [[int(i == j) + dot(u, v)/4 for j, v in enumerate(cols)] for i, u in enumerate(cols)]
    z = solve(gram, x)
    out_b = [2*v-u for v, u in zip(z, x)]
    imag_a = [-dot(row, z) for row in q]
    assert dot(out_b, out_b)+dot(imag_a, imag_a) == dot(x, x) and dot(common, out_b) == 0
    retained = F(dot(y, out_b)**2, dot(y, y)*dot(x, x))
    return 1-retained


def run():
    packet = json.loads(PACKET.read_bytes())
    x, y, common = integer_modes(packet)
    na = packet['n_A']
    b = packet['ports']['B']-na
    xx, yy, xy = dot(x, x), dot(y, y), dot(x, y)
    local = x[b]*y[b]
    outside = xy-local
    assert 0 < local < xy
    loss = 1-F(xy**2, xx*yy)
    swap_loss = 1-F(outside**2, xx*yy)
    midpoint_loss = cayley_midpoint(packet, x, y, common)
    clean = packet['cases']['clean']['port_weights']
    final = packet['cases']['bond']['port_weights']
    changed = [i for i, (old, new) in enumerate(zip(clean, final)) if F(old) != F(new)]
    # H=I-2 dd^T/(d^T d), d=x/sqrt(xx)-y/sqrt(yy).
    # Entry d_i is zero iff normalized coordinates have the same sign and square.
    support = [na+i for i, (u, v) in enumerate(zip(x, y)) if u*v < 0 or u*u*yy != v*v*xx]
    checks = dict(identity=loss == F(194, 9269), mixed=loss/2 == F(97, 9269),
                  local_bound_tight=outside > 0 and local > 0 and outside+local == xy,
                  swap_worse=loss < swap_loss < 1, cayley_whole_graph=0 < midpoint_loss < loss,
                  minimal_support=changed == support == list(range(na, na+packet['n_B'])),
                  reflection=dot(common, x) == dot(common, y) == 0 and 0 < xy*xy < xx*yy)
    record = dict(producer='Q-05', recipient='Q10', interface='IF-Q05-Q10-CHIRAL',
                  sectors='q05_chiral_sector: clean -> bond; A,B order from that input',
                  quantity='largest probability outside the target sector over normalized pure inputs',
                  vectors_on_B=dict(common=common, old_bright=x, new_bright=y),
                  squared_norms=dict(common=dot(common, common), old_bright=xx, new_bright=yy),
                  exact_worst_leakage=dict(identity=str(loss), final_H_evolution_all_times=str(loss),
                       endpoint_unitaries_infimum=str(loss), endpoint_swap=str(swap_loss),
                       cayley_midpoint_dt_1=str(midpoint_loss), householder='0'),
                  exact_leakage_for_mixed_identity=str(loss/2),
                  endpoint_bright_amplitude=dict(outside=outside, coefficient_Ubb=local,
                                                 denominator_squared=xx*yy),
                  required_support_sites=changed, householder_support_sites=support,
                  scope='Endpoint bound assumes U is identity on all other sites. Cayley duration hbar/t; reflector is constructed from both endpoint sectors.')
    return dict(assertions=checks, outputs={'q05_sector_transport': record} if all(checks.values()) else {})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast', 'deep'), required=True)
    parser.parse_args()  # Both profiles use exact arithmetic on the entire preparation.
    report = run()
    print(json.dumps(report, ensure_ascii=False))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
