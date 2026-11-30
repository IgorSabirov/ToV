"""Q04 on one Fourier orbit of compact Sol. All lengths are in model units."""
import argparse
import cmath
import json
import math

ELL = 2 * math.log((1 + math.sqrt(5)) / 2)
NU = 8 * math.pi**2 / math.sqrt(5)


def parts(z):
    return [z.real, z.imag]


def packet(w, phase):
    """Normalized L²(dw) packet with sigma=ell and momentum phase/ell."""
    amplitude = math.exp(-0.5 * (w / ELL)**2) / math.sqrt(ELL * math.sqrt(math.pi))
    return amplitude * cmath.exp(1j * phase * w / ELL)


def cell_integral(origin, n, phase, steps=32, b=1):
    """Composite Simpson integral of f_n^* f_{n+1} on the chosen strip."""
    h = ELL / steps
    total = 0j
    for j in range(steps + 1):
        z = origin + j * h
        w = z + (n + 0.25) * ELL
        weight = 1 if j in (0, steps) else 4 if j % 2 else 2
        left = b**(-0.25) * packet(w, phase)
        right = b**(-0.25) * packet(w + ELL, phase)
        total += weight * math.sqrt(b) * left.conjugate() * right
    return total * h / 3


def lift_controls():
    rows = []
    for phase in (0., math.pi/3, -math.pi/3):
        exact = math.exp(-0.25) * cmath.exp(1j * phase)
        for origin in (-3 * ELL, 0., ELL/3, 4 * ELL):
            measured = sum(cell_integral(origin, n, phase) for n in range(-18, 19))
            rows.append(dict(phase=phase, strip_origin_over_ell=origin/ELL,
                             coherence=parts(measured), analytic_error=abs(measured - exact),
                             single_label_n0=parts(cell_integral(origin, 0, phase))))
    return rows


def sturm_count(diagonal, off, energy):
    """Number of eigenvalues below energy from pivots of the tridiagonal matrix."""
    pivot = 1.
    count = 0
    for i, value in enumerate(diagonal):
        pivot = value - energy - (off**2 / pivot if i else 0.)
        if abs(pivot) < 1e-24:
            pivot = -1e-24
        count += pivot < 0.
    return count


def lowest_parity_mode(diagonal, off, parity):
    # The two central sites have opposite coordinates, with no site at zero.
    d = diagonal.copy()
    d[0] += parity * off
    low, high = 0., d[0] + abs(off) + 1.
    for _ in range(65):
        middle = (low + high) / 2
        if sturm_count(d, off, middle):
            high = middle
        else:
            low = middle
    value = (low + high) / 2
    # Inverse iteration below the root. The positive half-mode fixes its phase.
    pivots = [d[0] - value + 1.e-5]
    for element in d[1:]:
        pivots.append(element - value + 1.e-5 - off**2 / pivots[-1])
    vector = [1.] * len(d)
    for _ in range(3):
        for i in range(1, len(d)):
            vector[i] -= off * vector[i-1] / pivots[i-1]
        vector[-1] /= pivots[-1]
        for i in range(len(d)-2, -1, -1):
            vector[i] = (vector[i] - off * vector[i+1]) / pivots[i]
        norm = math.sqrt(sum(x*x for x in vector) * 2)
        vector = [x/norm for x in vector]
    return value, [parity*x for x in reversed(vector)] + vector


def shift(vector, h):
    # Dirichlet endpoints and zero extension. Interpolate the pullback w -> w+ell.
    offset = ELL / h
    cells = math.floor(offset)
    weight = offset - cells
    padded = vector + [0.] * (cells + 2)
    return [(1 - weight)*padded[i+cells] + weight*padded[i+cells+1]
            for i in range(len(vector))]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def evolve(points, half_width=3.75):
    h = 2 * half_width / (points + 1)
    off = -1 / h**2
    diagonal = [-2*off + NU*math.cosh(2*(i+0.5)*h) for i in range(points//2)]
    roots, modes = zip(*(lowest_parity_mode(diagonal, off, parity) for parity in (1,-1)))
    gap = math.sqrt(roots[1]) - math.sqrt(roots[0])
    translated = [shift(v, h) for v in modes]
    matrix = [[dot(v, tv) for tv in translated] for v in modes]
    phases = (0., math.pi/2, math.pi, 3*math.pi/2, 2*math.pi)
    trajectory = []
    for phase in phases:
        coeff = cmath.exp(-1j * phase)
        c = (matrix[0][0] + matrix[1][1] + coeff*matrix[0][1] + coeff.conjugate()*matrix[1][0])/2
        trajectory.append(dict(t=phase/gap, C=parts(c)))
    return dict(points=points, half_width=half_width, eigenvalues=list(roots),
                shift_matrix=matrix, trajectory=trajectory)


def experiment(profile):
    lifts = lift_controls()
    sizes = (600, 1200, 2400) if profile == 'deep' else (600, 1200)
    grids = [evolve(n) for n in sizes]
    finest = grids[-1]
    wide = evolve(sizes[-1] * 6 // 5, half_width=4.5)
    series = finest['trajectory']
    quarter = complex(*series[1]['C'])
    previous = complex(*grids[-2]['trajectory'][1]['C'])
    same_mesh_wide = complex(*wide['trajectory'][1]['C'])
    changed_state = [row['coherence'] for row in lifts if row['strip_origin_over_ell'] == 0]
    geometry = []
    for b in (1,4):
        # The same normalized unfolded state in the identified L²(dw) spaces.
        value = sum(cell_integral(0., n, math.pi/3, b=b) for n in range(-18, 19))
        geometry.append(dict(b=b, C_at_t0=parts(value),
                             axial_length=math.sqrt(b)*ELL, scalar_curvature=-2/b))
    error = max(row['analytic_error'] for row in lifts)
    assertions = {
        'all_complex_cell_sums_match_analytic_packet': error < 1.e-12,
        'retaining_a_single_label_detects_a_spurious_lift_effect':
            abs(complex(*lifts[1]['single_label_n0']) - complex(*lifts[3]['single_label_n0'])) > 0.1,
        'conjugate_preparations_distinguished_by_imaginary_quadrature':
            abs(changed_state[1][0] - changed_state[2][0]) < 1.e-12 and
            changed_state[1][1] - changed_state[2][1] > 1.3,
        'two_lowest_modes_match_archive':
            max(abs(x-y) for x,y in zip(finest['eigenvalues'], (43.95731,61.71258))) < 0.002,
        'oriented_quarter_beat_matches_archive':
            abs(quarter-complex(-0.13377,-0.24617)) < 5.e-5 and abs(series[1]['t'] - 1.28155) < 1.e-4,
        'grid_refinement': abs(quarter-previous) < 1.e-4,
        'larger_box_at_nearly_equal_spacing': abs(quarter-same_mesh_wide) < 2.e-5,
        'three_quarters_and_return':
            abs(complex(*series[3]['C'])-quarter.conjugate()) < 1.e-12 and
            abs(complex(*series[-1]['C'])-complex(*series[0]['C'])) < 1.e-12,
        'same_initial_reading_on_two_geometries':
            abs(complex(*geometry[0]['C_at_t0']) - complex(*geometry[1]['C_at_t0'])) < 1.e-12 and
            geometry[1]['axial_length'] == 2*geometry[0]['axial_length'] and
            geometry[1]['scalar_curvature'] == geometry[0]['scalar_curvature']/4,
    }
    return dict(assertions=assertions, lifts=lifts, grids=grids, wider_box=wide,
                q10_input=dict(background_register=dict(monodromy=[[2,1],[1,1]], k0=[1,0],
                    ell=ELL, nu=NU, b_evolution=1, realization='Friedrichs on L2(R,dw)',
                    cell_index='REPR', units='model'),
                    sol_coherence_control=dict(complex_order=['real','imaginary'], lift_max_error=error,
                    packet_positive_phase=changed_state[1], packet_negative_phase=changed_state[2],
                    initial=series[0], quarter_beat=series[1], energy_weights=[0.5,0.5],
                    geometry_at_fixed_packet=geometry)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast','deep'], default='fast')
    result = experiment(parser.parse_args().profile)
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
