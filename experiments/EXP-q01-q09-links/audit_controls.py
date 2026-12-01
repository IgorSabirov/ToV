"""Controls that keep three readings from being collapsed into one another.

Run only through experiments/EXP-q01-q09-links/check.py. Python 3.11+, NumPy, SciPy.

The three distinctions:

1. sqrt(174) and sqrt(108) are radial path lengths of shell handles 00 and 11.
   They are not clock protocols. The two service rules are 5461*d and 7*d;
   both diverge with the number of levels. 8*d/7 is a third, separate clock.
2. At optical length 1.108459096875 the Q07 line contrast 0.000352136275 is
   (f_A - f_B) / f_reference, at two different transverse scales. It is not
   the raw difference of the two frequencies.
3. Strengthening one triangulene bond keeps the kernel index and changes the
   edge excess from ±10/11 to ±8417/9269.
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy.fft import dst
from scipy.linalg import expm, sqrtm
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
CONF = ROOT / 'confinement'
for folder in (ROOT, CONF):
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))

import check_hypotheses as hyp  # noqa: E402
import shell_geometry as shell  # noqa: E402


# Locked readout of EXP-q07-sol-readout at bbc7f293. Deep profile: 95 nodes, 512 steps.
PROBE = dict(
    time_A=0.15,
    time_bracket_B=(0.12, 0.15),
    optical_stations=(512, 1024),
    sample_interval=0.125,
    signal_duration=48.0,
    clock_gain=1.37,
    clock_origin=0.8,
    signal_decimal_places=9,
    size=95,
    geometry_steps=512,
    phases=dict(reference=0.37, A=0.71, B=-0.44),
)
PUBLISHED_CONTRAST_OVER_F0 = 0.000352136275
PUBLISHED_LENGTH = 1.108459096875
PUBLISHED_AMPLITUDE = -0.246165131


def radial_paths():
    """Euclidean length from the hub to the farthest vertex, by handle position."""
    rows = {}
    for detent in ((0, 0), (1, 1), (1, 0), (0, 1)):
        points = shell.vertices(detent)
        squared = {name: sum((coord - hub) ** 2 for coord, hub in zip(tip, shell.HUB))
                   for name, tip in points.items()}
        vertex = max(squared, key=squared.get)
        echoes = shell.radial_packet(points)
        rod = shell.radial_packet(dict(U=tuple(coord + (i == 0) for i, coord in enumerate(shell.HUB))))['U']
        rows[''.join(str(bit) for bit in detent)] = dict(
            farthest_vertex=vertex,
            squared_radius=squared[vertex],
            exact_radius=math.sqrt(squared[vertex]),
            integer_instrument=shell.radial_read(echoes, rod),
        )
    return rows


def clock_rules():
    """Three clock constructions on one homothetic radius sequence. Not the shell radii."""
    d = math.pi * (math.sqrt(11 / 8) + math.sqrt(7)) / 2
    levels = 7
    sequential_events = (4 ** levels - 1) // 3
    return dict(
        d=d,
        levels=levels,
        sequential_events=sequential_events,
        sequential=d * sequential_events,
        simultaneous=levels * d,
        summable=8 * d / 7,
        sequential_events_at_8=(4 ** 8 - 1) // 3,
    )


def _optical_length(tag, time, stations, steps):
    series, constraint = hyp.adm.records(tag, time, stations, steps)
    estimates = {}
    for row in series:
        t0, t1, t2 = row['proper_times']
        estimates[row['N']] = row['N'] * (4 * (t1 - t0) - (t2 - t0)) / 2
    n = max(stations)
    length = (4 * estimates[n] - estimates[n // 2]) / 3
    return length, constraint


def _trace(scale_a, scale_c, phase, model_time, size, places):
    radius = 3.5
    index = np.arange(1, size + 1)
    coordinate = -radius + index * 2 * radius / (size + 1)
    sine = dst(np.eye(size), type=1, axis=0, norm='ortho')
    kinetic = (sine * (index * np.pi / (2 * radius * scale_c)) ** 2) @ sine.T
    operator = kinetic + np.diag(8 * np.pi ** 2 / np.sqrt(5) * np.cosh(2 * coordinate) / scale_a ** 2)
    _, modes = np.linalg.eigh(operator)
    modes = modes[:, :2]
    modes[:, 0] *= np.sign(modes[size // 2, 0])
    modes[:, 1] *= np.sign(np.sum(modes[coordinate > 0, 1]))
    wave = (modes[:, 0] + np.exp(1j * phase) * modes[:, 1]) / np.sqrt(2)
    omega = sqrtm(operator)
    step = expm(-1j * (model_time[1] - model_time[0]) * omega)
    odd = []
    for i in range(len(model_time)):
        odd.append(float((abs(wave) ** 2) @ coordinate))
        if i + 1 < len(model_time):
            wave = step @ wave
    return np.round(odd, places)


def _line_frequency(clock, signal):
    from scipy.interpolate import CubicSpline
    times = np.asarray(clock, float)
    values = np.asarray(signal, float)
    curve = CubicSpline(times, values, extrapolate=False)
    roots = curve.roots(extrapolate=False)
    rising = roots[curve(roots, 1) > 0]
    slope, _offset = np.polyfit(np.arange(len(rising)), rising, 1)
    return float(1 / slope), int(len(rising))


def equal_axis_contrast():
    """Stationary copies of two slices with one optical length and two transverse scales."""
    lock = PROBE
    length_a, constraint_a = _optical_length('A', lock['time_A'], lock['optical_stations'], lock['geometry_steps'])
    time_b = brentq(
        lambda time: _optical_length('B', time, lock['optical_stations'], lock['geometry_steps'])[0] - length_a,
        *lock['time_bracket_B'], xtol=1e-13)
    length_b, constraint_b = _optical_length('B', time_b, lock['optical_stations'], lock['geometry_steps'])
    slices = {}
    for tag, time in (('A', lock['time_A']), ('B', time_b)):
        state = hyp.adm.advance(lambda item: hyp.adm.canonical(item)[0], hyp.adm.initial(tag), time, lock['geometry_steps'])
        slices[tag] = dict(time=time, a=float(np.exp(state[0])), c=float(np.exp(state[1])))
    interval = lock['sample_interval']
    model_time = interval * np.arange(1 + round(lock['signal_duration'] / interval))
    clock = np.round(lock['clock_origin'] + lock['clock_gain'] * model_time, 9)
    frequencies = {}
    setups = {
        'reference': (1.0, 1.0, lock['phases']['reference']),
        'A': (slices['A']['a'], slices['A']['c'], lock['phases']['A']),
        'B': (slices['B']['a'], slices['B']['c'], lock['phases']['B']),
    }
    for name, (scale_a, scale_c, phase) in setups.items():
        signal = _trace(scale_a, scale_c, phase, model_time, lock['size'], lock['signal_decimal_places'])
        frequencies[name], crossings = _line_frequency(clock, signal)
        setups[name] = dict(a=scale_a, c=scale_c, crossings=crossings)
    reference = frequencies['reference']
    raw_difference = frequencies['A'] - frequencies['B']
    over_reference = raw_difference / reference
    return dict(
        optical_length_A=length_a,
        optical_length_B=length_b,
        time_B=time_b,
        transverse_a=dict(A=slices['A']['a'], B=slices['B']['a']),
        axial_c=dict(A=slices['A']['c'], B=slices['B']['c']),
        frequency=frequencies,
        frequency_over_reference=dict(A=frequencies['A'] / reference, B=frequencies['B'] / reference),
        raw_frequency_difference=raw_difference,
        contrast_over_reference=over_reference,
        max_constraint=max(constraint_a, constraint_b),
        crossings={name: row['crossings'] for name, row in setups.items()},
    )


def own_grid_stamps(journal):
    """Q04 sample times are pi/(2*gap) of that grid's own eigenvalues."""
    rows = []
    for grid in journal['grids']:
        low, high = grid['eigenvalues']
        gap = math.sqrt(high) - math.sqrt(low)
        own_quarter = math.pi / (2 * gap)
        sample = grid['trajectory'][1]
        rows.append(dict(
            points=grid['points'],
            own_gap=gap,
            own_quarter=own_quarter,
            stamped_time=sample['t'],
            imaginary_quadrature=sample['C'][1],
            stamp_minus_own_quarter=sample['t'] - own_quarter,
        ))
    return rows


def arc_prices_and_flights():
    rings = hyp.ring_tests()
    dynamics = {tag: hyp.independent_dynamics(tag) for tag in ('A', 'B')}
    matched = hyp.same_length(1.10, dynamics)
    flights = {tag: matched[tag]['flight_interval'] for tag in ('A', 'B')}
    return dict(rings=rings, flights_0_to_4=flights, circumference={tag: matched[tag]['circumference'] for tag in ('A', 'B')})


def controls(triangulene_rows, gauge, q04_journal):
    radii = radial_paths()
    clocks = clock_rules()
    spectrum = equal_axis_contrast()
    stamps = own_grid_stamps(q04_journal)
    arcs = arc_prices_and_flights()
    signs = {str(sign): count for sign, count in arcs['rings']['translated_signs'].items()}
    clean, strengthened = triangulene_rows
    record = dict(
        radial_paths=radii,
        clocks=clocks,
        equal_axis=spectrum,
        q04_stamps_from_own_gap=stamps,
        arc=dict(
            signs_positive_negative_zero=[signs.get('1'), signs.get('-1'), signs.get('0')],
            mean_h=arcs['rings']['mean'],
            local_pair_positions_h=arcs['rings']['A_local_pair_positions'],
            flights_0_to_4=arcs['flights_0_to_4'],
        ),
        triangulene=dict(
            kernel=[clean['kernel_dimension'], strengthened['kernel_dimension']],
            edge_excess_full=[clean['edge_excess_full'], strengthened['edge_excess_full']],
            max_bond_energy_change=[clean['max_bond_energy_change'], strengthened['max_bond_energy_change']],
        ),
        gauge_archive=dict(
            file_W=gauge['archived_W'],
            recomputed_W=gauge['mean_W'],
            max_errors=gauge['max_errors'],
        ),
    )
    bond_residual = max(clean['max_bond_energy_change'], strengthened['max_bond_energy_change'])
    finest = stamps[-1]
    assertions = dict(
        radii_are_handle_paths=(
            radii['00']['squared_radius'] == 174
            and radii['11']['squared_radius'] == 108
            and radii['10']['squared_radius'] == 174
            and radii['01']['squared_radius'] == 174
            and radii['00']['farthest_vertex'] == 'Y'
            and radii['11']['farthest_vertex'] == 'Z'
        ),
        clocks_are_not_those_radii=(
            clocks['sequential_events'] == 5461
            and clocks['sequential_events_at_8'] > clocks['sequential_events']
            and clocks['simultaneous'] > clocks['summable']
            and abs(clocks['d'] - math.sqrt(174)) > 1
            and abs(clocks['d'] - math.sqrt(108)) > 1
            and abs(clocks['sequential'] - 32754.304737) < 1e-3
            and abs(clocks['simultaneous'] - 41.985009) < 1e-3
            and abs(clocks['summable'] - 6.854695) < 1e-3
        ),
        contrast_is_over_reference=(
            abs(spectrum['optical_length_A'] - PUBLISHED_LENGTH) < 1e-9
            and abs(spectrum['optical_length_B'] - PUBLISHED_LENGTH) < 1e-9
            and spectrum['max_constraint'] < 1e-8
            and abs(spectrum['transverse_a']['A'] - spectrum['transverse_a']['B']) > 1e-3
            and abs(spectrum['contrast_over_reference'] - PUBLISHED_CONTRAST_OVER_F0) < 1e-12
            and abs(spectrum['raw_frequency_difference'] - PUBLISHED_CONTRAST_OVER_F0) > 1e-4
            and spectrum['crossings']['A'] >= 5
            and spectrum['crossings']['B'] >= 5
        ),
        index_kept_edge_changes=(
            clean['kernel_dimension'] == 2
            and strengthened['kernel_dimension'] == 2
            and clean['edge_excess_full'] == '10/11'
            and strengthened['edge_excess_full'] == '8417/9269'
            and clean['edge_excess_empty'] == '-10/11'
            and strengthened['edge_excess_empty'] == '-8417/9269'
            and bond_residual < 3.34e-16
        ),
        archived_quadrature_differs=(
            gauge['archived_W'] == 0.1691287402787757
            and abs(gauge['mean_W'] - 0.1691287402787761) < 1e-16
            and abs(gauge['mean_W'] - gauge['archived_W']) > 1e-16
            and 8.9e-16 < gauge['max_errors']['covariance'] < 9.0e-16
            and 1.19e-14 < gauge['max_errors']['det_formula'] < 1.22e-14
            and 9.3e-14 < gauge['max_errors']['eigen_product'] < 9.5e-14
        ),
        arc_signs_prices_and_flights=(
            signs == {'1': 7, '-1': 4, '0': 13}
            and arcs['rings']['mean'] == '1/36'
            and arcs['rings']['A_local_pair_positions']['3/2'] == 2
            and arcs['rings']['A_local_pair_positions']['5/3'] == 1
            and arcs['rings']['A_local_pair_positions']['11/6'] == 0
            and arcs['rings']['A_local_pair_positions']['4/3'] == 3
            and arcs['rings']['A_local_pair_positions']['2'] == 23
            and round(arcs['flights_0_to_4']['A'], 9) == 0.199775143
            and round(arcs['flights_0_to_4']['B'], 9) == 0.204720248
        ),
        q04_stamps_use_own_grid_gap=(
            all(abs(row['stamp_minus_own_quarter']) < 1e-12 for row in stamps)
            and round(finest['imaginary_quadrature'], 9) == PUBLISHED_AMPLITUDE
            and abs(finest['stamped_time'] - 1.28153265359931) > 1e-5
        ),
    )
    assertions = {name: bool(value) for name, value in assertions.items()}
    return dict(record=record, assertions=assertions)
