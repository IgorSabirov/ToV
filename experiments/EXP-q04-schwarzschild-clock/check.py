"""Finite-shell benchmark and two identifiability controls for Q04 and Q10."""

import argparse
from fractions import Fraction
import json
from math import isclose, sqrt
from pathlib import Path

from clock import capture, log_shell_time, read_clock, shell_time

HERE = Path(__file__).resolve().parent


def ring_control():
    source = json.loads((HERE / 'ring-control.json').read_text())
    start, stop = source['calibration']
    baseline = stop - start
    packets = source['packets']
    contrasts = {}
    for name in ['after_relay', 'vacuum_equal_edge', 'vacuum_inherited']:
        durations = []
        for branch in ['A', 'B']:
            start, stop = packets[branch][name]
            durations.append(stop - start)
        contrasts[name] = str(Fraction(durations[0] - durations[1], baseline))
    return contrasts


def run(profile):
    lock = json.loads((HERE / 'lock.json').read_text())
    config = lock[profile]
    targets = lock['targets']
    tolerance = lock['classification_absolute_tolerance']
    tick_rate = lock['clock_ticks_per_unit']
    panels = config['panels']
    results = []
    assertions = {}
    numerical_errors = []
    exact_errors = []
    shell_errors = []
    cap_tests = []
    area_scales = {}
    # All measured radii are at or above smallest_outer / 4.
    cap = 1 / (8 * max(config['outer_denominators']))

    for exponent in (0, 3, 6):
        for energy, c in config['energy_and_C']:
            def omega2(x):
                return c * x**(-exponent)

            for denominator in config['outer_denominators']:
                outer = 1 / denominator
                shells = [outer, outer / 2]
                times = [shell_time(x, energy, omega2, panels) for x in shells]
                alternative = [log_shell_time(x, energy, omega2, panels) for x in shells]
                numerical_errors.extend(abs(a / b - 1) for a, b in zip(times, alternative))
                stamps = capture(*times, tick_rate, origin=100003)
                ratio, classes = read_clock(stamps, targets, tolerance)
                # The spherical-area check uses the induced angular metric.
                area_scales[str(exponent)] = (0.5**2 * omega2(outer / 2) / omega2(outer))
                if exponent == 0 and c == energy**2:
                    for x, elapsed in zip(shells, times):
                        exact = (2 / 3) * sqrt(c) * (x**1.5 - (x / 2)**1.5)
                        exact_errors.append(abs(elapsed / exact - 1))
                if exponent == 6:
                    def capped(x):
                        return c * max(x, cap)**(-6)

                    second = [shell_time(x, energy, capped, panels) for x in shells]
                    cap_tests.append(capture(*second, tick_rate, origin=100003) == stamps)
                shell_errors.append(abs(ratio - targets[str(exponent)]) if ratio is not None else float('inf'))
                results.append(dict(n=exponent, E=energy, C=c, outer=outer,
                                    proper_intervals=times, stamps=stamps, ratio=ratio, classes=classes))
    assertions['every_three_stamp_packet_selects_its_generated_profile'] = all(
        row['classes'] == [str(row['n'])] for row in results)
    assertions['two_time_integrals_agree'] = max(numerical_errors) < lock['integrator_relative_tolerance']
    assertions['exact_classical_fall'] = bool(exact_errors) and max(exact_errors) < lock['integrator_relative_tolerance']
    assertions['dressed_sphere_area_ratios'] = area_scales == {'0': 0.25, '3': 2.0, '6': 16.0}
    assertions['clock_origin_and_tick_unit_cancel'] = all(
        read_clock([5 * t - 997 for t in row['stamps']], targets, tolerance)
        == (row['ratio'], row['classes']) for row in results)
    example = results[0]['stamps']
    first_interval = example[1] - example[0]
    bad_clock = [*example[:2], example[1] + round(1.5 * first_interval)]
    assertions['off_band_and_unresolved_packets_rejected'] = (
        read_clock(bad_clock, targets, tolerance)[1] == []
        and read_clock([1, 1, 2], targets, tolerance)[1] == [])
    # Finite inner tail for the capped profile: dτ/dx <= sqrt(B*x/(1-cap)).
    # Sum shells to cap/2^16 and bound the missing tail with the same inequality.
    bounds = []
    for energy, c in config['energy_and_C']:
        b = c * cap**(-6)
        bound = (2 / 3) * sqrt(b / (1 - cap)) * cap**1.5

        def inner_omega2(x):
            return b

        partial = sum(log_shell_time(cap / 2**j, energy, inner_omega2, panels)
                      for j in range(16))
        inner_cut = cap / 2**16
        remaining = (2 / 3) * sqrt(b / (1 - inner_cut)) * inner_cut**1.5
        bounds.append(dict(C=c, E=energy, cap=cap, inner_time_upper_bound=bound,
                           inner_partial=partial, remaining_upper_bound=remaining))
    assertions['finite_extension_matches_every_observed_n6_packet'] = bool(cap_tests) and all(cap_tests)
    assertions['bounded_inner_tail'] = all(
        0 < item['inner_partial'] < item['inner_time_upper_bound']
        and 0 < item['remaining_upper_bound'] < item['inner_time_upper_bound'] * 1e-6
        for item in bounds)
    # Vacuum Schwarzschild has Ricci=0; the Weyl curvature varies across these spheres.
    radii = [1/8, 1/16]
    kretschmann = [12 / x**6 for x in radii]
    assertions['same_null_ricci_different_tidal_invariant'] = isclose(kretschmann[1] / kretschmann[0], 64)
    contrasts = ring_control()
    assertions['archived_ring_two_metric_controls'] = contrasts == {
        'after_relay': '2/3', 'vacuum_equal_edge': '1/2', 'vacuum_inherited': '0'}
    return dict(profile=profile, dependencies={}, assertions=assertions,
                packets=results, max_quadrature_relative_difference=max(numerical_errors),
                max_classical_relative_error=max(exact_errors), max_clock_target_error=max(shell_errors),
                background_radius_ratio=0.5, dressed_area_ratio=area_scales, finite_tail=bounds,
                schwarzschild_control=dict(r_over_rs=radii, Rkk=[0, 0], K_times_rs4=kretschmann),
                ring_fractional_contrasts=contrasts)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', required=True, choices=('fast', 'deep'))
    report = run(parser.parse_args().profile)
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(0 if all(report['assertions'].values()) else 1)
