"""Compare blinded return stamps to the two locked circumference predictions."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import random
import subprocess
import sys

import numpy
import scipy

from capture import embeddings, first_return_route, gated_capture, prepare, vacuum_capture

HERE = Path(__file__).resolve().parent


def address(name):
    op, *parts = name
    if op == 'atom':
        return str(parts[0])
    return {'l':'L', 'r':'R', 'v':'J'}[op] + '(' + ','.join(map(address, parts)) + ')'


def decode(reference, packets):
    keys = list(packets)
    random.Random(184).shuffle(keys)
    payload = {'reference': reference, 'packets': [packets[key] for key in keys]}
    result = subprocess.run([sys.executable, str(HERE/'read_clock.py')],
                            input=json.dumps(payload), text=True, capture_output=True, check=True)
    values = json.loads(result.stdout)
    return dict(zip(keys, map(Fraction, values), strict=True))


def record(lock, p, phases, directions, rotate=0, rename=None):
    first, middle, final, old, new = prepare(lock, p, rotate, rename)
    worlds = embeddings(first, middle, final)
    slices = {'before': (first, old), 'after': (final, new)}
    log, paths, audit = {}, {}, {}
    for label, (state, station) in slices.items():
        snapshot = state.ring
        words = dict(snapshot)
        for direction in directions:
            path, count = first_return_route(snapshot, station, direction)
            paths[label, direction] = path
            names = list(words)
            stride = 1 if direction == 'b' else -1
            start = names.index(station)
            if any(name != names[(start + i*stride) % len(names)] for i, name in enumerate(path)):
                raise ValueError('Oriented spectator winding changed')
            for phase in phases:
                packet, trace = gated_capture(words, path, phase, lock['ticks_per_gate_unit'])
                log[label, direction, phase] = packet
                if phase == 0 and direction == 'b':
                    audit[label] = dict(station=address(station), path=list(map(address,path)),
                                        words=[words[n] for n in path], clock_trace=trace,
                                        first_return_Q=count)
        if snapshot != state.ring or state.totals() != (10,0):
            raise ValueError('Held material state changed')
    audit['metric_arcs_in_b_order'] = {
        world: [str(widths[n]) for n in paths['after','b']] for world, widths in worlds.items()}
    return log, paths, worlds, audit, dict(final.ring), new


def run(profile):
    lock = json.loads((HERE/'lock.json').read_text())
    phase0, primary = lock['primary_launch_tick'], lock['primary_direction']
    phases = lock['deep_launch_ticks'] if profile == 'deep' else [phase0]
    directions = lock['deep_directions'] if profile == 'deep' else [primary]
    rates = lock['ticks_per_gate_unit']
    packets, raw, traces, reference = {}, {}, {}, None
    invariant_cases = 0
    for prep, p in lock['carrier_p'].items():
        stamps, paths, worlds, traces[prep], final_words, station = record(lock, p, phases, directions)
        calibration = stamps['before',primary,phase0]
        if reference is None:
            reference = calibration
        if reference != calibration:
            raise ValueError('Reference clock differs between preparations')
        base_time = Fraction(reference[1]-reference[0], rates)
        for direction in directions:
            for phase in phases:
                packets[prep,'before',direction,phase] = stamps['before',direction,phase]
            for world, widths in worlds.items():
                # Each embedding has its own cells and station. Re-launch both
                # signals there, keeping the local material preparation fixed.
                embedded_ring = tuple((name, final_words[name]) for name in widths)
                route, _ = first_return_route(embedded_ring, station, direction)
                for phase in phases:
                    material_packet, _ = gated_capture(dict(embedded_ring), route, phase, rates)
                    if material_packet != stamps['after',direction,phase]:
                        raise ValueError('Embedding changed the reference relay capture')
                    packets[prep,'relay_'+world,direction,phase] = material_packet
                    packets[prep,'vacuum_'+world,direction,phase] = vacuum_capture(
                        widths, route, direction, phase, rates, base_time)
        base_widths = dict.fromkeys(paths['before',primary], Fraction(1,4))
        raw[prep] = {'before_vacuum': vacuum_capture(base_widths, paths['before',primary],
                     primary, phase0, rates, base_time)}
        if profile == 'deep':
            for rotate in range(6):
                transformed = record(lock, p, phases, directions, rotate, [12,9,20,7,31,14])
                if transformed[0] != stamps:
                    raise ValueError('Clock record changed under relabelling or rotation')
                for w in worlds:
                    if transformed[3]['metric_arcs_in_b_order'][w] != traces[prep]['metric_arcs_in_b_order'][w]:
                        raise ValueError('Metric control failed to follow the marked seam')
                invariant_cases += 1
    values = decode(reference, packets)
    tol = Fraction(lock['tolerance_readout_ticks'], reference[1]-reference[0])
    contrast_targets = lock['predicted_contrast_over_Lstar']
    verdicts, checks = {}, {}
    for world, targets in lock['predicted_final_over_Lstar'].items():
        for channel in ('relay','vacuum'):
            key = channel+'_'+world
            vals = {prep: values[prep,key,primary,phase0] for prep in targets}
            contrast = vals['A']-vals['B']
            fits = all(abs(vals[i]-Fraction(v)) <= tol for i,v in targets.items())
            fits = fits and abs(contrast-Fraction(contrast_targets[world])) <= tol
            verdicts[key] = {'ratios': {p:str(n) for p,n in vals.items()},
                             'contrast': str(contrast), 'fits_locked_law': fits}
            if channel == 'vacuum':
                checks[key+'_all_launches'] = all(
                    abs(values[prep,key,d,phase]-Fraction(v)) <= tol
                    for prep,v in targets.items() for d in directions for phase in phases)
    for prep in raw:
        raw[prep]['launches'] = [
            dict(direction=d, phase=t, before=packets[prep,'before',d,t],
                 after_relay=packets[prep,'relay_equal_edge',d,t],
                 vacuum_equal_edge=packets[prep,'vacuum_equal_edge',d,t],
                 vacuum_inherited=packets[prep,'vacuum_inherited',d,t])
            for d in directions for t in phases]
    checks.update(
        reference_and_vacuum=all(r['before_vacuum']==reference for r in raw.values()),
        common_initial_material=traces['A']['before']==traces['B']['before'],
        native_first_named_returns=[traces[p][s]['first_return_Q'] for p in ('A','B')
                                    for s in ('before','after')]==[8,12,8,8],
        distinguishable_metric_controls=abs(values['A','vacuum_equal_edge',primary,phase0]-
                                            values['A','vacuum_inherited',primary,phase0]) > 2*tol,
        same_relay_packet_in_both_worlds=all(packets[p,'relay_equal_edge',d,t] ==
            packets[p,'relay_inherited',d,t] for p in raw for d in directions for t in phases),
        symmetries=invariant_cases==(12 if profile=='deep' else 0))
    result = dict(assertions=checks, dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__},
                  profile=profile, calibration=reference, tolerance_over_Lstar=str(tol),
                  matched_relabellings=invariant_cases, paths=traces, raw_clock_packets=raw,
                  primary_comparison=verdicts)
    result['q10_input'] = {'held_ring_return': dict(
        unit='Lstar after one common gated-clock calibration', primary=verdicts,
        metric_identified=not (checks['same_relay_packet_in_both_worlds'] and
                               checks['distinguishable_metric_controls']), preparations=['A','B'],
        scope='Held slices; native Q routing and imposed occupancy-dependent clock. Vacuum controls use stipulated metrics.')}
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    result = run(parser.parse_args().profile)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    sys.exit(0 if all(result['assertions'].values()) else 1)
