"""One boundary packet for both BH1 energies and one intrinsic native volume test."""
import argparse
import json
from pathlib import Path

import numpy as np
import scipy

from native import survey
from scalar import Packet
from source import prepare


def run(profile):
    config = json.loads((Path(__file__).resolve().parents[1]/
                         'EXP-bh1-two-energy-clock/setup.json').read_text())
    reference, fine = ((10,2e-8,2e-5,192), (16,2e-9,1e-5,384))
    depth = 16
    if profile == 'deep':
        reference, fine = fine, (32,2e-11,2e-6,768)
        depth = 64
    reports, deviations = {}, {}
    for branch, h in config['horizon_radii'].items():
        def measure(params):
            return Packet(h,config['coupling'],*params).report()
        a, b = measure(reference), measure(fine)
        reports[branch] = b
        if a['ray']['status'] != 'cutoff' or b['ray']['status'] != 'cutoff':
            raise ValueError(f'Clock failed to reach finite cutoff on {branch}: {a}, {b}')
        times = [row['tau'] for row in b['ray']['readings']]
        b['intervals'] = list(np.diff(times))
        b['adjacent_ratio'] = b['intervals'][1]/b['intervals'][0]
        deviations[branch] = dict(charge_rel=abs(a['absorbed_charge']/b['absorbed_charge']-1),
            max_clock_abs=max(abs(x['tau']-y['tau']) for x,y in
                              zip(a['ray']['readings'],b['ray']['readings'])),
            max_B_rel=max(abs(x['B']/y['B']-1) for x,y in
                          zip(a['ray']['readings'],b['ray']['readings'])))
    source = prepare(48., .0625) if profile == 'deep' else prepare(24., .125)
    native = survey(depth)
    rays = [b['ray'] for b in reports.values()]
    checks = dict(
        one_emitted_quantum=abs(source['emitted_norm']-1)<1e-12 and
                           source['residual_emitter_population']<1e-20,
        source_shape_verified=source['discrete_fidelity']>1-1e-12 and
                              0.999 < source['projected_continuum_fidelity'] <= 1,
        source_excitation_conserved=source['max_excitation_balance_error']<1e-12,
        common_source_peak=all(abs(b['source_peak']-1)<1e-13 for b in reports.values()),
        boundary_coefficient_converged=all(b['boundary_extraction_error']<1e-6 for b in reports.values()),
        conserved_mono_flux=all(b['flux_error']<1e-6 for b in reports.values()),
        numerical_refinement=all(d['charge_rel']<2e-5 and d['max_clock_abs']<2e-4
                                 and d['max_B_rel']<2e-4 for d in deviations.values()),
        inward_timelike_nodeless_samples=all(
            r['max_radial']<0 and r['min_B']>0 and r['min_modulus']>1e-6 for r in rays),
        phase_agrees_with_clock=all(r['phase_clock_error']<2e-5 and
                                    r['largest_phase_step']<1 for r in rays),
        source_absorption_differs=reports['large']['absorbed_charge']>reports['small']['absorbed_charge'],
        native_events=native['reunions']==depth and len(native['patterns'])==1,
        all_native_quadruples=native['stations']==6 and native['tested']==15*(depth+1),
        native_volume_unresolved=native['positive']==0 and native['unit_tetrahedron_pass'])
    return dict(source=source, branches=reports, refinement=deviations, native=native,
                dependencies=dict(numpy=np.__version__,scipy=scipy.__version__),
                assertions={k:bool(v) for k,v in checks.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), default='fast')
    result = run(parser.parse_args().profile)
    print(json.dumps(result,indent=2,allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
