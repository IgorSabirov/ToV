"""Recompute the finite cross-question tests and the audit controls.

Run with Python 3.11+, numpy, scipy, sympy.
"""
import argparse
import hashlib
import json
import os
import re
import runpy
from collections import Counter
from itertools import combinations
from pathlib import Path

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
import sympy as sp
import scipy

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'primary'
INPUT = DATA / 'closure' / 'inputs'


def read_module(experiment, filename='check.py'):
    return runpy.run_path(str(DATA / 'experiments' / experiment / filename))


def compare_rings():
    energy = read_module('EXP-q01-electric-ring', 'model.py')
    tagged = read_module('EXP-q06-fock-exchange')
    probe = read_module('EXP-q03-two-point')
    arcs = probe['PAIRED']
    words = energy['WORDS']
    common = [i for i, (a, b) in enumerate(zip(*words)) if a == b]
    pairs = list(combinations(common, 2))
    records = {}
    spectra = [[], [], []]
    for label, word in zip(('A', 'B'), words):
        ring = tagged['add'].named(tuple(map(int, word)))
        tags = tagged['tags_for'](ring)
        snapshots = []
        for t in range(3):
            assert len(tags) == 24 and len(set(tags.values())) == 24
            indices = {origin[0][1]: name for (name, bit), origin in tags.items()}
            positions = {name:i for i, (name, _) in enumerate(ring)}
            offsets = {i:(positions[indices[i]]-positions[indices[common[0]]])%len(ring) for i in common}
            data = []
            field_error = 0.
            for i, j in pairs:
                marks = indices[i], indices[j]
                distance = 0 if marks[0] == marks[1] else arcs['read_arcs'](ring, marks)['shortest']
                for g in (1, 2):
                    field = probe['field_readout'](ring, marks, 1/24, g)
                    field_error = max(field_error, abs(
                        field['inferred_fraction'] - distance/len(ring)))
                    assert field['equation_residual'] < 1e-9
                data.append([i, j, distance])
            assert field_error < 1e-10
            n4 = int(energy['motifs'](np.array([s & 1 for _, s in ring])).sum())
            readings = []
            for g in (1, 2):
                matrix, _ = arcs['scalar_matrix'](ring, indices[common[0]], 1/24, g)
                readings.append(np.linalg.eigvalsh(matrix))
            spectra[t].append(readings)
            snapshots.append(dict(step=t, nodes=len(ring), N4=n4, energy_h=len(ring)+n4,
                                  positions_from_first=offsets, distances=data, max_field_error=field_error))
            if t < 2:
                previous = ring
                ring, tags = tagged['tagged_forward'](ring, tags)
                assert tagged['add'].equal(previous, tagged['add'].backward(ring, (1, -1)))
        records[label] = snapshots
    assert [s['energy_h'] for s in records['A']] == [28, 26, 27]
    assert [s['energy_h'] for s in records['B']] == [27, 27, 27]
    differences = []
    for t in range(3):
        left, right = (records[key][t] for key in ('A', 'B'))
        pairs_changed = [[i, j, a, b] for (i, j, a), (_, _, b) in
                         zip(left['distances'], right['distances']) if a != b]
        spectral_residual = None
        if left['nodes'] == right['nodes']:
            spectral_residual = float(np.max(np.abs(np.array(spectra[t][0]) - spectra[t][1])))
            assert spectral_residual < 1e-9
        differences.append(dict(step=t, pairs_with_different_edge_counts=pairs_changed,
                                max_spectrum_difference=spectral_residual,
                                same_oriented_mark_offsets=left['positions_from_first'] == right['positions_from_first'],
                                different_normalized_distances=sum(
                                    a*right['nodes'] != b*left['nodes'] for (_,_,a),(_,_,b) in
                                    zip(left['distances'],right['distances']))))
    assert [len(row['pairs_with_different_edge_counts']) for row in differences] == [0, 0, 46]
    return dict(common_ports={i:words[0][i] for i in common}, pair_count=len(pairs), cases=records, comparison=differences)


def ring_class():
    energy = read_module('EXP-q01-electric-ring', 'model.py')
    tagged = read_module('EXP-q06-fock-exchange')
    a,b = energy['WORDS']
    fixed = [i for i in range(len(a)) if a[i] == b[i]]
    variable = [i for i in range(len(a)) if a[i] != b[i]]
    count = sum(a[i] == '1' for i in variable)
    def direct_one_step(word):
        # With exactly one occupied port per site, I only contracts disjoint 1,2 pairs.
        # The group at i survives unless i is the second member of a contraction.
        n = len(word)
        shared = [word[i-1] == '1' and word[i] == '2' for i in range(n)]
        starts = [i for i in range(n) if not shared[i]]
        group = {site:j for j,site in enumerate(starts)}
        m = len(starts)
        final = [0]*m
        position = []
        for i, port in enumerate(word):
            parent = group[(i-1)%n if shared[i] else i]
            output = (parent-(port == '1')) % m
            final[output] |= int(port)
            position.append(output)
        def fours(bits):
            return sum(all(bits[(i+j)%len(bits)] for j in range(4)) for i in range(len(bits)))
        g0 = n + fours([x == '1' for x in word])
        g1 = m + fours([x&1 for x in final])
        return (m,tuple((position[i]-position[fixed[0]])%m for i in fixed)), g0-g1, g0
    def measure(word):
        initial = tagged['add'].named(tuple(map(int,word)))
        state, tags = tagged['tagged_forward'](initial, tagged['tags_for'](initial))
        assert tagged['add'].equal(tagged['add'].backward(state,(1,-1)), initial)
        index = {name:i for i,(name,_) in enumerate(state)}
        pos = {origin[0][1]:index[name] for (name,_),origin in tags.items()}
        observation = (len(state),tuple((pos[i]-pos[fixed[0]])%len(state) for i in fixed))
        def energy_h(s):
            return len(s) + int(energy['motifs'](np.array([w&1 for _,w in s])).sum())
        g0 = energy_h(initial)
        measured = observation, g0-energy_h(state), g0
        assert direct_one_step(word) == measured
        return measured
    target, _, g0_a = measure(a)
    assert measure(b)[0] == target
    releases, nearest = Counter(), {}
    matched_energy, nearest_same_energy = Counter(), {}
    for ones in combinations(variable,count):
        word = ''.join(a[i] if i in fixed else ('1' if i in ones else '2') for i in range(len(a)))
        observation,release,g0 = measure(word)
        if observation == target:
            releases[release] += 1
            changed = [i for i in variable if word[i] != a[i]]
            if g0 == g0_a:
                matched_energy[release] += 1
                if release not in nearest_same_energy or len(changed)<len(nearest_same_energy[release]['sites']):
                    nearest_same_energy[release] = dict(sites=changed, word=word)
            if release not in nearest or len(changed) < len(nearest[release]['sites_changed_from_A']):
                nearest[release] = dict(sites_changed_from_A=changed,word=word)
    from math import comb
    return dict(controlled_words=comb(len(variable),count),same_readout_count=sum(releases.values()),
                energy_release_histogram=dict(sorted(releases.items())),nearest_to_A=nearest,
                fixed_initial_energy_h=g0_a, fixed_energy_release_histogram=dict(sorted(matched_energy.items())),
                nearest_same_initial_energy=nearest_same_energy,
                initial_common_sites=fixed, variable_sites=variable)

def triangulene():
    data = json.loads((INPUT/'q05_chiral_sector.json').read_text())
    n = data['n_A'] + data['n_B']
    matrices, projectors, bases = [], [], []
    for key, coupling in [('clean_basis', 1), ('bond_basis', sp.Rational(3,2))]:
        ham = sp.zeros(n)
        for a,b in data['bonds']:
            weight = coupling if [a,b] == [data['ports']['A'], data['ports']['B']] else 1
            ham[a,b] = ham[b,a] = -weight
        basis = sp.Matrix.hstack(*ham.nullspace())
        projector = basis*(basis.T*basis).inv()*basis.T
        supplied = sp.zeros(data['n_A'],2).col_join(sp.Matrix(data['sudden_bond_change'][key]).T)
        assert projector == supplied*(supplied.T*supplied).inv()*supplied.T
        matrices.append(ham)
        bases.append(basis)
        projectors.append(projector)
    v, w = bases
    pair = (v.T*w).det()**2 / ((v.T*v).det()*(w.T*w).det())
    def minors(basis):
        return sp.Matrix([basis.extract([i,j],[0,1]).det() for i,j in combinations(range(n),2)])
    old, new = map(minors,bases)
    assert old.dot(new)**2/(old.dot(old)*new.dot(new)) == pair
    assert pair == sp.Rational(9075,9269)
    mixture = sp.trace(projectors[0]*projectors[1])/2
    assert mixture == sp.Rational(9172,9269)
    edge = data['edge_sites']
    rows = []
    for h, p in zip(matrices, projectors):
        eig, modes = np.linalg.eigh(np.asarray(h, dtype=float))
        neg = modes[:, eig < -1e-9]
        fill = modes[:, eig < 1e-9]
        densities = []
        for orbitals, sign in [(neg,-1), (fill,1)]:
            density = orbitals@orbitals.T
            predicted = np.array(p.diagonal(), dtype=float).ravel()*sign/2
            assert np.max(abs(np.diag(density)-0.5-predicted)) < 1e-12
            densities.append(density)
        assert all(p[a,b] == 0 for a,b in data['bonds'])
        bond_error = max(abs(2*float(h[a,b])*(densities[1]-densities[0])[a,b])
                         for a,b in data['bonds'])
        assert bond_error < 1e-12
        edge_weight = sum(p[j,j] for j in edge)
        rows.append(dict(kernel_dimension=int(sp.trace(p)), edge_sites=len(edge),
                         total_excess_empty=str(-sp.trace(p)/2), total_excess_full=str(sp.trace(p)/2),
                         edge_excess_empty=str(-edge_weight/2), edge_excess_full=str(edge_weight/2),
                         max_bond_energy_change=bond_error))
    return dict(single_uniform=str(mixture), two_occupied=str(pair), configurations=len(old),
                survival_loss_two=str(1-pair), relative_to_half_per_site=rows)


def gauge_ring():
    data = json.loads((INPUT/'q09_fixed_measure.json').read_text())
    n, m2, beta = data['ring_sites'], data['mass_squared'], data['beta']
    assert n == 6
    eye = np.eye(n)
    base = np.roll(eye, -1, axis=1)
    rng = np.random.default_rng(149)
    weighted = z = 0.
    n_angles = 1024
    errors = Counter()
    for k in range(n_angles):
        x = 2*np.pi*k/n_angles
        links = np.full(n, np.exp(1j*x))
        frame = np.exp(1j*rng.uniform(-np.pi,np.pi,n))
        new_links = frame * links * np.roll(frame.conj(),1)
        def operator(phases):
            inc = phases[:,None]*base-eye
            return m2*eye+inc@inc.conj().T
        a, ap = operator(links), operator(new_links)
        wilson = np.prod(new_links).real
        dense = np.linalg.det(ap)
        eigen = np.linalg.eigvalsh(ap)
        expected = 2*np.cosh(n*np.arccosh(1+m2/2))-2*wilson
        errors['covariance'] = max(errors['covariance'], np.max(abs(ap-frame[:,None]*a*frame.conj())))
        errors['loop'] = max(errors['loop'], abs(wilson-np.cos(n*x)))
        errors['det_formula'] = max(errors['det_formula'], abs(dense-expected))
        errors['eigen_product'] = max(errors['eigen_product'], abs(np.prod(eigen)-dense))
        assert np.min(eigen)>0 and abs(dense.imag)<1e-10
        weight = np.exp(beta*wilson)*dense.real
        z += weight
        weighted += weight*wilson
    assert max(errors.values())<1e-10 and abs(weighted/z-data['exact_W'])<1e-12
    incidence = base-eye
    dirac = np.block([[np.zeros((n,n)),incidence],[incidence.T,np.zeros((n,n))]])
    levels = abs(np.linalg.eigvalsh(dirac))
    q06_z = np.prod(1+np.exp(-levels))
    sigmas=np.linalg.svd(incidence,compute_uv=False)
    assert np.max(abs(np.sort(levels)-np.sort(np.tile(sigmas,2))))<1e-12
    assert abs(q06_z-34.632919)<1e-6
    return dict(angles=n_angles, frame_rng_seed=149, mean_W=weighted/z, archived_W=data['exact_W'],
                max_errors={k:float(v) for k,v in errors.items()},
                zero_twist_q06_beta1_full_Z=q06_z,
                zero_twist_q09_det=float(np.prod(m2+sigmas**2)))



def sol_transfer():
    q04 = json.loads((DATA/'results/RUN-20261130-b16829ba97a5/stdout.txt').read_text())
    q07 = json.loads((DATA/'results/RUN-20261130-3bbe0a434a1a/stdout.txt').read_text())
    background = q04['q10_input']['background_register']
    orbit = q07['q10_input']['orbit_spectrum']
    assert (orbit['k0'], orbit['A'], orbit['nu']) == (
        background['k0'], background['monodromy'], background['nu'])
    row = next(r for r in orbit['rows'] if r['b'] == background['b_evolution'])
    gap = np.sqrt(row['lambda'][1]) - np.sqrt(row['lambda'][0])
    quarter = np.pi/(2*gap)
    readings = [g['trajectory'][1]['t'] for g in q04['grids']]
    residuals = [t-quarter for t in readings]
    ratios = [a/b for a,b in zip(residuals,residuals[1:])]
    assert all(3.9 < ratio < 4.1 for ratio in ratios)
    grids = q04['grids']
    spacing = [2*g['half_width']/(g['points']+1) for g in grids]
    ratio2 = (spacing[-2]/spacing[-1])**2
    extrapolation = (ratio2*readings[-1]-readings[-2])/(ratio2-1)
    assert abs(extrapolation-quarter) < 1e-8
    return dict(q07_gap=gap, q07_t_quarter=quarter, q04_mesh_times=readings,
                residuals=residuals, error_reduction=ratios,
                q04_richardson=extrapolation, extrapolated_minus_q07=extrapolation-quarter)


def corpus():
    data = json.loads((DATA/'corpus.json').read_text())
    donors = {int(q): set(re.findall(r'\bR(\d{3})', row['paragraph']))
              for q,row in data['preparations'].items()}
    pairs = {f'{a:02d}-{b:02d}':sorted(donors[a]&donors[b]) for a,b in combinations(sorted(donors),2)}
    direct = {ref:[x['id'] for x in rows if re.fullmatch(r'Q-0[1-9]',x['source'])
                   and re.fullmatch(r'Q-0[1-9]',x['target'])] for ref,rows in data['registries'].items()}
    return dict(shared_archival_R_in_first_paragraph=pairs, direct_question_registry_entries=direct)


def verify_sources():
    for source in json.loads((DATA/'SOURCES.json').read_text()):
        raw = (DATA/source['path']).read_bytes()
        blob = b'blob ' + str(len(raw)).encode('ascii') + b'\0' + raw
        if hashlib.sha1(blob).hexdigest() != source['git_blob_sha1']:
            raise ValueError(f"Changed source snapshot: {source['path']}")
    return True


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('fast', 'deep'), default='fast',
                        help='Fast runs the registered finite checks; deep also runs F2, local-readout, clock-scale and confinement extensions.')
    args = parser.parse_args()
    profile = args.profile
    verified = verify_sources()
    tri = triangulene()
    gau = gauge_ring()
    q04_journal = json.loads((DATA / 'results/RUN-20261130-b16829ba97a5/stdout.txt').read_text())
    sol = sol_transfer()
    from audit_controls import controls
    audit = controls(tri['relative_to_half_per_site'], gau, q04_journal)
    extended = None
    if profile == 'deep':
        from extended_research import run as run_extended_research
        extended = run_extended_research()
    result = dict(profile=profile, corpus=corpus(), rings=compare_rings(), ring_class=ring_class(),
                  triangulene=tri, gauge=gau, sol=sol, audit_controls=audit['record'],
                  extended_research=extended if extended is not None else
                  {'status': 'NOT_RUN_IN_FAST_PROFILE'})
    archival = result['corpus']
    pairs = archival['shared_archival_R_in_first_paragraph']
    rings = result['rings']
    ensemble = result['ring_class']
    edge = result['triangulene']['relative_to_half_per_site']
    result['dependencies'] = dict(numpy=np.__version__, scipy=scipy.__version__, sympy=sp.__version__)
    result['assertions'] = dict(
        source_blobs=verified,
        archival_snapshot=len(pairs) == 36 and sum(bool(v) for v in pairs.values()) == 32
            and len(archival['direct_question_registry_entries']) == 12
            and not any(archival['direct_question_registry_entries'].values()),
        common_port_pairs=rings['pair_count'] == 66
            and [r['different_normalized_distances'] for r in rings['comparison']] == [0,0,66]
            and [r['same_oriented_mark_offsets'] for r in rings['comparison']] == [True,True,False],
        exact_ensemble=ensemble['controlled_words'] == 924 and ensemble['same_readout_count'] == 176
            and ensemble['energy_release_histogram'] == {-2:1, -1:8, 0:26, 1:42, 2:35, 3:28, 4:32, 5:4}
            and ensemble['fixed_energy_release_histogram'] == {0:2, 1:12, 2:14, 3:6, 4:8},
        two_site_interventions=ensemble['fixed_initial_energy_h'] == 28
            and ensemble['nearest_same_initial_energy'][0]['sites'] == [7,18]
            and ensemble['nearest_same_initial_energy'][4]['sites'] == [11,19],
        fermion_pair=result['triangulene']['two_occupied'] == '9075/9269'
            and result['triangulene']['single_uniform'] == '9172/9269',
        edge_excess=[r['edge_excess_full'] for r in edge] == ['10/11','8417/9269']
            and all(r['total_excess_full']=='1' and r['total_excess_empty']=='-1' for r in edge),
        gauge_and_spectrum=max(result['gauge']['max_errors'].values()) < 1e-10
            and bool(abs(result['gauge']['mean_W']-result['gauge']['archived_W']) < 1e-12),
        sol_transfer=bool(abs(result['sol']['extrapolated_minus_q07']) < 1e-8),
        **audit['assertions'],
        **(extended['assertions'] if extended is not None else {}),
    )
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
    raise SystemExit(0 if all(result['assertions'].values()) else 1)
