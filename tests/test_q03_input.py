"""The Q10 input must contain values from the successful Q03 calculation."""
import json
from pathlib import Path
import unittest


def read(path):
    return json.loads(Path(path).read_bytes())


class Q03Input(unittest.TestCase):
    def test_received_values_match_run(self):
        output_id = 'marked_circle_gap_ratio'
        self.assertIn(output_id, read('closure/Q10.json')['outputs']['Q-03'])
        packet = read(f'closure/inputs/{output_id}.json')
        self.assertEqual((packet['producer'], packet['consumer']), ('Q-03', 'Q10'))
        manifest = read(packet['source_manifest'])
        self.assertEqual(manifest['status'], 'passed')
        self.assertEqual(manifest['experiment_id'], 'EXP-q03-marked-circle')
        source = read(packet['source_stdout'])
        self.assertEqual(source, manifest['diagnostics']['details'])
        self.assertEqual(packet['preparation']['u'], source['u'])
        self.assertEqual(packet['preparation']['h'], source['h'])
        self.assertEqual(packet['independent_sizes'], source['independent_sizes'])
        self.assertEqual(packet['contact_shift_g2_minus_g1'], source['contact_shift'])
        for row, actual in zip(packet['profiles'], source['preparations'], strict=True):
            self.assertEqual((row['g'], row['R'], row['C']),
                             (actual['g'], actual['continuum_ratio'], actual['predicted_coefficient']))
            residuals = [abs(m['coefficient_residual']) for m in actual['matrices']
                         if m['N'] in packet['independent_sizes']]
            self.assertEqual(row['max_abs_coefficient_residual'], max(residuals))

    def test_paired_distance_uses_same_named_snapshots_as_spectrum(self):
        key = 'marked_circle_paired_distance'
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        packet = read(f'closure/inputs/{key}.json')
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['status'], manifest['experiment_id']), ('passed', packet['experiment']))
        source = read(packet['source_stdout'])
        self.assertEqual(source, manifest['diagnostics']['details'])
        rows = [r for r in source['trajectories'] if r['N0'] == packet['N0']]
        self.assertEqual(len(rows), 3)
        self.assertEqual(packet['witness'], [{k: t[k] for k in ('placement', 'before', 'after')} for t in rows])
        for k in ('initial_continuum_ratios', 'extended_continuum_ratios', 'shift_limit', 'fresh_predictions'):
            self.assertEqual(packet[k], source[k])

    def test_two_point_witness_matches_field_run(self):
        key = 'marked_circle_two_point'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        data = read(packet['source_stdout'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['experiment_id'], manifest['status']), (packet['experiment'], 'passed'))
        self.assertEqual(data, manifest['diagnostics']['details'])
        self.assertEqual(packet['witness'], [r for r in data['rows'] if r['N0'] == packet['N0']])
        self.assertEqual(packet['max_fraction_error'], data['max_fraction_error'])

    def test_split_conductance_delivers_both_laws_and_geometric_readout(self):
        key = 'marked_circle_split_conductance'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        source = read(packet['source_stdout'])
        manifest = read(packet['source_manifest'])
        self.assertEqual((manifest['experiment_id'], manifest['status']), (packet['experiment'], 'passed'))
        self.assertEqual(manifest['source']['commit'], packet['forecast_commit'])
        self.assertEqual(source, manifest['diagnostics']['details'])
        self.assertEqual(packet['witness'], [r for r in source['rows'] if r['N0'] == 24])
        self.assertEqual([p['placement'] for p in packet['witness']], ['reference', 'holdout'])

    def test_pulse_handoff_contains_both_placements_and_direction_controls(self):
        key = 'marked_circle_split_pulse'
        packet = read(f'closure/inputs/{key}.json')
        self.assertIn(key, read('closure/Q10.json')['outputs']['Q-03'])
        source = read(packet['source_stdout'])
        self.assertEqual(read(packet['source_manifest'])['status'], 'passed')
        self.assertEqual(packet['witness'], source['rows'])
        self.assertEqual([r['placement'] for r in source['rows']], ['reference', 'holdout'])
        for r in source['rows']:
            self.assertEqual(len(r['delayed']), 8)
            for shot in r['delayed']:
                t2, t4 = shot['detected_at_2F_4F']
                self.assertEqual(t2, shot['launched_toward'] and shot['path'] == 'intact')
                self.assertEqual(t4, shot['launched_toward'] and shot['path'] == 'split')
