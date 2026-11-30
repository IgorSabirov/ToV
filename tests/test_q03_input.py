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
