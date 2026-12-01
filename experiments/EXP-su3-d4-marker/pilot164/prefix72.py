"""Describe the fixed warm-up prefix and compare its recorded hashes to the independent raw audit."""
import argparse
import json
from pathlib import Path
import numpy as np

from mixing_audit import SEEDS, load_history

def summarize(root, audit):
    geometry = [8, 48, 48, 48]
    series = {}
    for seed in SEEDS:
        rows, journal = load_history(root, seed, 72, geometry, 6.06239)
        row = rows[-1]
        check = audit[str(seed)]
        if check['field_sha256'] != row['source_sha256'] or check['matches_count_cells'] != 486:
            raise ValueError(f'Audit mismatch for {seed}')
        series[seed] = {
            'start': row['start'], 'journal_digest': journal, 'field_sha256': row['source_sha256'],
            'plaquette': [r['plaquette'] for r in rows], 'abs_polyakov': [r['polyakov_abs'] for r in rows],
            'independent_plaquette_error': check['plaquette_independent_error'],
            'independent_complex_mean_error': check['complex_polyakov_mean_error'],
            'matched_cells': check['matches_count_cells']}
    cold = np.array([v['abs_polyakov'] for v in series.values() if v['start']=='cold'])
    hot = np.array([v['abs_polyakov'] for v in series.values() if v['start']=='hot'])
    assert cold.shape == hot.shape == (2,9)
    return {'geometry': geometry, 'beta': 6.06239, 'cycle': 72, 'cadence': 8,
            'series': series, 'cold_abs_polyakov_min': float(cold.min()),
            'hot_abs_polyakov_max': float(hot.max()),
            'min_cold_minus_max_hot_at_each_cycle': (cold.min(axis=0)-hot.max(axis=0)).tolist(),
            'total_matched_cells': sum(v['matched_cells'] for v in series.values()),
            'elapsed_phase': 'warm-up', 'heldout_fields': 0}

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('raw_audit',type=Path,help='independent raw audit JSON for all four cycle-72 fields')
    args = parser.parse_args()
    print(json.dumps(summarize(args.root, json.loads(args.raw_audit.read_text())), indent=2))
