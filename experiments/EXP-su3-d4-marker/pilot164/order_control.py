"""Re-order archived calibration rows within each trajectory and repeat the IAT checks."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

from mixing_audit import SEEDS, diagnose, load_history, scalar_streams


def statistics(histories):
    tests = [diagnose(stream) for history in histories for stream in history]
    return sum(not (t['length_ok'] and t['halves_ok']) for t in tests), max(t['tau'] for t in tests)


def run(root, design):
    config = json.loads(design.read_text())
    trials = config['permutations_per_block_size']
    histories = []
    digests = {}
    for seed in SEEDS:
        rows, digests[seed] = load_history(root, seed, 4096, [4, 24, 24, 24], 5.69275)
        histories.append(scalar_streams(rows[256:]))
    histories = np.asarray(histories)
    assert histories.shape == (4, 3, 256)
    observed_n, observed_tau = statistics(histories)
    reverse_n, reverse_tau = statistics(histories[:, :, ::-1])
    assert observed_n == reverse_n and abs(observed_tau - reverse_tau) < 1e-10
    output = {'design_sha256': hashlib.sha256(design.read_bytes()).hexdigest(),
              'full_input_journal_sha256': digests, 'trials_per_block': trials,
              'chronological': [observed_n, observed_tau], 'reverse': [reverse_n, reverse_tau],
              'permutations': {}}
    for size in (1, 8, 32, 64):
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([164, 20261130, size])))
        blocks = np.arange(256).reshape(-1, size)
        counts = []
        maxima = []
        for _ in range(trials):
            shuffled = []
            for history in histories:
                ix = blocks[rng.permutation(len(blocks))].ravel()
                shuffled.append(history[:, ix])
            count, maximum = statistics(shuffled)
            counts.append(count)
            maxima.append(maximum)
        # Ties count in the upper tail; tolerance covers reversal/FFT roundoff.
        n_tail = int(np.count_nonzero(np.asarray(counts) >= observed_n))
        tau_tail = int(np.count_nonzero(np.asarray(maxima) >= observed_tau - 1e-10))
        output['permutations'][size] = {
            'n_fail_median': float(np.median(counts)),
            'n_fail_histogram_0_through_12': np.bincount(counts,minlength=13).tolist(),
            'tau_max_q025_q50_q975': np.quantile(maxima,[.025,.5,.975]).tolist(),
            'n_fail_at_least_observed': n_tail, 'max_tau_at_least_observed': tau_tail,
            'n_fail_tail_plus_one': (1+n_tail)/(1+trials),
            'tau_tail_plus_one': (1+tau_tail)/(1+trials)}
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path,help='unpacked pilot164/run directory containing the four seed folders')
    args = parser.parse_args()
    report = run(args.run, Path(__file__).with_name('order_control_design.json'))
    print(json.dumps(report, indent=2, allow_nan=False))
