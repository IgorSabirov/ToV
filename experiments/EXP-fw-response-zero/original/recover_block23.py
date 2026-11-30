"""Recovery of Block 23 from the archived leg3/leg4 arrays and the leg4 code.

Read the four paired endpoint contrasts and replay the notebook bootstrap:
    python recover_block23.py /path/to/npz-directory
The replay uses the archived flat bootstrap (200 draws, percentile 95% CI).
It reconstructs the earlier notebook draws with seed 4 and a stated assumption
of 12,800 EF paths (override with --ef-path-count). Use --fresh-bootstrap for
a new stream without the preceding cells. The matched intervals do not uniquely
determine the EF path count. No archived EF trajectories enter the bootstrap
of leg3/4; only the corresponding number and ranges of RNG draws are needed.

To regenerate the 250-step endpoint actions, import regenerate_leg4 and supply
the original QPS, MHS, SIG and forces_joint(Qp, Qh, mode). Inputs are explicit
so the procedure can be tested independently of a new physical force model.
It returns the four arrays suitable for np.savez. The supplied arrays record
on/off settings. Neither the continuous intervention nor the independently
displaced spectral operator of Block 24 is specified by these arrays.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

KT = 8.617333262e-5 * 300.0
STEPS = 250
N_STARTS = 400
N_REPEATS = 32
NOISE_LENGTH = 30000
ARCHIVES = {
    'leg3': ('b50f9a1e9cfc0de4a6607f47241682f1a377aed0233d3c5379491b098b93e8a8',
             {'det': -0.0047, 'g': -0.0366}),
    'leg4': ('90928710db5cc6969278f1ed55510c852393fd1f5d09372d186403a88bd95ac0',
             {'fw': 0.0175, 'of': -0.0071}),
}


REPORTED_CI = {
    'det': (-0.0075, -0.0012), 'g': (-0.0384, -0.0345),
    'fw': (0.0139, 0.0222), 'of': (-0.0089, -0.0052),
}


def notebook_prefix(rng, ef_paths):
    """Reconstruct draws made between creation of rngb and the leg3 bootstrap."""
    if ef_paths <= 0:
        raise ValueError('The EF path count must be positive.')
    rng.integers(0, ef_paths, 1600)  # Path subsample (with replacement).
    # Four 200-draw bootstraps (pop, coherence, dark population and leakage).
    for _ in range(4 * 200):
        rng.integers(0, 1600, 1600)
    # Four 200-draw single-path mutual-information bootstraps.
    for _ in range(4 * 200):
        rng.integers(0, 400, 400)
    # Four 100-draw ensembles, with 1200 paths per draw.
    for _ in range(4 * 100):
        rng.integers(0, ef_paths, 1200)


def start_summary(on, off):
    """Keep 32 paired observations together at each of the 400 start IDs."""
    by_start = (on-off).mean(axis=0)
    fixed = np.all(on == on[0], axis=0) & np.all(off == off[0], axis=0)
    # Separate RNG; the original bootstrap draw order below stays unchanged.
    rng = np.random.default_rng(41423)
    def describe(x):
        if not x.size:
            return None
        draws = rng.choice(x, size=(10000, len(x))).mean(axis=1)
        return dict(n=int(x.size), mean=float(x.mean()),
                    start_ci95=np.quantile(draws, [.025,.975]).tolist())
    all_starts = describe(by_start)
    varying = describe(by_start[~fixed]) if fixed.any() else all_starts
    return dict(positive=int((by_start>0).sum()), negative=int((by_start<0).sum()),
                equal=int((by_start==0).sum()), fixed_pairs=int(fixed.sum()),
                all_starts=all_starts, varying_only=varying,
                fixed_mean=float(by_start[fixed].mean()) if fixed.any() else None)


def noise_indices(rows, columns, repeat):
    """Select one noise window per start as in the final index-clipped cell."""
    base = np.asarray(columns) * 10
    span = np.maximum(1, NOISE_LENGTH - base - STEPS - 1)
    offset = (repeat * 2537 + np.asarray(rows) * 7919) % span
    return np.minimum((base + offset)[:, None] + np.arange(STEPS), NOISE_LENGTH - 1)


def replay(directory, seed=4, ef_paths=12800):
    """Paired differences, then bootstrap over the flattened cells, as archived."""
    rng = np.random.default_rng(seed)
    if ef_paths is not None:
        notebook_prefix(rng, ef_paths)
    rows = {}
    for leg, (expected_hash, references) in ARCHIVES.items():
        path = Path(directory) / f'block2D_B23_{leg}.npz'
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected_hash:
            raise ValueError(f'Unexpected archive bytes in {path.name}')
        with np.load(path, allow_pickle=False) as archive:
            keys = {f'{key}_{s}' for key in references for s in ('on', 'off')}
            if set(archive.files) != keys:
                raise ValueError(f'Unexpected members in {path.name}')
            for key, reported in references.items():
                on, off = archive[key + '_on'], archive[key + '_off']
                for values in (on, off):
                    if values.shape != (N_REPEATS, N_STARTS) or values.dtype != np.dtype('<f8'):
                        raise ValueError(f'Unexpected layout in {path.name}: {key}')
                    if not np.isfinite(values).all():
                        raise ValueError(f'Nonfinite data in {path.name}: {key}')
                contrast = (on - off).ravel()
                bootstrap = [contrast[rng.integers(0, contrast.size, contrast.size)].mean()
                             for _ in range(200)]
                limits = np.percentile(bootstrap, [2.5, 97.5]).tolist()
                rows[key] = dict(starts=start_summary(on, off), n=int(contrast.size), mean=float(contrast.mean()), ci95=limits,
                                 reported_mean=reported, reported_ci95=REPORTED_CI[key],
                                 mean_matches_4dp=round(float(contrast.mean()), 4) == reported,
                                 ci_matches_4dp=tuple(round(x, 4) for x in limits) == REPORTED_CI[key])
    return dict(seed=seed, assumed_ef_paths=ef_paths, numpy=np.__version__, draws=200, unit='paired flattened cell',
                resampling_order=['det', 'g', 'fw', 'of'], contrasts=rows)


def propagate_leg4(mode, xp, xh, qp_start, qh_start, sig, forces_joint):
    """Archive left-endpoint force and displacement after reflection."""
    qp = np.asarray(qp_start, dtype=np.float64).copy()
    qh = np.asarray(qh_start, dtype=np.float64).copy()
    if qp.ndim != 1 or qp.shape != qh.shape:
        raise ValueError('Start coordinates must be paired one-dimensional arrays.')
    if xp.shape != (qp.size, STEPS) or xh.shape != xp.shape:
        raise ValueError('One 250-step noise history per start is required.')
    if not np.isfinite(sig):
        raise ValueError('SIG must be finite.')
    action = np.zeros(qp.size, dtype=np.float64)
    for step in range(STEPS):
        fp, fh = forces_joint(qp, qh, mode)
        next_p = qp + fp / 535.0 * 2.0 + sig * xp[:, step]
        next_h = qh + fh / 535.0 * 2.0 + sig * xh[:, step]
        next_p = np.where(next_p > 1.6, 3.2 - next_p, next_p)
        next_p = np.where(next_p < -1.6, -3.2 - next_p, next_p)
        next_h = np.where(next_h > 0.75, 1.5 - next_h, next_h)
        next_h = np.where(next_h < -0.6, -1.2 - next_h, next_h)
        action += (fp * (next_p - qp) + fh * (next_h - qh)) / KT
        qp, qh = next_p, next_h
    return action


def regenerate_leg4(qps, mhs, sig, forces_joint):
    """Reconstruct the final, index-clipped version using the archived draw order.

    The shared cells specifically select QP and M1 from the B20v2 stationary
    archive, then use M1 as the second initial coordinate in this experiment.
    """
    qps, mhs = np.asarray(qps), np.asarray(mhs)
    if qps.shape != (300, 3000) or mhs.shape != qps.shape:
        raise ValueError('This replay expects the two original 300 x 3000 start tables.')
    rng = np.random.default_rng(414)
    absolute_p = np.abs(qps).ravel()
    selections = {}
    for tag, mask in [('fw', absolute_p < 0.15), ('of', absolute_p > 0.6)]:
        chosen = rng.choice(np.flatnonzero(mask), N_STARTS, replace=False)
        rows, columns = np.unravel_index(chosen, qps.shape)
        selections[tag] = rows, columns

    # The original draws float64, then casts. A direct float32 draw changes the stream.
    noise_p = rng.standard_normal((300, NOISE_LENGTH)).astype(np.float32)
    noise_h = rng.standard_normal((300, NOISE_LENGTH)).astype(np.float32)
    actions = {}
    for tag, (rows, columns) in selections.items():
        start_p = qps[rows, columns].astype(np.float64)
        start_h = mhs[rows, columns].astype(np.float64)
        for key in ['on', 'off']:
            values = np.empty((N_REPEATS, N_STARTS), dtype=np.float64)
            for rep in range(N_REPEATS):
                times = noise_indices(rows, columns, rep)
                xp = noise_p[rows[:, None], times].astype(np.float64)
                xh = noise_h[rows[:, None], times].astype(np.float64)
                values[rep] = propagate_leg4('det_' + key, xp, xh, start_p, start_h, sig, forces_joint)
            actions[tag + '_' + key] = values
    return actions


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='Directory containing the two original NPZ files')
    parser.add_argument('--seed', type=int, default=4, help='Seed of the new bootstrap stream')
    history = parser.add_mutually_exclusive_group()
    history.add_argument('--ef-path-count', type=int, default=12800,
                         help='Assumed EF population for reconstructing the earlier random draws')
    history.add_argument('--fresh-bootstrap', action='store_true',
                         help='Omit all draws made in the earlier notebook cells')
    args = parser.parse_args()
    print(json.dumps(replay(args.directory, args.seed, None if args.fresh_bootstrap else args.ef_path_count), indent=2, allow_nan=False))
