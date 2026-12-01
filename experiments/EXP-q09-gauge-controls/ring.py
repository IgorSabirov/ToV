"""Finite R149 ring with a dynamical holonomy and a positive determinant."""
import numpy as np
from scipy.special import iv

N = 6
M2 = 1 / 16
SHIFT = 1 / 2
BETA = 4 / 5
MODES = 2 * np.pi * np.arange(N) / N
STEPS = 6
DT = 0.08


def eigenvalues(x):
    angles = x[:, None] + MODES
    return M2 + 4 * np.sin(angles / 2)**2, 2 * np.sin(angles)


def dense_difference(phi):
    shift = np.roll(np.eye(N, dtype=complex), 1, axis=0)
    shift[0, -1] = np.exp(1j * phi)
    return shift - np.eye(N)


def loop_mean(m2):
    constant = 2 * np.cosh(N * np.arccosh(1 + m2 / 2))
    i0, i1, i2 = iv(np.arange(3), BETA)
    return (constant * i1 - i0 - i2) / (constant * i0 - 2 * i1)


def factors(lam, split):
    if split:
        return (lam + SHIFT, lam / (lam + SHIFT))
    return (lam,)


def potential(x, fields):
    lam, _ = eigenvalues(x)
    terms = factors(lam, len(fields) == 2)
    return (-BETA * np.cos(N * x)
            + sum((rho / term).sum(axis=1) for rho, term in zip(fields, terms, strict=True)))


def gradient(x, fields):
    lam, deriv = eigenvalues(x)
    if len(fields) == 2:
        heavy, ratio = fields
        scale = heavy / (lam + SHIFT)**2 + ratio * SHIFT / lam**2
    else:
        scale = fields[0] / lam**2
    return N * BETA * np.sin(N * x) - (scale * deriv).sum(axis=1)


def integrate(x, p, fields):
    p = p - DT / 2 * gradient(x, fields)
    for j in range(STEPS):
        x = x + DT * p
        p = p - (DT / 2 if j == STEPS - 1 else DT) * gradient(x, fields)
    return x, p


def run_hmc(split, seed, draws, chains):
    rng = np.random.default_rng(seed)
    x = np.linspace(0, 2 * np.pi, chains, endpoint=False)
    warmup = 128
    readings = np.empty((draws, chains))
    accepted = 0
    for iteration in range(warmup + draws):
        lam, _ = eigenvalues(x)
        # Only |phi_k|^2 enters; a unit complex Gaussian has exponential intensity.
        fields = tuple(rng.exponential(size=lam.shape) * term for term in factors(lam, split))
        p = rng.normal(size=chains)
        proposal, p_end = integrate(x, p, fields)
        delta = potential(proposal, fields) - potential(x, fields) + (p_end**2 - p**2) / 2
        keep = np.log(rng.random(chains)) < -delta
        x = np.where(keep, proposal, x) % (2 * np.pi)
        if iteration >= warmup:
            readings[iteration - warmup] = np.cos(N * x)
            accepted += int(keep.sum())
    means = readings.mean(axis=0)
    se = means.std(ddof=1) / np.sqrt(chains)
    ess = readings.var(ddof=1) / se**2
    factor_gradients = draws * chains * (STEPS + 1) * (2 if split else 1)
    return dict(seed=seed, chains=chains, retained_per_chain=draws, warmup_per_chain=warmup,
                mean=float(means.mean()), se_between_chains=float(se),
                acceptance=accepted / readings.size, effective_measurements=float(ess),
                factor_gradients_per_effective_W=float(factor_gradients / ess),
                independent_chain_means=means.tolist())


def measure(profile):
    deep = profile == 'deep'
    draws, chains = (2048, 64) if deep else (768, 48)
    base_seed = 202609110 if deep else 202609010
    x = np.linspace(0, 2 * np.pi, 4096, endpoint=False)
    lam, _ = eigenvalues(x)
    heavy, ratio = factors(lam, True)
    det = lam.prod(axis=1)
    w = np.cos(N * x)
    weights = np.exp(BETA * w) * det
    exact = float(loop_mean(M2))
    quadrature = float(np.average(w, weights=weights))
    dense_error = 0.0
    for angle in x[::17]:
        b = dense_difference(N * angle)
        matrix = M2 * np.eye(N) + b @ b.conj().T
        dense_error = max(dense_error, abs(np.linalg.det(matrix) - eigenvalues(np.array([angle]))[0].prod()))
    archive = {}
    for label, mask in [('111111', [1]*N), ('011111', [0,1,1,1,1,1])]:
        pair = []
        for phi in [0., 2*np.pi/3]:
            b = np.diag(mask) @ dense_difference(phi) @ np.diag(mask)
            pair.append(float(np.linalg.det(np.eye(N) + b @ b.conj().T).real))
        archive[label] = pair
    probe_x = x[::57]
    probe_p = np.cos(2.2 * probe_x)
    field_shape = eigenvalues(probe_x)[0].shape
    gradient_errors, reversals = [], []
    for split in (False, True):
        fields = tuple(t * np.linspace(.2, 1.3, field_shape[1])
                       for t in factors(eigenvalues(probe_x)[0], split))
        h = 2e-6
        numeric = (potential(probe_x+h, fields)-potential(probe_x-h, fields))/(2*h)
        gradient_errors.append(float(np.max(np.abs(numeric-gradient(probe_x, fields)))))
        last_x, last_p = integrate(probe_x, probe_p, fields)
        first_x, first_p = integrate(last_x, -last_p, fields)
        reversals.append(float(max(np.max(abs(first_x-probe_x)), np.max(abs(first_p+probe_p)))))
    estimates = {name: run_hmc(split, base_seed + int(split), draws, chains)
                 for name, split in [('direct', False), ('hasenbusch', True)]}
    ratio_error = float(np.max(abs(heavy.prod(axis=1) * ratio.prod(axis=1) / det - 1)))
    checks = {
        'archive_full_and_cut': np.allclose(list(archive.values()), [[320,323],[89,89]], rtol=0, atol=2e-12),
        'dense_seam_matches_uniform_modes': dense_error < 1e-11,
        'pointwise_factorization': ratio_error < 1e-12,
        'quadrature_matches_Bessel': abs(exact-quadrature) < 1e-12,
        'dropping_ratio_changes_W': abs(loop_mean(M2+SHIFT) - exact) > .05,
        'both_gradients_and_reversals': max(gradient_errors) < 2e-7 and max(reversals) < 1e-10,
        'both_HMC_readouts': all(abs(v['mean']-exact) < min(.025, 5*v['se_between_chains'])
                                 and .5 < v['acceptance'] < 1 for v in estimates.values()),
    }
    output = dict(ring_sites=N, units='lattice units', mass_squared=M2, shift_squared=SHIFT,
                  beta=BETA, observable='Re W = cos(6x)', exact_W=exact,
                  wrong_target_heavy_factor_only_W=float(loop_mean(M2+SHIFT)),
                  trajectory=dict(leapfrog_steps=STEPS, step_size=DT),
                  hmc={k:{f:n for f,n in v.items() if f != 'independent_chain_means'}
                       for k,v in estimates.items()},
                  physical_time_per_trajectory=None, metric_response=None)
    diag = dict(dense_determinant_abs_error=float(dense_error), factorization_relative_error=ratio_error,
                quadrature=quadrature, archived_controls=archive, gradient_errors=gradient_errors,
                round_trip_errors=reversals, chain_means={k:v['independent_chain_means'] for k,v in estimates.items()})
    return output, diag, checks
