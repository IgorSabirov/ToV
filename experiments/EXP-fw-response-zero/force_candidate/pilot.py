"""Reproduce diagnostics for the candidate generator. Uses no archive trajectories."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from generator import DEFAULT, MODEL, KB, force_tangent, forces_joint, frame, operator, shifted_coordinate


RATIOS = (.8, 1., 1.25)
STEPS = 250
N = 128
U = (-.04, -.02, 0., .02, .04, 1.)


def spectral_point(r, u, qh=.1):
    bright, dark = frame(r)
    def mixing(qp):
        arg, _ = shifted_coordinate(qp, qh, r, u, None, DEFAULT)
        h, _, _ = operator(arg, qh, r)
        return bright @ h @ dark

    # Find resolved crossings of the signed element on the full mechanical interval.
    x = np.linspace(-1.6, 1.6, 161)
    weights = [mixing(v) for v in x]
    roots = [v for v, w in zip(x, weights) if w == 0]
    roots.extend(brentq(mixing, low, high, xtol=1e-14)
                 for low, high, v, w in zip(x, x[1:], weights, weights[1:]) if v*w < 0)
    evidence = []
    for root in sorted(roots):
        arg, _ = shifted_coordinate(root, qh, r, u, None, DEFAULT)
        h, _, _ = operator(arg, qh, r)
        _, vec = np.linalg.eigh(h)
        branch = np.argmax(abs(dark @ vec))
        evidence.append(dict(qp=float(root), y=float(root*DEFAULT.kappa/DEFAULT.j),
                             port_weight=float(vec[2, branch]**2)))
    return evidence


def action(starts, noise, r, u):
    qp, qh = starts.copy()
    total = np.zeros_like(qp)
    sigma = np.sqrt(2 * KB * 300. * 2. / 535.)
    for eta in noise:
        fp, fh = forces_joint(qp, qh, r=r, u=u)
        p1 = qp + 2./535.*fp + sigma*eta[0]
        h1 = qh + 2./535.*fh + sigma*eta[1]
        # The archived reflection and left-endpoint work.
        p1 = np.where(p1 > 1.6, 3.2-p1, p1)
        p1 = np.where(p1 < -1.6, -3.2-p1, p1)
        h1 = np.where(h1 > .75, 1.5-h1, h1)
        h1 = np.where(h1 < -.6, -1.2-h1, h1)
        total += (fp*(p1-qp) + fh*(h1-qh))/(KB*300.)
        qp, qh = p1, h1
    return total


def group_means(values):
    return dict(fw=float(values[:N].mean()), off=float(values[N:].mean()))


def pilot():
    samples = np.random.default_rng(41423)
    inner = samples.uniform(-.15, .15, N)
    outer = samples.uniform(.6, 1.6, N) * samples.choice([-1., 1.], N)
    starts = np.array([np.r_[inner, outer], np.full(2*N, .1)])
    noise = np.random.default_rng(55524).standard_normal((STEPS, 2, 2*N))
    indices = np.random.default_rng(2405).integers(0, N, size=(2000, N))
    points = []
    for r in RATIOS:
        qp, qh = .25, .1
        tangent = np.array(force_tangent(qp, qh, r=r))
        errors = {}
        for step in (.04, .02, .01):
            up = np.array(forces_joint(qp, qh, r=r, u=step))
            down = np.array(forces_joint(qp, qh, r=r, u=-step))
            errors[str(step)] = float(np.max(abs((up-down)/(2*step) - tangent)))
        paths = {u: action(starts, noise, r, u) for u in U}
        delta = paths[1.] - paths[0.]
        intervals = {band: np.quantile(group[indices].mean(axis=1), [.025, .975]).tolist()
                     for band, group in (("fw", delta[:N]), ("off", delta[N:]))}
        points.append(dict(r=r, force_at_probe=list(forces_joint(qp, qh, r=r)),
                           tangent_at_probe=tangent.tolist(), central_tangent_max_error=errors,
                           spectral={str(u): spectral_point(r, u) for u in (-.04, 0., .04)},
                           endpoint_contrast=group_means(delta), endpoint_paired_ci95=intervals,
                           action_secants={str(h): group_means((paths[h]-paths[-h])/(2*h))
                                           for h in (.04, .02)}))
    return dict(model=MODEL, original_execution="NOT_RUN", steps=STEPS, starts_per_band=N,
                seeds=dict(starts=41423, noises=55524, paired_bootstrap=2405), qh_start=.1, probe=[.25, .1],
                memory=DEFAULT.memory_mean, ratios=points)


def verify(observed, reference, field="pilot"):
    if isinstance(reference, dict):
        if observed.keys() != reference.keys():
            raise ValueError(f"{field}: keys differ")
        for key, value in reference.items():
            verify(observed[key], value, field+"."+key)
    elif isinstance(reference, list):
        for index, (left, right) in enumerate(zip(observed, reference, strict=True)):
            verify(left, right, f"{field}[{index}]")
    elif isinstance(reference, float):
        atol = 1e-22 if field.endswith(".port_weight") else 1e-11
        np.testing.assert_allclose(observed, reference, atol=atol, rtol=1e-8, err_msg=field)
    elif observed != reference:
        raise ValueError(f"{field}: values differ")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, help="compare a fresh run with this pilot JSON")
    args = parser.parse_args()
    result = pilot()
    if args.verify:
        verify(result, json.loads(args.verify.read_text()))
        print("Candidate pilot reproduced for all three ratios.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
