"""Three-mode, rank-one-port candidate for R113. Not an authenticated B23 source."""
import argparse
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path
import tempfile

import numpy as np
from scipy.special import expit


KB = 8.617333262e-5
MODEL = "r113-three-mode-secular-v1"


@dataclass(frozen=True)
class Settings:
    j: float = .05
    kappa: float = .10
    g: float = .08
    water_energy: float = -.03
    gamma_l: float = .02
    gamma_r: float = .02
    mu_l: float = -.15
    mu_r: float = .04
    temperature: float = 300.
    spring: float = .2
    detuning_gain: float = .874
    memory_mean: float = .5

    def __post_init__(self):
        if not all(np.isfinite(list(asdict(self).values()))):
            raise ValueError("non-finite parameter")
        if min(self.j, self.kappa, self.g, self.gamma_l, self.gamma_r, self.temperature) <= 0:
            raise ValueError("energy scales, bath widths and temperature must be positive")
        if self.spring < 0 or not 0 <= self.memory_mean <= 1:
            raise ValueError("invalid spring or mean occupation")


DEFAULT = Settings()


def frame(r):
    if not np.isfinite(r) or r <= 0:
        raise ValueError("r must be positive and finite")
    norm = np.hypot(1., r)
    return np.array([1., r, 0.]) / norm, np.array([r, -1., 0.]) / norm


def operator(qp, qh, r, p=DEFAULT, arms=(1, 1)):
    bright, _ = frame(r)
    if arms not in ((0, 0), (1, 0), (0, 1), (1, 1)):
        raise ValueError("invalid arm mask")
    qp, qh = np.broadcast_arrays(np.asarray(qp, float), np.asarray(qh, float))
    if not np.all(np.isfinite(qp)) or not np.all(np.isfinite(qh)):
        raise ValueError("non-finite coordinate")
    dp = np.diag([p.kappa, -p.kappa, 0.])
    dh = np.zeros((3, 3))
    dh[:2, 2] = dh[2, :2] = p.g * bright[:2] * arms
    h0 = np.array([[0., p.j, 0.], [p.j, 0., 0.], [0., 0., p.water_energy]])
    return h0 + qp[..., None, None]*dp + (1 + qh[..., None, None])*dh, dp, dh


def population(energy, p):
    temp = KB * p.temperature
    left = expit((p.mu_l - energy) / temp)
    right = expit((p.mu_r - energy) / temp)
    weight = p.gamma_l / (p.gamma_l + p.gamma_r)
    fill = weight*left + (1 - weight)*right
    slope = -(weight*left*(1-left) + (1-weight)*right*(1-right)) / temp
    return fill, slope


def electronic(qp, qh, r, p=DEFAULT, arms=(1, 1)):
    h, dp, dh = operator(qp, qh, r, p, arms)
    energy, vec = np.linalg.eigh(h)
    fill, _ = population(energy, p)
    cov = (vec * fill[..., None, :]) @ np.swapaxes(vec, -1, -2)
    bright, dark = frame(r)
    return dict(Fp=-np.einsum("...ij,ji->...", cov, dp),
                Fh=-np.einsum("...ij,ji->...", cov, dh),
                ND=np.einsum("i,...ij,j->...", dark, cov, dark),
                NB=np.einsum("i,...ij,j->...", bright, cov, bright))


def frozen_residual(qp, qh, r, p=DEFAULT):
    """Occupation of the SAME reference dark vector in all four arm masks."""
    dark = frame(r)[1]
    def occupation(arms):
        h, _, _ = operator(qp, qh, r, p, arms)
        energy, vec = np.linalg.eigh(h)
        fill, _ = population(energy, p)
        return np.sum(fill * np.einsum("i,...ij->...j", dark, vec)**2, axis=-1)
    return occupation((1, 1)) - occupation((1, 0)) - occupation((0, 1)) + occupation((0, 0))


def shifted_coordinate(qp, qh, r, u, memory, p):
    if not np.isfinite(u):
        raise ValueError("non-finite intervention")
    memory = p.memory_mean if memory is None else np.asarray(memory, float)
    if not np.all((0 <= memory) & (memory <= 1)):
        raise ValueError("prepared memory must lie in [0,1]")
    residual = frozen_residual(qp, qh, r, p)
    return np.asarray(qp) - p.detuning_gain * (memory - p.memory_mean + u*residual), residual


def forces_joint(qp, qh, mode=None, *, r=1., u=None, memory=None, p=DEFAULT):
    """Total forces. Use either continuous u or a candidate endpoint alias."""
    if mode is not None:
        if u is not None or mode not in ("det_off", "det_on"):
            raise ValueError("choose det_off/det_on or a numerical u")
        u = float(mode == "det_on")
    u = 0. if u is None else u
    qarg, _ = shifted_coordinate(qp, qh, r, u, memory, p)
    fields = electronic(qarg, qh, r, p)
    return fields["Fp"] - p.spring*np.asarray(qp), fields["Fh"] - p.spring*np.asarray(qh)


def force_tangent(qp, qh, *, r, u=0., memory=None, p=DEFAULT):
    """Analytical dF/du at fixed state, including at coincident eigenvalues."""
    qarg, residual = shifted_coordinate(qp, qh, r, u, memory, p)
    h, dp, dh = operator(qarg, qh, r, p)
    e, v = np.linalg.eigh(h)
    vt = np.swapaxes(v, -1, -2)
    fill, _ = population(e, p)
    de = e[..., :, None] - e[..., None, :]
    df = fill[..., :, None] - fill[..., None, :]
    _, divided = population((e[..., :, None] + e[..., None, :])/2, p)
    np.divide(df, de, out=divided, where=np.abs(de) > 1e-7 * KB*p.temperature)
    derivative = v @ (divided * (vt @ dp @ v)) @ vt
    factor = p.detuning_gain * residual
    return tuple(factor * np.einsum("...ij,ji->...", derivative, op) for op in (dp, dh))


def grid_arrays(qp, qh, r, u=0., memory=None, p=DEFAULT):
    """Electronic forces exclude the mechanical spring, as in the upstream grid."""
    axes = [np.asarray(a, dtype=float) for a in (qp, qh)]
    if any(a.ndim != 1 or len(a) < 2 or not np.isfinite(a).all() or
           np.any(np.diff(a) <= 0) for a in axes):
        raise ValueError("grid axes must be finite increasing vectors")
    a, b = np.meshgrid(*axes, indexing="ij")
    shifted, residual = shifted_coordinate(a, b, r, u, memory, p)
    return dict(QP=axes[0], QH=axes[1], **electronic(shifted, b, r, p),
                R12=residual, QP_arg=shifted, r=r, u=u, model=MODEL,
                settings=json.dumps(asdict(p), sort_keys=True),
                memory=p.memory_mean if memory is None else memory)


def compare_grid(path, r, u, p=DEFAULT):
    with np.load(path, allow_pickle=False) as other:
        calculated = grid_arrays(other["QP"], other["QH"], r, u, p=p)
        differences = {}
        for name in ("Fp", "Fh", "ND", "NB"):
            reference = other[name]
            if reference.shape != calculated[name].shape or not np.isfinite(reference).all():
                raise ValueError(f"incompatible reference field {name}")
            delta = calculated[name] - reference
            differences[name] = dict(max_abs=float(abs(delta).max()),
                                     rms=float(np.sqrt(np.mean(delta**2))))
    return differences


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r", type=float, required=True)
    parser.add_argument("--u", type=float, default=0.)
    out = parser.add_mutually_exclusive_group(required=True)
    out.add_argument("--save", type=Path, help="save a new candidate electronic grid (.npz)")
    out.add_argument("--compare", type=Path, help="compare on a reference grid's own axes")
    args = parser.parse_args()
    if args.compare:
        print(json.dumps(compare_grid(args.compare, args.r, args.u), indent=2, allow_nan=False))
    else:
        arrays = grid_arrays(np.linspace(-1.6, 1.6, 81), np.linspace(-.6, .75, 61), args.r, args.u)
        with tempfile.NamedTemporaryFile(dir=args.save.parent) as output:
            np.savez_compressed(output, **arrays)
            output.flush()
            os.link(output.name, args.save)  # Publish a complete file without overwriting.

