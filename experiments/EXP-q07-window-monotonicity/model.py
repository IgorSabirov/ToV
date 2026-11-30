"""Instantaneous phase rate and spectral gap for a sine Galerkin orbit."""
from pathlib import Path
import sys

import numpy as np
from scipy.fft import dst
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "EXP-q10-sol-axial"))
from photometer import canonical, initial


class Orbit:
    def __init__(self, tag, origin, n, tol):
        self.n, self.origin = n, origin
        ids = np.arange(1, n + 1)
        self.w = 7 * ids / (n + 1) - 3.5
        sine = dst(np.eye(n), type=1, norm="ortho")
        self.kinetic = (sine * (np.pi * ids / 7)**2) @ sine.T
        self.potential = 8 * np.pi**2 / np.sqrt(5) * np.cosh(2 * self.w)
        self.kinetic_norm = (np.pi * n / 7)**2
        self.potential_norm = max(self.potential)
        end = 0.231
        geom = solve_ivp(lambda t, y: canonical(y)[0], (0., origin + end),
                         initial(tag), method="DOP853", rtol=tol, atol=tol / 100, dense_output=True)
        if not geom.success:
            raise RuntimeError(geom.message)
        self.geometry = geom.sol
        _, _, _, vec = self.modes(0.)
        seed = vec[:, :2].copy()
        if seed[:, 0] @ (self.w * seed[:, 1]) < 0:
            seed[:, 1] *= -1

        def rhs(t, y):
            _, _, lam, u = self.modes(t)
            freq = np.sqrt(lam)
            cols = y[:-1].reshape(n, 2)
            return np.r_[(-1j * (u @ (freq[:, None] * (u.T @ cols)))).ravel(), freq[1] - freq[0]]

        sol = solve_ivp(rhs, (0., end), np.r_[seed.ravel(), 0j], method="DOP853",
                        rtol=tol, atol=tol / 100, dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        self.solution = sol.sol

    def modes(self, t):
        state = self.geometry(self.origin + t)
        a, c = np.exp(-2 * state[:2])
        matrix = c * self.kinetic
        matrix.flat[::self.n+1] += a * self.potential
        lam, u = eigh(matrix)
        return state, a, lam, u

    def sample(self, t):
        state, inv_a2, lam, u = self.modes(t)
        velocity = canonical(state)[0]
        # The off-diagonal part of L' in its eigenbasis is 2(gamma'-alpha') V/a².
        pair = u[:, 1:3]
        coupling = u.T @ ((2 * (velocity[1] - velocity[0]) * inv_a2 * self.potential)[:, None] * pair)
        denom = lam[None, 1:3] - lam[:, None]
        denom[[1, 2], [0, 1]] = 1.
        coupling[[1, 2], [0, 1]] = 0.
        du, dv = (u @ (coupling / denom)).T
        first, second = pair.T
        m = first @ (self.w * second)
        dm = du @ (self.w * second) + first @ (self.w * dv)
        solution = self.solution(t)
        cols = solution[:-1].reshape(self.n, 2)
        psi, chi = cols.T
        hpsi, hchi = (u @ (np.sqrt(lam)[:, None] * (u.T @ cols))).T

        def apply(x):
            return self.w * x - m * (first * (second @ x) + second * (first @ x))

        pair_x = first * (second @ psi) + second * (first @ psi)
        dpair_x = du * (second @ psi) + first * (dv @ psi) + dv * (first @ psi) + second * (du @ psi)
        op_psi = apply(psi)
        z = np.vdot(chi, op_psi)
        zd = (1j * (np.vdot(hchi, op_psi) - np.vdot(chi, apply(hpsi)))
              - np.vdot(chi, dm * pair_x + m * dpair_x))
        return np.array([np.sqrt(lam[1]) - np.sqrt(lam[0]), z, zd]), lam[:4], solution[-1].real


def disk_bounds(orbit, t, lam, radius):
    # Allow 1e-8 on real ADM coordinates and 1e-4 on low eigenvalues (including background error).
    center_pad = 1e-8
    d = 0.10
    alpha, gamma, pa, pc, phi, pf = orbit.geometry(orbit.origin + t)
    pa, pc, phi, pf = np.abs([pa, pc, phi, pf]) + d
    vol = np.exp(2 * alpha + gamma + 3 * d)
    invvol = np.exp(-2 * alpha - gamma + 3 * d)
    kinetic = (pc**2 + 2 * pa * pc + 2 * pf**2) * invvol / 4
    curvature = np.exp(2 * alpha - gamma + 3 * d)
    potential = vol * phi**2 / 2
    log_speed = max(pc, pc + pa) * invvol / 2
    flow = max(log_speed, 2 * (kinetic + curvature + potential), pf * invvol, vol * phi)
    if radius * flow + center_pad >= d:
        raise ArithmeticError("ADM solution may leave the complex polydisk")

    spectral_pad = 1e-4
    gap_radius = 2.
    if lam[0] - spectral_pad <= gap_radius or min(np.diff(lam)) - 2*spectral_pad <= 2*gap_radius:
        raise ArithmeticError("Low-mode Riesz circles overlap or reach zero")
    eps = np.expm1(2 * radius * log_speed)
    riesz = (2 + (lam[2] + spectral_pad) / gap_radius) * eps
    if riesz >= 1:
        raise ArithmeticError("Relative resolvent bound failed")
    norm_l = (1 + eps) * np.exp(2 * center_pad) * (
        np.exp(-2 * alpha) * orbit.potential_norm + np.exp(-2 * gamma) * orbit.kinetic_norm)
    h = 2 * np.sqrt(norm_l)
    z = np.exp(2 * radius * h) * max(abs(orbit.w)) * (1 + 2 / (1 - riesz)**2)
    g = 2 * np.sqrt(lam[2] + spectral_pad + gap_radius)
    return np.array([g, z, 2 * z / radius]), np.array([radius * flow + center_pad, riesz])
