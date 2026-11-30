"""Frozen two-resonance reconstruction. Coordinates and energies use model units."""
import numpy as np
from scipy.optimize import brentq

J = 0.20
G = 0.28
PROBE = 0.31
PORT_LOSS = 0.35
PROBE_DAMPING = 0.12
INTENSITY = 0.018
P_AXIS = np.linspace(-1.6, 1.6, 321)
H_AXIS = np.linspace(-0.6, 0.75, 136)
X = np.linspace(-1.2, 1.2, 49)
SETTINGS = (-0.55, 0.0, 0.55)
U = np.array([-0.04, -0.02, -0.01, 0.0, 0.01, 0.02, 0.04, 1.0])
KT = 8.617333262e-5 * 300.0
SIG = np.sqrt(2 * KT * 2.0 / 535.0)


def couplings(setting):
    return G * np.exp(setting / 2), G * np.exp(-setting / 2)


def spectral(setting):
    a, b = couplings(setting)
    bright = np.array([a, b]) / np.hypot(a, b)
    dark = np.array([b, -a]) / np.hypot(a, b)

    def mixing(x):
        return bright @ np.array([[x/2, J], [J, -x/2]]) @ dark

    fw = brentq(mixing, X[0], X[-1], xtol=1e-14)
    operator = np.array([[fw/2, J, a], [J, -fw/2, b], [a, b, -1j*PORT_LOSS]])
    eig, vectors = np.linalg.eig(operator)
    k = np.argmin(np.abs(vectors[2]))
    residual = np.linalg.norm(operator @ vectors[:, k] - eig[k] * vectors[:, k])
    assert abs(vectors[2,k]) < 1e-10 and abs(eig[k].imag) < 1e-10 and residual < 1e-10
    assert abs(fw - J*(a/b-b/a)) < 1e-12
    return dict(x=float(fw), half_width_error=1e-10, port_weight=float(abs(vectors[2,k])**2),
                eigen_residual=float(residual))


def fields(setting):
    """F_both-F_singleA-F_singleB+F_empty is the new two-path actuator."""
    x, h = np.meshgrid(P_AXIS, H_AXIS, indexing='ij')
    a, b = couplings(setting)
    energy = PROBE + 1j * PROBE_DAMPING
    d1, d2 = energy - x/2, energy + x/2
    det = d1*d2 - J**2

    def response(g1, g2):
        v1 = (d2*g1 + J*g2)/det
        v2 = (J*g1 + d1*g2)/det
        aw = 1/(energy-h+1j*PORT_LOSS-g1*v1-g2*v2)
        w1, w2 = v1*aw, v2*aw
        force = np.stack([-INTENSITY*(abs(w1)**2-abs(w2)**2)/2,
                          -INTENSITY*abs(aw)**2], axis=-1)
        return force, w1, w2

    full, w1, w2 = response(a,b)
    left, _, _ = response(a,0)
    right, _, _ = response(0,b)
    empty, _, _ = response(0,0)
    additive = left + right - empty
    base = additive - 0.2*np.stack([x,h],axis=-1)
    amp = full-additive
    norm = np.hypot(a,b)
    dark = abs((b*w1-a*w2)/norm)**2
    bright = abs((a*w1+b*w2)/norm)**2
    table = np.ascontiguousarray(np.concatenate([base,amp],axis=-1))
    return table, np.stack([dark,bright],axis=-1)


def interpolate(table, p, h):
    i = np.clip((p+1.6)*100, 0, len(P_AXIS)-1)
    j = np.clip((h+0.6)*100, 0, len(H_AXIS)-1)
    ix = np.minimum(i.astype(int),len(P_AXIS)-2)
    iy = np.minimum(j.astype(int),len(H_AXIS)-2)
    s, t = (i-ix)[...,None], (j-iy)[...,None]
    return ((1-s)*((1-t)*table[ix,iy]+t*table[ix,iy+1])
            + s*((1-t)*table[ix+1,iy]+t*table[ix+1,iy+1]))
