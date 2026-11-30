"""One classical bond and an occupied spinless Slater subspace."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "EXP-q08-bond-release"))
from trajectory import BOND, BONDS, DIAGONAL, OCCUPIED

K = 512.0
COMMON = np.unique(np.r_[0, 1/1024, 1/512, 1/256, np.arange(1,18)/128])


def hoppings(x):
    bonds = BONDS.copy()
    bonds[BOND] *= 1-x
    return bonds


def frame(x):
    return eigh_tridiagonal(DIAGONAL, -hoppings(x), lapack_driver="stev")[1]


def apply_h(bonds, orbitals):
    out = np.zeros_like(orbitals)
    out[:-1] -= bonds[:, None] * orbitals[1:]
    out[1:] -= bonds[:, None] * orbitals[:-1]
    return out


def force(psi):
    return -2*BONDS[BOND]*np.vdot(psi[BOND], psi[BOND+1]).real


def rhs(y):
    x, v = y[:2].real
    psi = y[2:].reshape(65,-1)
    return np.r_[v, force(psi)-K*x, (-1j*apply_h(hoppings(x),psi)).ravel()]


def advance(y, dt):
    k1 = rhs(y)
    k2 = rhs(y+dt*k1/2)
    k3 = rhs(y+dt*k2/2)
    k4 = rhs(y+dt*k3)
    return y+dt*(k1+2*k2+2*k3+k4)/6


def electronic_energy(x, psi):
    return float(np.vdot(psi,apply_h(hoppings(x),psi)).real)


def sample(t, y, state):
    x, v = y[:2].real
    psi = y[2:].reshape(65,-1)
    coeff = frame(x).T @ psi
    occ = (abs(coeff)**2).sum(axis=1)
    outside = np.ones(65,dtype=bool)
    outside[OCCUPIED[state]] = False
    return dict(time=float(t),length=float(1+x),displacement=float(x),velocity=float(v),
                electronic_force=float(force(psi)),outside_number=float(occ[outside].sum()),
                occupations=occ.tolist())


def simulate(state, dt):
    occupied = OCCUPIED[state]
    psi0 = frame(0)[:,occupied]
    initial_e = electronic_energy(0,psi0)
    y = np.r_[0j, 0j, psi0.ravel()]
    samples = [sample(0,y,state)]
    checkpoint = 1
    maxima = dict(energy_drift=0.,orthogonality_error=0.,particle_number_error=0.)
    t = 0.
    nsteps = 0
    while t < 0.20:
        end = advance(y,dt)
        reached = y[1].real<0<=end[1].real
        span = dt
        if reached:
            span = brentq(lambda h: advance(y,h)[1].real,0.,dt,xtol=5e-15)
            end = advance(y,span)
        while checkpoint < len(COMMON) and COMMON[checkpoint] <= t+span:
            target = COMMON[checkpoint]
            at = end if target==t+span else advance(y,target-t)
            samples.append(sample(target,at,state))
            checkpoint += 1
        t += span
        nsteps += 1
        x, v = end[:2].real
        psi = end[2:].reshape(65,-1)
        gram = psi.conj().T @ psi
        delta_e = electronic_energy(x,psi)-initial_e
        elastic, kinetic = K*x*x/2, v*v/2
        maxima["energy_drift"] = max(maxima["energy_drift"],abs(delta_e+elastic+kinetic))
        maxima["orthogonality_error"] = max(maxima["orthogonality_error"],float(np.max(abs(gram-np.eye(len(occupied))))))
        maxima["particle_number_error"] = max(maxima["particle_number_error"],abs(float(np.trace(gram).real)-len(occupied)))
        y = end
        if reached:
            if checkpoint != len(COMMON):
                raise ValueError("Turn precedes the final shared reading")
            row = sample(t,y,state)
            row.update(electronic_energy_change=float(delta_e),spring_energy=float(elastic),
                       kinetic_energy=float(kinetic),acceleration=float(force(psi)-K*x))
            for record in samples:
                del record["occupations"]
            return dict(first_turn=row,samples=samples,steps=nsteps,diagnostics=maxima)
    raise ValueError("No first compression turn in the registered window")
