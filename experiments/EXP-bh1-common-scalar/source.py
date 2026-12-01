"""Prepare one quantum on a lossless time-bin bus with a two-level emitter."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import spherical_jn


def prepare(half_window, width):
    # Orthogonal bins contain their share of the same carrier exp(-2iv).
    # Use its rotating frame to integrate the bin amplitudes.
    edges = np.linspace(-half_window, half_window, round(2*half_window/width)+1)
    mid = (edges[:-1]+edges[1:])/2
    nodes, weights = leggauss(10)
    t = abs(mid[:, None]+width*nodes/2)
    envelope = np.sqrt(7/(10*np.pi))*15*spherical_jn(2,t)/t**2
    projected = np.sqrt(width)/2*(envelope @ weights)
    captured = float(projected @ projected)
    target = projected/np.sqrt(captured)
    # Program rotations in advance. A signed angle supplies the phase pi
    # on negative lobes. Suffix norms avoid cancellation in the final tail.
    suffix = np.sqrt(np.cumsum(target[::-1]**2)[::-1])
    other = np.r_[suffix[1:],0.]
    angles = np.arctan2(target,other)
    # Evolve |e,vac> with a fresh vacuum bin at every step. Up to one
    # common phase the outgoing bin receives sin(theta) of the excitation.
    excitation = 1.
    emitted = np.empty_like(target)
    balance_error = 0.
    total = 0.
    for i, angle in enumerate(angles):
        emitted[i] = excitation*np.sin(angle)
        excitation *= np.cos(angle)
        total += emitted[i]**2
        balance_error = max(balance_error,abs(total+excitation**2-1))
    report = dict(bins=len(mid), width=width, half_window=half_window,
                projected_continuum_fidelity=captured,
                emitted_norm=float(emitted @ emitted),
                residual_emitter_population=excitation**2,
                discrete_fidelity=float((target @ emitted)**2),
                max_excitation_balance_error=balance_error)

    def emitted_spectrum(omega):
        detuning = omega-2
        phases = np.exp(1j*detuning[:,None]*mid)
        return (np.sqrt(width/(2*np.pi))*np.sinc(width*detuning/(2*np.pi))
                * np.sum(phases*emitted,axis=1))

    return report, emitted_spectrum
