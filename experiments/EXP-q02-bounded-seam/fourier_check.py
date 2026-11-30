"""Independent continuum-kinetic split-step check of the four A/B port contrasts."""
import json
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
from scipy.fft import fft, ifft, fftfreq
from scipy.linalg import expm
from check import preparation, previous, P0, W
from propagate import MASS, LENGTH


def solve(radius, cells, steps):
    h0, h1, contact, states = preparation()
    n = 2*radius*cells
    q = (np.arange(n)+.5)/cells-radius
    k = 2*np.pi*fftfreq(n,1/cells)
    kinetic = k**2/(2*MASS)
    phase = np.exp(-1j*kinetic/steps)
    coords = np.flatnonzero(abs(q+1)<W)
    phi = np.zeros(n,complex)
    phi[coords] = previous["wave_envelope"](q[coords]+1)*np.exp(1j*P0*q[coords])/np.sqrt(cells)
    psi = states[:,:2,None]*phi
    edges = [0,np.searchsorted(q,0),np.searchsorted(q,LENGTH),n]
    ops = [h0,h1+contact,h1]
    full = [expm(-1j*op/steps) for op in ops]
    half = [expm(-.5j*op/steps) for op in ops]

    def potential(matrices):
        for op,i,j in zip(matrices,edges,edges[1:]):
            psi[:,:,i:j] = (op @ psi[:,:,i:j].reshape(16,-1)).reshape(16,2,j-i)

    def energy():
        kinetic_mean = abs(fft(psi,axis=-1,norm="ortho"))**2 @ kinetic
        value = kinetic_mean.sum(axis=0)
        for op,i,j in zip(ops,edges,edges[1:]):
            slab = psi[:,:,i:j]
            applied = (op @ slab.reshape(16,-1)).reshape(slab.shape)
            value += (slab.conj()*applied).real.sum(axis=(0,2))
        return value

    initial_energy = energy()
    potential(half)
    for step in range(2*steps):
        psi = ifft(phase*fft(psi,axis=-1),axis=-1)
        potential(half if step==2*steps-1 else full)
    ports = .5*(abs(psi[8:,:,edges[1]:])**2).reshape(4,2,2,-1).sum(axis=(1,3))
    return dict(radius=radius,cells_per_unit=cells,steps_per_unit=steps,
                contrasts=(ports[:,1]-ports[:,0]).tolist(),end_energy_error=(energy()-initial_energy).tolist(),
                norm_error=((abs(psi)**2).sum(axis=(0,2))-1).tolist(),
                outer_unit_probability=(abs(psi[:,:,abs(q)>radius-1])**2).sum(axis=(0,2)).tolist())


if __name__=="__main__":
    logs=[solve(12,96,512),solve(16,128,1024)]
    print(json.dumps(dict(method="Fourier continuum kinetic energy, symmetric split step, periodic box",
                          time=2,labels=["left","right","merged:old1","merged:old2"],runs=logs),indent=2))
