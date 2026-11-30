"""Energy-preserving propagation on a closed line with three matrix-valued regions."""
import numpy as np
from scipy import sparse
from scipy.fft import fft, fftfreq, next_fast_len
from scipy.sparse.linalg import splu

MASS = 32.
LENGTH = .25
CHANNELS = 16
REFERENCE_ENERGY = 24.  # Common rotating frame for every packet and control.


class Line:
    def __init__(self, radius, cells, steps):
        self.dx = 1/cells
        self.dt = 1/steps
        self.q = (np.arange(2*radius*cells)+.5)*self.dx-radius
        self.regions = np.searchsorted([0., LENGTH], self.q)
        self.slices = [np.flatnonzero(self.regions==k) for k in range(3)]
        self.detector = np.searchsorted(self.q, -.5)
        self.coeff = np.array([30., -16., 1.])/(24*MASS*self.dx**2)

    def flux(self, near):
        # Four sites straddle the detector, whose cut is between near[1] and near[2].
        def bond(i,j):
            return np.sum(near[i].conj()*near[j], axis=0).imag
        return -2*(self.coeff[1]*bond(1,2)+self.coeff[2]*(bond(0,2)+bond(1,3)))


class Evolution:
    def __init__(self, line, bare, contact):
        self.line = line
        self.bare = bare
        self.contact = contact
        systems = [np.linalg.eigh(h+c) for h,c in zip(bare,contact)]
        self.bases = [pair[1] for pair in systems]
        onsite = np.stack([pair[0] for pair in systems])[line.regions].ravel()
        n = len(onsite)
        rows, cols = [np.arange(n)], [np.arange(n)]
        data = [line.coeff[0]+onsite-REFERENCE_ENERGY]
        channels = np.arange(CHANNELS)
        for stride in (1,2):
            same = line.regions[:-stride]==line.regions[stride:]
            indices = (np.flatnonzero(same)[:,None]*CHANNELS+channels).ravel()
            rows.extend([indices,indices+stride*CHANNELS])
            cols.extend([indices+stride*CHANNELS,indices])
            data.extend([np.full(indices.size,line.coeff[stride])]*2)
            for i in np.flatnonzero(~same):
                j = i+stride
                coupling = self.bases[line.regions[i]].conj().T @ self.bases[line.regions[j]]
                ii,jj = np.meshgrid(i*CHANNELS+channels,j*CHANNELS+channels,indexing="ij")
                rows.extend([ii.ravel(),jj.ravel()])
                cols.extend([jj.ravel(),ii.ravel()])
                data.extend([line.coeff[stride]*coupling.ravel(),line.coeff[stride]*coupling.conj().ravel()])
        h = sparse.coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n)).tocsc()
        lhs = sparse.eye(n,format="csc")+(.5j*line.dt)*h
        self.solve = splu(lhs,permc_spec="MMD_AT_PLUS_A").solve

    def start(self, packet, states):
        # Initial support lies entirely to the left. Site amplitudes include sqrt(dx).
        spins = self.bases[0].conj().T @ states
        return (packet[:,None,None]*spins[None,:,:]).reshape(-1,states.shape[1])

    def advance(self, old):
        return 2*self.solve(old)-old

    def physical(self, field):
        z = field.reshape(len(self.line.q),CHANNELS,-1)
        psi = np.empty_like(z)
        for indices,basis in zip(self.line.slices,self.bases):
            psi[indices] = basis @ z[indices]
        return psi

    def measure(self, psi):
        line = self.line
        # Zero-padding measures the symbol of the finite Dirichlet compression
        # with zero continuation, including all bonds to both boundary ghost sites.
        nfft = next_fast_len(2*len(psi))
        modes = fft(psi,n=nfft,axis=0,norm="ortho")
        spectral_weight = np.sum(abs(modes)**2,axis=1)
        k = 2*np.pi*fftfreq(nfft,line.dx)
        u = np.sin(.5*k*line.dx)**2
        symbol = (2*u/(MASS*line.dx**2))*(1+u/3)
        kinetic = symbol @ spectral_weight
        continuum = (k**2/(2*MASS)) @ spectral_weight
        ring = np.zeros(psi.shape[-1])
        contact = np.zeros_like(ring)
        regions,ports = [],[]
        for indices,h,g in zip(line.slices,self.bare,self.contact):
            section = psi[indices]
            weights = np.sum(abs(section)**2,axis=0)
            regions.append(weights.sum(axis=0))
            ports.append(.5*weights[8:].reshape(4,2,-1).sum(axis=1))
            ring += (section.conj()*(h @ section)).real.sum(axis=(0,1))
            contact += (section.conj()*(g @ section)).real.sum(axis=(0,1))
        wall = abs(line.q)>abs(line.q[0])-1
        return dict(kinetic=kinetic,continuum_kinetic=continuum,ring=ring,contact=contact,
                    total=kinetic+ring+contact,regions=np.array(regions).T,ports=(ports[1]+ports[2]).T,
                    passed_ports=ports[2].T,outer_unit=np.sum(abs(psi[wall])**2,axis=(0,1)))
