"""Free occupation gates and rank-preserving one-way drives on the ring."""
import numpy as np
from scipy.fft import fft, ifft, fftfreq
from scipy.linalg import expm
from scipy.special import betainc, roots_legendre


def gates(grid, packet_model):
    radius,cells,steps,_ = grid
    w,p0,mass,length,envelope = packet_model
    q = np.arange(2*radius*cells)/cells-radius
    p = 2*np.pi*fftfreq(len(q),1/cells)
    times = np.arange(2*steps+1)/steps
    initial = np.zeros(len(q),complex)
    inside = abs(q+1)<w
    initial[inside] = envelope(q[inside]+1)*np.exp(1j*p0*q[inside])
    spectral = fft(initial)
    tails = np.empty((len(times),2))
    norm_error = 0.
    edges = [np.searchsorted(q,a) for a in (0.,length)]
    # Both edges are grid points, and both tails have an even number of cells.
    for j,t in enumerate(times):
        density = abs(ifft(spectral*np.exp(-.5j*t*p**2/mass)))**2
        norm_error = max(norm_error,abs(density.sum()/cells-1))
        for i,a in enumerate(edges):
            assert (len(q)-a)%2==0
            tails[j,i] = (density[a]+density[0]+4*density[a+1::2].sum()+2*density[a+2::2].sum())/(3*cells)
    tails[0] = 0.
    # Analytic rigid-translation validation with the same initial envelope.
    pos = np.array([0.,length])[None,:]+1-times[:,None]
    z = .5*(1-np.sin(.5*np.pi*np.clip(pos/w,-1,1)))
    rigid = betainc(4.5,4.5,z)
    return times,tails,rigid,float(norm_error)


class Hamiltonians:
    def __init__(self, matrices, initial):
        self.matrices = matrices
        self.initial = initial
        self.systems = [np.linalg.eigh(h) for h in matrices]

    def advance(self, states, durations, region):
        values,basis = self.systems[region]
        phases = np.exp(-1j*np.asarray(durations)[:,None]*values)
        return basis @ ((basis.conj().T @ states)*phases[:,:,None])


class Schedule:
    def __init__(self, times, tails, system, order):
        self.times = times
        self.tails = tails
        self.system = system
        self.maxima = np.maximum.accumulate(tails,axis=0)
        # Any rank outside these intervals crosses each individual gate at most once.
        self.decreases = [(times[i],tails[i+1,k],tails[i,k])
                          for i,k in zip(*np.where(np.diff(tails,axis=0)<0))]
        edges = sorted((lo,hi) for _,lo,hi in self.decreases)
        self.reversed_intervals = []
        for lo,hi in edges:
            if self.reversed_intervals and lo<=self.reversed_intervals[-1][1]:
                self.reversed_intervals[-1][1] = max(self.reversed_intervals[-1][1],hi)
            else:
                self.reversed_intervals.append([lo,hi])
        nodes,weights = roots_legendre(order)
        theta = (nodes+1)*np.pi/2
        self.nodes = .5*(1-np.cos(theta))
        self.weights = weights*np.pi/4*np.sin(theta)

    def at(self,t):
        return np.array([np.interp(t,self.times,col) for col in self.tails.T])

    def first_times(self,ranks,k):
        last = len(self.times)-1
        idx = np.searchsorted(self.maxima[:,k],ranks)
        valid = (idx>0)&(idx<=last)
        result = np.full(len(ranks),np.inf)
        j = idx[valid]
        fraction = (ranks[valid]-self.tails[j-1,k])/(self.tails[j,k]-self.tails[j-1,k])
        result[valid] = self.times[j-1]+fraction*(self.times[j]-self.times[j-1])
        result[idx==0] = self.times[0]
        return result

    def repeated_path(self,r,t):
        events=[]
        for k in range(2):
            tail = self.tails[:,k]
            for i in np.flatnonzero(np.diff((tail>r).astype(int))):
                when = self.times[i]+(r-tail[i])/(tail[i+1]-tail[i])*(self.times[i+1]-self.times[i])
                if 0<when<t:
                    events.append(when)
        bounds = [0.,*sorted(events),t]
        psi = self.system.initial[None,:,:]
        for a,b in zip(bounds,bounds[1:]):
            if b>a:
                region = int((r<self.at((a+b)/2)).sum())
                psi = self.system.advance(psi,[b-a],region)
        return psi[0]

    def states(self,ranks,t):
        t0 = np.minimum(self.first_times(ranks,0),t)
        t1 = np.minimum(self.first_times(ranks,1),t)
        psi = np.broadcast_to(self.system.initial,(len(ranks),*self.system.initial.shape))
        for region,durations in enumerate((t0,t1-t0,t-t1)):
            psi = self.system.advance(psi,durations,region)
        reverse = np.zeros(len(ranks),bool)
        for lo,hi in self.reversed_intervals:
            reverse |= (ranks>=lo)&(ranks<=hi)
        for i in np.flatnonzero(reverse):
            psi[i] = self.repeated_path(ranks[i],t)
        return psi

    def read(self,t):
        s0,s1 = self.at(t)
        chunks = []
        for lo,hi in ((0.,s1),(s1,s0)):
            if hi<=lo:
                chunks.append(np.zeros((4,2)))
                continue
            ranks = lo+(hi-lo)*self.nodes
            states = self.states(ranks,t)
            power = .5*(abs(states[:,8:,:])**2).reshape(-1,4,2,2).sum(axis=2)
            chunks.append(np.einsum("r,rij->ij",(hi-lo)*self.weights,power))
        return sum(chunks),chunks[0]


def direct_replay(schedule,ranks,stop):
    # March separately in time, with exact within-cell splits at each threshold.
    # Uses dense exponential products, independently of the inverse event map.
    h = schedule.system.matrices
    dt = schedule.times[1]-schedule.times[0]
    step = [expm(-1j*dt*v) for v in h]
    out=[]
    for r in ranks:
        psi = schedule.system.initial.copy()
        for j in range(round(stop/dt)):
            left,right = schedule.tails[j:j+2]
            fractions = sorted((r-a)/(b-a) for a,b in zip(left,right) if min(a,b)<r<max(a,b))
            if not fractions:
                psi = step[int((r<(left+right)/2).sum())] @ psi
            else:
                bounds = [0.,*fractions,1.]
                for a,b in zip(bounds,bounds[1:]):
                    region = int((r<left+.5*(a+b)*(right-left)).sum())
                    psi = expm(-1j*(b-a)*dt*h[region]) @ psi
        out.append(psi)
    return np.array(out)
