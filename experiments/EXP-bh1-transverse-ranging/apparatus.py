"""Local material exchange on an auxiliary lattice and a tagged round-trip meter."""
from functools import lru_cache
from itertools import combinations, product
import math

import numpy as np


PORTS = ('O','X','Y','Z','P')
PAIRS = tuple(combinations(PORTS, 2))
# Two transverse actuator switches advance one at a time after a real reunion.
DETENTS = ((0,0), (0,1), (1,1), (1,0))


def assembly(detent, scale=1):
    y, z = detent
    tips = dict(O=(0,0,0), X=(12,0,0), Y=(3,8,0) if y else (0,12,0),
                Z=(2,3,9) if z else (0,0,12), P=(6,4,4))
    return {key: tuple(scale*x for x in xyz) for key, xyz in tips.items()}


class Exchange:
    def __init__(self, refinement):
        self.refinement = refinement
        self.window = 512*refinement**2
        self.rate = 2048*refinement**2
        # The support cannot reach a boundary during this run.
        # Keep low offsets for the readers while evolving the whole 1D field.
        self.span = 24*refinement
        self.history = np.empty((self.window+1, self.span+1))
        bank = np.zeros(2*self.window+3)
        center = self.window+1
        bank[center] = 1.
        for tick in range(self.window+1):
            self.history[tick] = bank[center:center+self.span+1]
            if tick < self.window:
                bank[1:-1] = (bank[:-2]+2*bank[1:-1]+bank[2:])*.25
        self.mass_error = abs(bank.sum()-1.)

    def trace(self, offset, enabled):
        # Separable propagator of the three sequential conservative nearest-
        # neighbour sweeps. Only the forward model sees tip addresses.
        out = np.ones(self.window+1)
        for dx, on in zip(offset, enabled, strict=True):
            if on:
                out *= self.history[:, abs(dx)]
            elif dx:
                return np.zeros_like(out)
        return out

    @lru_cache(maxsize=512)
    def flight(self, offset, enabled):
        curve = self.trace(offset, enabled)
        # A local latch fires on the first decline after a positive maximum.
        descents = np.flatnonzero((curve[:-1]>0) & (curve[1:]<curve[:-1]))
        if not descents.size:
            return None
        peak = int(descents[0])
        return peak+1  # The receiver needs the following sample.

    def send(self, first, second, enabled):
        delta = tuple(int(self.refinement*(b-a)) for a,b in zip(first,second,strict=True))
        if any(d != self.refinement*(b-a) for d,a,b in zip(delta,first,second,strict=True)):
            raise ValueError('Tip lies between cells')
        return 0 if not any(delta) else self.flight(delta,enabled)

    def record(self, tips, enabled=(True,True,True), clock_offset=0):
        arming = {'O':0}
        for name in PORTS[1:]:
            arming[name] = self.send(tips['O'],tips[name],enabled)
        clocks = {}
        last = 0
        for a,b in PAIRS:
            arrivals = []
            for sender,receiver in ((a,b),(b,a)):
                launch = arming[sender]
                if launch is None:
                    arrivals.append(None)
                    continue
                outward = self.send(tips[sender],tips[receiver],enabled)
                inward = self.send(tips[receiver],tips[sender],enabled)
                if outward is None or inward is None:
                    arrivals.append(None)
                    continue
                end = launch+outward+inward
                last = max(last,end)
                # The physical transmitter stamps the launch and echo on
                # its own local counter. Other clocks may have arbitrary zeros.
                zero = clock_offset+137*(PORTS.index(sender)+1)
                arrivals.append([zero+launch,zero+end])
            clocks[a+b] = arrivals
        return dict(clocks=clocks, armed=arming, last_echo=last)

    def calibrate(self):
        origin, end = (0,0,0),(14,0,0)
        return self.send(origin,end,(True,)*3)+self.send(end,origin,(True,)*3)

    def check_direct(self):
        # Independent explicit 3D scatter, including disabled axes.
        worst = 0.
        for active in ((True,True,True),(True,False,True),(True,False,False)):
            grid = np.zeros((17,17,17))
            grid[8,8,8] = 1.
            for time in range(7):
                for d in product(range(3),repeat=3):
                    observed = grid[tuple(8+x for x in d)]
                    worst = max(worst,abs(observed-self.trace(d,active)[time]))
                for axis,on in enumerate(active):
                    if on:
                        grid = (np.roll(grid,1,axis)+2*grid+np.roll(grid,-1,axis))*.25
        return worst


def decode(packet, rod_roundtrip):
    """Only counter pairs and one rod enter the inverse problem."""
    distances = {}
    for key, directions in packet['clocks'].items():
        if any(row is None for row in directions):
            distances[key] = None
            continue
        lengths = [b-a for a,b in directions]
        if lengths[0] != lengths[1]:
            raise ValueError('Nonreciprocal echo')
        # Two one-sample latch delays per round trip, including the rod.
        if lengths[0] == 0:
            distances[key] = 0.
            continue
        if lengths[0] <= 2:
            raise ValueError('Echo shorter than the latch delays')
        distances[key] = 14*math.sqrt((lengths[0]-2)/(rod_roundtrip-2))
    return distances


def reconstruct(d):
    keys = ('OX','OY','OZ','XY','XZ','YZ')
    if any(d[k] is None for k in keys):
        return None
    axes = 'XYZ'
    gram = np.diag(np.asarray([d['O'+a]**2 for a in axes], dtype=float))
    for i,j in combinations(range(3),2):
        a,b = axes[i],axes[j]
        gram[i,j] = gram[j,i] = (gram[i,i]+gram[j,j]-d[a+b]**2)/2
    eigen = np.linalg.eigvalsh(gram)
    if eigen[0] <= 1e-12*max(1.,eigen[-1]):
        return dict(positive=False, eigenvalues=eigen.tolist())
    basis = np.linalg.cholesky(gram)
    # P is mounted on the same side of OXY as Z. ZP is held out.
    rhs = np.array([(d['OP']**2+d['O'+a]**2-d[a+'P']**2)/2 for a in 'XY'])
    px,py = np.linalg.solve(basis[:2,:2],rhs)
    height2 = d['OP']**2-px**2-py**2
    if height2 < 0:
        raise ValueError('Fifth tip incompatible with the measured base')
    p = np.array([px,py,math.sqrt(height2)])
    return dict(positive=True, eigenvalues=eigen.tolist(),
                volume=math.sqrt(np.linalg.det(gram))/6,
                transverse_altitudes=[basis[1,1],basis[2,2]],
                heldout_ZP_predicted=float(np.linalg.norm(p-basis[2])),
                heldout_ZP_read=d['ZP'])
