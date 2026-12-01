"""Retarded s-wave in AdS5 in advanced coordinates, L = hbar = m = 1."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp


class Packet:
    def __init__(self, horizon, coupling, frequencies, tolerance, offset, outer):
        self.horizon = h = horizon
        self.mu = h*h*(1+h*h)
        self.coupling = coupling
        nodes, weights = leggauss(frequencies)
        self.omega = w = 2 + nodes
        self.quadrature = weights
        self.set_spectrum((15/16)*(1-nodes**2)**2)
        self.tolerance = tolerance

        # The regular horizon series on both sides uses the same complex value.
        d = self.df(h)
        fp2 = 2-6*self.mu/h**4
        pot = self.mass2(h) + 3j*w/h
        deriv_pot = -576*coupling*self.mu**2/h**9 - 3j*w/h**2
        first = pot/(d-2j*w)
        second = (deriv_pot+(pot-fp2-3*d/h)*first)/(2*d-2j*w)

        def evolve(end):
            s = np.copysign(offset*h, end-h)
            initial = np.concatenate((1+s*first+s*s*second/2, first+s*second))
            sol = solve_ivp(self.rhs, (h+s, end), initial, method='DOP853',
                            rtol=tolerance, atol=tolerance*0.04, dense_output=True)
            if not sol.success:
                raise RuntimeError(sol.message)
            return sol.sol

        self.inside = evolve(.10)
        exterior = evolve(outer)
        # r^{4-Delta} phi tends to the complex Dirichlet source coefficient.
        self.delta = 2 + np.sqrt(4+1+40*coupling)
        radii = outer / np.arange(1, 7)
        scaled = exterior(radii)[:frequencies, :] * radii**(4-self.delta)
        self.boundary = np.polynomial.polynomial.polyfit(
            outer/radii/6, scaled.T, 5)[0]
        self.low_order = np.polynomial.polynomial.polyfit(
            outer/radii[:5]/6, scaled[:, :5].T, 4)[0]

    def set_spectrum(self, spectrum):
        self.spectrum = spectrum
        self.weights = self.quadrature*spectrum

    def f(self, r):
        h = self.horizon
        return (r-h)*(r+h)*(1+(1+h*h)/r**2)

    def df(self, r):
        return 2*r+2*self.mu/r**3

    def mass2(self, r):
        return 1+self.coupling*(40+72*self.mu**2/r**8)

    def rhs(self, r, state):
        p, dp = np.split(state, 2)
        f = self.f(r)
        ddp = ((self.mass2(r)+3j*self.omega/r)*p
               -(self.df(r)+3*f/r-2j*self.omega)*dp)/f
        return np.concatenate((dp, ddp))

    def read(self, r, v):
        p, dp = np.split(self.inside(r), 2)
        a = self.weights*np.exp(-1j*self.omega*v)/self.boundary
        field = a @ p
        pv = np.imag(((-1j*self.omega*a) @ p)/field)
        pr = np.imag((a @ dp)/field)
        radial = pv+self.f(r)*pr
        factor = -pr*(pv+radial)
        return abs(field), pr, radial, factor

    def check_flux(self):
        worst = 0.
        for r in np.linspace(.1, .4, 121):
            p, dp = np.split(self.inside(r), 2)
            flux = r**3*(self.f(r)*np.imag(p.conj()*dp)-self.omega*abs(p)**2)
            worst = max(worst, max(abs(flux/(-self.omega*self.horizon**3)-1)))
        return worst

    def track(self):
        # Tag the event (r,v)=(0.4,0) in the common boundary time convention.
        # v and phase are tracked even after a loss of timelikeness; proper
        # time is reported only up to the first loss found along the ray.
        def path(r, y):
            _, pr, radial, b = self.read(r, y[0])
            return [pr/radial, b/radial]

        def timelike_boundary(r, y):
            return self.read(r, y[0])[3]

        _, _, radial0, b0 = self.read(.4, 0.)
        if radial0 >= 0 or b0 <= 0:
            return dict(initial_B=b0, initial_radial=radial0, endpoint=.4,
                        status='ineligible_at_start', readings=[])
        timelike_boundary.terminal = True
        sol = solve_ivp(path, (.4,.1), [0.,0.], events=timelike_boundary,
                        method='DOP853', rtol=4*self.tolerance, atol=self.tolerance,
                        dense_output=True, max_step=.0004)
        if not sol.success:
            raise RuntimeError(sol.message)
        end = sol.t[-1]
        # Independent clock audit: unwrap the complex field phase on the
        # path. For a timelike phase ray dS/d(tau) = -m = -1.
        sample_r = np.linspace(.4, end, 1801)
        times = sol.sol(sample_r)
        amplitudes, b_values, radial_values = [], [], []
        for r, v in zip(sample_r, times[0]):
            p = self.inside(r)[:len(self.omega)]
            a = self.weights*np.exp(-1j*self.omega*v)/self.boundary
            amplitudes.append(a @ p)
            _, _, radial, b = self.read(r, v)
            b_values.append(b)
            radial_values.append(radial)
        phase_steps = np.diff(np.unwrap(np.angle(amplitudes)))
        phase_clock_error = max(abs(times[1]+np.r_[0., np.cumsum(phase_steps)]))
        readings = []
        for r in sorted({.4, .2, .1, end}, reverse=True):
            if r < end:
                continue
            v, tau = sol.sol(r)
            amp, _, radial, b = self.read(r, v)
            readings.append(dict(r=r, v=v, tau=tau, modulus=amp, radial=radial, B=b))
        return dict(initial_B=b0, initial_radial=radial0, endpoint=end,
                    status='null_phase_gradient' if sol.t_events[0].size else 'cutoff',
                    readings=readings, phase_clock_error=phase_clock_error,
                    largest_phase_step=max(abs(phase_steps)), min_B=min(b_values),
                    max_radial=max(radial_values), min_modulus=min(abs(np.array(amplitudes))))

    def report(self):
        # Integrated inward KG current per unit solid angle, for Fourier
        # convention J(v)=integral a(w)exp(-iwv)dw. Parseval supplies 2*pi.
        charge = 2*np.pi*self.horizon**3*np.sum(
            self.quadrature*abs(self.spectrum)**2*self.omega/abs(self.boundary)**2)
        return dict(horizon=self.horizon, source_peak=float(abs(sum(self.weights))),
                    absorbed_charge=charge, flux_error=self.check_flux(),
                    boundary_extraction_error=max(abs(self.low_order/self.boundary-1)),
                    ray=self.track())
