"""Independent integration of the one-body density matrix for state C."""
import numpy as np
from scipy.integrate import solve_ivp
from ehrenfest import BOND, BONDS, K, OCCUPIED, frame, hoppings


def crosscheck():
    orbitals = frame(0)[:,OCCUPIED["C"]]
    rho0 = orbitals @ orbitals.T
    def derivative(t,y):
        x, v = y[:2].real
        rho = y[2:].reshape(65,65)
        bonds = hoppings(x)
        # Compute both H rho and rho H directly on the site indices.
        comm = np.zeros_like(rho)
        comm[:-1] -= bonds[:,None]*rho[1:]
        comm[1:] -= bonds[:,None]*rho[:-1]
        comm[:,:-1] += rho[:,1:]*bonds
        comm[:,1:] += rho[:,:-1]*bonds
        acceleration = -2*BONDS[BOND]*rho[BOND,BOND+1].real-K*x
        return np.r_[v,acceleration,(-1j*comm).ravel()]
    def reversal(t,y):
        return y[1].real
    reversal.direction=1
    reversal.terminal=True
    sol=solve_ivp(derivative,(0,.20),np.r_[0j,0j,rho0.ravel()],events=reversal,
                  method="DOP853",max_step=1/128,rtol=1e-11,atol=1e-14)
    if not sol.success or len(sol.t_events[0])!=1 or sol.t_events[0][0]<=0:
        raise ValueError("Density-matrix turn was not located")
    y=sol.y_events[0][0]
    x=y[0].real
    rho=y[2:].reshape(65,65)
    basis=frame(x)
    occupations=np.einsum("ij,ij->j",basis,rho@basis).real
    outside=np.ones(65,dtype=bool)
    outside[OCCUPIED["C"]]=False
    return dict(time=float(sol.t_events[0][0]),length=float(1+x),
                outside_number=float(occupations[outside].sum()),
                projector_error=float(np.max(abs(rho@rho-rho))),
                hermiticity_error=float(np.max(abs(rho.conj().T-rho))),
                occupations=occupations.tolist())
