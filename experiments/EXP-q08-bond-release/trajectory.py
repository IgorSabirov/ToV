"""Release a single spring coordinate on a specified, occupied adiabatic surface."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

EXPERIMENTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXPERIMENTS / "EXP-q08-wall-material"))
from model import hopping
sys.path.insert(0, str(EXPERIMENTS / "EXP-q08-bond-force"))
from meter import sector_energies

BOND = 30
BONDS = hopping(65, "wall")
DIAGONAL = np.zeros(65)
OCCUPIED = {"A": np.arange(32), "B": np.arange(33), "C": np.r_[0:31, 33]}


def electronic_force(x, state):
    # Hellmann–Feynman at the current length; no archived force enters the dynamics.
    bonds = BONDS.copy()
    bonds[BOND] *= 1 - x
    _, orbitals = eigh_tridiagonal(DIAGONAL, -bonds, lapack_driver="stev")
    indices = OCCUPIED[state]
    return float(-2*BONDS[BOND]*(orbitals[BOND, indices] @ orbitals[BOND+1, indices]))


def integrate(state, stiffness, mass, max_step):
    def rhs(t, y):
        x, velocity = y
        return (velocity, (electronic_force(x, state) - stiffness*x)/mass)

    def turn(t, y):
        return y[1]

    turn.direction = 1
    turn.terminal = True
    sol = solve_ivp(rhs, (0, 0.20), (0.0, 0.0), method="DOP853", events=turn,
                    rtol=1e-11, atol=(1e-15, 1e-14), max_step=max_step, dense_output=True)
    if not sol.success or len(sol.t_events[0]) != 1 or sol.t_events[0][0] <= 0:
        raise ValueError(f"{state} did not turn in the registered interval")
    return sol


def diagnose(state, sol, stiffness, mass, shared_times):
    turn_time = float(sol.t_events[0][0])
    turn_x, turn_v = sol.y_events[0][0]
    initial_electronic = sector_energies(0.0, BOND, 1)[state]

    def potential_change(x):
        return sector_energies(float(x), BOND, 1)[state]-initial_electronic + stiffness*x*x/2

    # An independent turning length uses eigenvalues only and the initial energy.
    root = brentq(potential_change, -0.125, -1e-5, xtol=5e-14)
    times = np.linspace(0, turn_time, 257)
    xs, vs = sol.sol(times)
    kinetic = mass*vs**2/2
    drift = np.array([potential_change(x) for x in xs]) + kinetic
    if shared_times[-1] >= turn_time:
        raise ValueError("Common trajectory grid extends beyond the first turn")
    samples = []
    for t in [*shared_times, turn_time]:
        x, v = (float(z) for z in sol.sol(t))
        de = float(sector_energies(x,BOND,1)[state] - initial_electronic)
        samples.append([float(t), 1+x, x, v, de, stiffness*x*x/2, mass*v*v/2])
    return dict(first_turn=dict(time=turn_time,length=float(1+turn_x),displacement=float(turn_x),
                                velocity=float(turn_v),independent_turn_displacement=float(root),
                                acceleration=float((electronic_force(turn_x,state)-stiffness*turn_x)/mass)),
                max_abs_energy_drift=float(np.max(abs(drift))),
                max_sampled_kinetic=float(max(kinetic)),
                strictly_compressing_before_turn=bool(np.all(vs[1:-1]<0)),
                samples=samples)
