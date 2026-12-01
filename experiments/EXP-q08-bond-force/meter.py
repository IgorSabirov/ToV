"""Position of a model spring on an adiabatic electronic energy surface."""
from functools import lru_cache
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal


@lru_cache(maxsize=4096)
def sector_energies(x, bond, slope):
    # Construct the chain independently of the archived electronic eigenvectors.
    bonds = np.tile([1.0, 0.5], 32)
    bonds[32:] = np.tile([0.5, 1.0], 16)
    bonds[bond] *= 1.0 - slope * x
    levels = eigvalsh_tridiagonal(np.zeros(65), -bonds, lapack_driver="sterf")
    sea = levels[:32].sum()
    return {"A": sea, "B": sea + levels[32], "C": sea - levels[31] + levels[33]}


def balance(potential, stiffness):
    """Find a stable spring position using potential samples only, starting on the full travel."""
    half_travel = 0.125
    center = 0.0
    spacing = half_travel / 8
    # The first scan covers the whole operating interval. Each subsequent scan covers
    # the two former mesh intervals surrounding the selected point.
    radius = 8
    while True:
        positions = center + np.arange(-radius, radius+1) * spacing
        values = np.array([potential(x) + stiffness*x*x/2 for x in positions])
        lowest = int(np.argmin(values))
        if lowest == 0 or lowest == len(values)-1:
            raise ValueError("Minimum outside the interior of the search bracket")
        center = positions[lowest]
        if spacing <= 2**-14:
            break
        spacing /= 4
        radius = 4
    left, middle, right = values[lowest-1:lowest+2]
    second = left - 2*middle + right
    if second <= 0:
        raise ValueError("Indeterminate restoring curvature")
    shift = spacing*(left-right)/(2*second)
    if abs(shift) > spacing:
        raise ValueError("Interpolated position outside final bracket")
    x = float(center + shift)
    return dict(stiffness=stiffness, displacement=x, spring_readout=stiffness*x,
                total_curvature=float(second/spacing**2))


def measure(state, bond, slope, stiffnesses):
    def potential(x):
        return sector_energies(x, bond, slope)[state]
    readings = [balance(potential, k) for k in stiffnesses]
    fine = 2*readings[-1]["spring_readout"] - readings[-2]["spring_readout"]
    coarse = 2*readings[-2]["spring_readout"] - readings[-3]["spring_readout"]
    return dict(readings=readings, force_at_reference=fine, previous_extrapolation=coarse)
