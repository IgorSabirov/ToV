"""Static, spinless SSH preparation. Energies are in units of the strong hopping."""
import numpy as np
from scipy.linalg import eigh_tridiagonal


def hopping(sites, profile):
    bonds = np.arange(sites - 1)
    strong = bonds % 2 == 0
    if profile == "wall":
        strong ^= bonds >= sites // 2
    if profile == "uniform":
        return np.ones(sites - 1)
    return np.where(strong, 1.0, 0.5)


def occupations(occupied, bonds):
    density = np.sum(abs(occupied) ** 2, axis=1)
    coherence = np.sum(occupied[:-1].conj() * occupied[1:], axis=1)
    return density, -2 * bonds * coherence.real, 2 * bonds * coherence.imag


def wall_experiment(sites, profile):
    mid = sites // 2
    bonds = hopping(sites, profile)
    values, vectors = eigh_tridiagonal(np.zeros(sites), -bonds, lapack_driver="stev")
    sea = vectors[:, :mid]
    states = {
        "empty": sea,
        "filled": vectors[:, :mid+1],
        "promoted": np.column_stack((sea[:, :-1], vectors[:, mid+1])),
    }
    measured = {name: occupations(occupied, bonds) for name, occupied in states.items()}
    zero = vectors[:, mid] ** 2
    # Exact null recurrence, independently of the diagonalization and sea projector.
    amplitudes = np.zeros(sites)
    amplitudes[0] = 1
    for site in range(0, sites-2, 2):
        amplitudes[site+2] = -amplitudes[site] * bonds[site] / bonds[site+1]
    exact = amplitudes**2 / (amplitudes @ amplitudes)
    window = slice(mid-4, mid+5)
    d0, b0, j0 = measured["empty"]
    d1, b1, j1 = measured["filled"]
    dp, bp, jp = measured["promoted"]
    pair_gap = values[mid+1] - values[mid-1]
    output = {
        "sites": sites, "profile": profile, "center_index": mid,
        "zero_count": int(np.sum(abs(values) < 1e-10)),
        "gap": float(np.min(abs(np.delete(values, mid)))),
        "center_weight": float(zero[mid]), "window_weight": float(zero[window].sum()),
        "window_excess_empty": float((d0[window]-0.5).sum()),
        "window_excess_filled": float((d1[window]-0.5).sum()),
        "total_excess_empty": float((d0-0.5).sum()),
        "total_excess_filled": float((d1-0.5).sum()),
        "occupancy_max_bond_energy_change": float(np.max(abs(b1-b0))),
        "occupancy_total_energy_change": float((b1-b0).sum()),
        "max_abs_current": float(np.max(abs(np.array([j0, j1, jp])))),
        "promotion_max_density_change": float(np.max(abs(dp-d0))),
        "promotion_energy_change": float((bp-b0).sum()),
        "promotion_max_bond_energy_change": float(np.max(abs(bp-b0))),
        "promotion_spectral_residual": float(abs((bp-b0).sum()-pair_gap)),
        "analytic_density_residual": float(max(np.max(abs(d0-0.5+exact/2)),
                                               np.max(abs(d1-0.5-exact/2)), np.max(abs(zero-exact)))),
    }
    if sites == 65 and profile == "wall":
        output["profiles_by_state"] = {
            name: dict(excess_per_site=(density-0.5).tolist(),
                       energy_per_bond=energy.tolist(), current_per_bond=current.tolist())
            for name, (density, energy, current) in measured.items()
        }
    return output


def paired_walls(sites, lengths):
    """Flip the dimerization on d consecutive bonds of a periodic, even chain."""
    j = np.arange(sites)
    signs = 1 - 2*(j % 2)
    def energy(length):
        bonds = 0.75 + 0.25*signs*np.where(j < length, -1, 1)
        h = np.zeros((sites, sites))
        h[j, (j+1) % sites] = -bonds
        h[(j+1) % sites, j] = -bonds
        return np.linalg.eigvalsh(h)[:sites//2].sum()
    baseline = energy(0)
    rows = []
    for length in lengths:
        electronic = float(energy(length)-baseline)
        # External domain bias -h sum(sigma), h=1/8, relative to all sigma=+1.
        domain_signs = np.where(j < length, -1, 1)
        added = float((sites-domain_signs.sum())/8)
        rows.append(dict(length=length, electronic=electronic, biased=electronic+added))
    return rows
