"""Run declared preparations and test them against profiles, independent energies and controls."""
import argparse
import json
import numpy as np
import scipy
from model import wall_experiment, paired_walls
from hubbard import ground_spin


def r150():
    # The archived synthetic cylinder is separable. Only the five-layer factor is needed here.
    shift = np.diag(np.ones(4), -1)
    results = []
    for mu in (1/49, 0):
        layer = mu*np.diag([3, -2, 0, 2, -3]) + 0.2j*(shift-shift.T)
        values, vectors = np.linalg.eigh(layer)
        results.append((abs(vectors[:, np.argmin(abs(values))])**2).tolist())
    return results


def run():
    tol = 1e-10
    chain = [wall_experiment(n, p) for n in (33, 65, 129)
             for p in ("wall", "uniform", "one_phase")]
    walls = [r for r in chain if r["profile"] == "wall"]
    uniform = [r for r in chain if r["profile"] == "uniform"]
    boundaries = [r for r in chain if r["profile"] == "one_phase"]
    pair = {n: paired_walls(n, (4, 8, 12, 16, 20, 24, 28, 32)) for n in (96, 128)}
    graphs = {
        "path4": ground_spin(4, [(0,1),(1,2),(2,3)]),
        "path3": ground_spin(3, [(0,1),(1,2)]),
        "star4": ground_spin(4, [(0,1),(0,2),(0,3)]),
    }
    layer = r150()
    exact_layer = np.array([5764801,540225,6507601,540225,5764801])/19117653
    checks = {
        "archive_layer_profiles": np.allclose(layer, [exact_layer, [1/3,0,1/3,0,1/3]], rtol=0, atol=tol),
        "one_zero_all_profiles": all(r["zero_count"] == 1 for r in chain),
        "density_matches_null_recurrence": max(r["analytic_density_residual"] for r in chain) < tol,
        "total_excess_relative_half_background": all(abs(r["total_excess_empty"]+0.5) < tol and abs(r["total_excess_filled"]-0.5) < tol for r in chain),
        "wall_localized_and_gapped": all(abs(r["window_weight"] - (13/8)/(5/3 - (2/3)*4.0**(-((r["sites"]-1)//4)))) < tol
                                        and r["gap"] >= 0.5-tol for r in walls),
        "uniform_control": all(abs(r["window_weight"]-5/((r["sites"]+1)/2)) < tol for r in uniform) and uniform[-1]["gap"] < uniform[0]["gap"]/3,
        "dimerized_boundary_control": all(r["window_weight"] < 1e-3 for r in boundaries),
        "occupation_preserves_all_bond_energies_and_currents": all(max(r["occupancy_max_bond_energy_change"],abs(r["occupancy_total_energy_change"]),r["max_abs_current"]) < tol for r in chain),
        "promotion_changes_energy_at_fixed_density": all(r["promotion_max_density_change"] < tol and r["promotion_energy_change"] > 1-tol and r["promotion_max_bond_energy_change"] > 1e-3 and r["promotion_spectral_residual"] < tol for r in walls),
        "finite_pair_large_separation_slope": all(abs((rows[-1]["electronic"]-rows[-3]["electronic"])/8) < 1e-4 for rows in pair.values()),
        "domain_bias_cost": all(abs(r["biased"]-r["electronic"]-r["length"]/4) < tol for rows in pair.values() for r in rows),
        "hubbard_ground_multiplets": [g["ground_twice_sz"] for g in graphs.values()] == [[0], [-1,1], [-2,0,2]],
    }
    return dict(assertions=checks, chain=chain, r150_layer_probabilities=layer, pair=pair, hubbard=graphs,
                dependencies=dict(numpy=np.__version__, scipy=scipy.__version__))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=["fast", "deep"], required=True)
    parser.parse_args()  # Both profiles cover the entire, small deterministic family.
    result = run()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
