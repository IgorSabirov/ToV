import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import scipy
from trajectory import diagnose, integrate

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def run():
    plan = json.loads((HERE/"forecast.json").read_text())
    source = (ROOT/plan["input_path"]).read_bytes()
    parent = json.loads(source)["cases"]["marked"]["states"]
    k, m = plan["stiffness"], plan["mass"]
    early = plan["early_times"]
    common = np.unique(np.r_[0.0, early, np.arange(1,18)/128])
    contrasts = {}
    refinement = {}
    traces = {}
    solutions = {}
    for state in ("A", "B", "C"):
        coarse, fine = [integrate(state, k, m, h) for h in plan["max_steps"]]
        traces[state] = diagnose(state, fine, k, m, common)
        solutions[state] = fine.sol
        refinement[state] = dict(max_displacement_change=float(np.max(abs(coarse.sol(common)[0]-fine.sol(common)[0]))),
                                 turn_time_change=abs(float(fine.t_events[0][0]-coarse.t_events[0][0])))
    a, b, c = (solutions[s] for s in "ABC")
    target = plan["contrast_acceleration"]
    early_rows = []
    for t in early:
        diff = float(c(t)[0]-a(t)[0])
        estimate = 2*diff/t**2
        early_rows.append(dict(time=t,C_minus_A=diff,quadratic_prediction=target*t*t/2,
                               acceleration_from_length=estimate,abs_error=abs(estimate-target)))
    errors = [row["abs_error"] for row in early_rows]
    contrasts["max_A_B_common_displacement"] = float(np.max(abs(b(common)[0]-a(common)[0])))
    contrasts["C_minus_A_at_common_last_time"] = float(c(common[-1])[0]-a(common[-1])[0])
    contrasts["C_minus_A_turn_length"] = traces["C"]["first_turn"]["length"]-traces["A"]["first_turn"]["length"]
    tol = plan["criteria"]
    checks = {
        "parent_hash_and_forecast": hashlib.sha256(source).hexdigest()==plan["input_sha256"]
            and abs((parent["C"]["forecast"]-parent["A"]["forecast"])/m-target)<1e-14,
        "early_C_longer_at_all_three_times": all(row["C_minus_A"]>0 for row in early_rows),
        "early_scaled_length_converges": errors[-1]<tol["smallest_time_error"]
            and all(errors[i]/errors[i+1]>3.5 for i in (0,1)),
        "A_B_common_trajectory": contrasts["max_A_B_common_displacement"]<tol["A_B_length"],
        "C_longer_to_first_turn_on_sample_grid": bool(np.all(c(common[1:])[0]>a(common[1:])[0]))
            and contrasts["C_minus_A_turn_length"]>0,
        "first_compression_and_reversal": all(r["strictly_compressing_before_turn"]
            and -0.125<r["first_turn"]["displacement"]<0 and r["first_turn"]["acceleration"]>0
            and abs(r["first_turn"]["velocity"])<1e-10 for r in traces.values()),
        "turn_agrees_with_energy_only_root": all(abs(r["first_turn"]["displacement"]-r["first_turn"]["independent_turn_displacement"])<tol["turn_length"] for r in traces.values()),
        "energy_along_each_path": all(r["max_abs_energy_drift"]<tol["energy_drift"] for r in traces.values()),
        "step_halving": all(r["max_displacement_change"]<tol["step_length"] and r["turn_time_change"]<tol["step_time"] for r in refinement.values()),
    }
    return dict(assertions=checks,early=early_rows,contrasts=contrasts,refinement=refinement,
                sample_columns=["time","length","displacement","velocity","electronic_energy_change","spring_energy","kinetic_energy"],
                trajectories=traces,dependencies=dict(numpy=np.__version__,scipy=scipy.__version__))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=["fast","deep"],required=True)
    parser.parse_args()
    result=run()
    print(json.dumps(result,indent=2,allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
