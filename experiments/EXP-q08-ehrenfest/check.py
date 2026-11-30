import argparse
import hashlib
import json
import os
from pathlib import Path
# Fixed small matrix products reproduce faster with a single BLAS thread on CI.
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
import scipy
from ehrenfest import simulate
from density import crosscheck

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]


def run():
    plan=json.loads((HERE/"forecast.json").read_text())
    source=(ROOT/plan["input_path"]).read_bytes()
    parent=json.loads(source)
    base=parent["observables"]["trajectories"]["C"]["first_turn"]
    primary={}
    step_errors={}
    metrics=("length","time","outside_number")
    for state in ("A","B","C"):
        coarse,fine=[simulate(state,h) for h in plan["steps"]]
        primary[state]=fine
        step_errors[state]={k:abs(fine["first_turn"][k]-coarse["first_turn"][k]) for k in metrics}
    alt=crosscheck()
    c=primary["C"]["first_turn"]
    density_errors={k:abs(alt[k]-c[k]) for k in metrics}
    delta=dict(length=c["length"]-base["length"],time=c["time"]-base["time"],
               outside_number=c["outside_number"])
    # Use the accuracy demonstrated by the two representations and by both releases.
    parent_errors=parent["verification"]["step_halving"]["C"]
    base_error=dict(length=max(parent_errors["max_displacement_change"],abs(base["displacement"]-base["independent_turn_displacement"])),
                    time=parent_errors["turn_time_change"],outside_number=0.)
    threshold={k:max(plan["resolution_floor"][k],
                     10*max(step_errors["C"][k],density_errors[k],base_error[k])) for k in metrics}
    rows={s:primary[s]["samples"] for s in primary}
    common=max(abs(a["displacement"]-b["displacement"]) for a,b in zip(rows["A"],rows["B"],strict=True))
    lengths=[a["time"] for a in rows["A"]]
    if any(lengths!=[a["time"] for a in v] for v in rows.values()):
        raise ValueError("Mismatched observation times")
    early=[]
    for t in [1/256,1/512,1/1024]:
        i=lengths.index(t)
        diff=rows["C"][i]["displacement"]-rows["A"][i]["displacement"]
        early.append(dict(time=t,C_minus_A=diff,scaled=2*diff/t**2))
    initial=rows["C"][0]["electronic_force"]-rows["A"][0]["electronic_force"]
    expected=plan["initial_acceleration_contrast"]
    checks={
        "locked_parent": hashlib.sha256(source).hexdigest()==plan["input_sha256"],
        "initial_acceleration": abs(initial-expected)<1e-11,
        "early_contrast": all(r["C_minus_A"]>0 for r in early) and abs(early[-1]["scaled"]-expected)<5e-7,
        "A_B_same_motion": common<1e-10 and all(abs(primary["A"]["first_turn"][k]-primary["B"]["first_turn"][k])<1e-9 for k in ("length","time")),
        "original_initial_subspaces": all(s["samples"][0]["outside_number"]<1e-12 for s in primary.values()),
        "first_compression": all(s["first_turn"]["acceleration"]>0 and abs(s["first_turn"]["velocity"])<1e-10
                                  and s["first_turn"]["length"]<1 and all(v["velocity"]<0 for v in s["samples"][1:]) for s in primary.values()),
        "energy_and_particle_number": all(max(s["diagnostics"].values())<1e-9 for s in primary.values()),
        "step_halving": all(max(err.values())<1e-8 for err in step_errors.values()),
        "independent_density_matrix": max(density_errors.values())<1e-8
            and max(alt["projector_error"],alt["hermiticity_error"],max(abs(np.asarray(c["occupations"])-alt["occupations"])))<1e-9,
    }
    return dict(assertions={k: bool(v) for k,v in checks.items()},initial_C_minus_A=initial,early=early,max_A_B_common_length_difference=common,
                adiabatic_C=base,C_minus_adiabatic=delta,resolution_thresholds=threshold,
                resolved={k:bool(abs(delta[k])>threshold[k]) for k in metrics},
                C_minus_A_min_length=c["length"]-primary["A"]["first_turn"]["length"],
                trajectories=primary,step_halving=step_errors,density_C=alt,density_discrepancy=density_errors,
                dependencies=dict(numpy=np.__version__,scipy=scipy.__version__))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=["fast","deep"],required=True)
    parser.parse_args()
    result=run()
    print(json.dumps(result,indent=2,allow_nan=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
