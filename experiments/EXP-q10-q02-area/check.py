"""Compare a frozen forecast and passive geometric readout; preserve all four ray marks."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import json
from math import cos, sin
from pathlib import Path
import subprocess
import sys
from prediction import forecast

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PACKET = ROOT / "closure/inputs/q02_paired_orientation.json"


def read_detector(events, steps):
    p = subprocess.run([sys.executable, str(HERE/"receiver.py"), "--steps", str(steps)],
        input=json.dumps(events), text=True, capture_output=True, check=True)
    return json.loads(p.stdout)


def polygon(points):
    # Oriented shoelace formula in the measured Euclidean screen coordinates.
    if len(points) != 4:
        raise ValueError("Four corner registrations required")
    return sum(x*v-y*u for (x,y),(u,v) in zip(points, points[1:]+points[:1]))/2


def screen_relabel(points):
    c, s = cos(0.47), sin(0.47)
    return [(2+c*x-s*y, -3+s*x+c*y) for x,y in points]


def trace_chi(case):
    # Exact Gaussian rational scalars, independent of the detector's numeric amplitudes.
    def dot(a,b):
        re, im = map(F,a)
        r, i = map(F,b)
        return re*r-im*i, re*i+im*r
    h,p=case["holonomy"],case["projector"]
    terms=[dot(p[i][j],h[j][i]) for i in range(2) for j in range(2)]
    re,im=map(sum,zip(*terms))
    return 1-re*re-im*im


def run(profile):
    packet=json.loads(PACKET.read_text())
    locked=json.loads((HERE/"prediction.json").read_text())
    chis={key:trace_chi(value) for key,value in packet["cases"].items()}
    events=packet["realizations"]
    steps=32 if profile=="fast" else 64
    coarse=read_detector(events,steps)
    fine=read_detector(events,steps*2)
    expected=forecast(chis)
    tol=locked["area_abs_tolerance"]
    delta_tol=locked["contrast_abs_tolerance"]
    checks=dict(verified_supplier=(packet["producer"],packet["recipient"])==("Q-02","Q10"),
                frozen_forecast=expected==locked,
                q02_chi=all(str(chis[k])==packet["cases"][k]["chi"] for k in chis))
    seen=set()
    areas=defaultdict(dict)
    errors=defaultdict(float)
    for c,f in zip(coarse,fine,strict=True):
        tag=(f["frame"],f["order"],f["case"])
        seen.add(tag)
        assert tag==(c["frame"],c["order"],c["case"])
        signal=f["signals"]
        route=signal["arrivals"]
        assert len(route)==4 and route[0]==route[-1]==packet["base"]
        errors["analyzer_norm"]=max(errors["analyzer_norm"],abs(signal["singlet"]+signal["triplet"]-1))
        for mode,screen in f["screens"].items():
            prediction=locked["cases"][f["case"]][mode]
            measured_source=0.0 if mode=="off" else signal[mode]
            errors["source"]=max(errors["source"],abs(measured_source-float(F(prediction["source"]))))
            for front_back,points in screen.items():
                a=polygon(points)
                errors["area"]=max(errors["area"],abs(a-prediction[front_back]))
                errors["refine"]=max(errors["refine"],abs(a-polygon(c["screens"][mode][front_back])))
                errors["screen_frame"]=max(errors["screen_frame"],abs(a-polygon(screen_relabel(points))))
            areas[(tag[0],tag[1],mode)][tag[2]]=polygon(screen["back"])
    checks["eight_native_endpoints"]=seen=={(f,o,k) for f in ("original","rotated")
                                         for o in ("MS","SM") for k in ("A","B")}
    checks["analyzer_probability"]=errors["source"]<1e-13 and errors["analyzer_norm"]<1e-13
    checks["area_and_step_halving"]=max(errors["area"],errors["refine"])<tol
    checks["rigid_screen_frame"]=errors["screen_frame"]<1e-13
    rows=[]
    for (frame,order,mode),readings in sorted(areas.items()):
        delta=readings["B"]-readings["A"]
        goal=locked["contrast_B_minus_A"][mode]
        errors["contrast"]=max(errors["contrast"],abs(delta-goal))
        rows.append(dict(frame=frame,order=order,channel=mode,areas=readings,delta=delta))
    checks["signed_contrasts"]=errors["contrast"]<delta_tol
    # Exercise the same receiver with A's physical endpoints in the B-labelled slot.
    a=next(e for e in events if (e["case"],e["order"],e["frame"])==("A","MS","original"))
    swapped=read_detector([a,dict(a,case="B")],steps*2)
    swapped_delta=polygon(swapped[1]["screens"]["singlet"]["back"])-polygon(swapped[0]["screens"]["singlet"]["back"])
    checks["duplicate_A_fails_frozen_contrast"]=abs(swapped_delta-locked["contrast_B_minus_A"]["singlet"])>delta_tol
    return dict(assertions=checks,chi={k:str(c) for k,c in chis.items()},steps=[steps,2*steps],
        max_errors=dict(errors),contrast_rows=rows,duplicate_A_delta=swapped_delta,ray_logs=fine,
        experimental_observed_area=None, native_R133_area=None)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast","deep"),required=True)
    args=parser.parse_args()
    result=run(args.profile)
    print(json.dumps(result,ensure_ascii=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
