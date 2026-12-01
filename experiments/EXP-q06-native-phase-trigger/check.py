"""Reconstruct the connected response from the raw two-quadrature readings."""
import argparse
import csv
import hashlib
import io
import json
import math
import sys
from pathlib import Path

import trigger as model

sys.path.insert(0, str(model.EXPS / "EXP-q06-calibrated-exchange"))
import calibrate as meter

HERE = Path(__file__).resolve().parent
RULES = ("edge", "first", "occupied")
PREPS = ("00", "10", "01", "11")
TOL = 1e-11


def checksum(raw):
    return hashlib.sha256(raw).hexdigest()


def at(geometry, kets, n, phases, index):
    """Only this readout selects an observation time."""
    g,p,q = phases
    amps, readings = [], {}
    for prep in PREPS:
        reference, probe, factors = geometry[prep][n-1]
        x,y = kets[prep]
        offset = g*p**x*q**y
        probabilities = model.echo.interfere(reference,probe,offset*factors[index])
        readings[prep] = probabilities
        amps.append(meter.amplitude(probabilities))
    denominator = amps[1]*amps[2]
    if abs(denominator)<1e-10:
        raise ValueError("Unresolved connected amplitude")
    return readings,amps[3]*amps[0]/denominator


def ring_run(length, template, horizon, worst):
    kets = {s:tuple(map(int,s)) for s in PREPS}
    initial = {s:model.seed(length,*xy) for s,xy in kets.items()}
    logs = {s:model.event_log(r,horizon) for s,r in initial.items()}
    times = template["read_steps"]
    assert template["sites"]==[0,length//2]
    for label, key in (("first_94","edge"),("first_overlap","first")):
        first = [next(iter(logs[s][key]),None) for s in PREPS]
        assert first==template[label]

    # Identical step functions in all angle and preparation controls.
    tracks = {angle:{s:model.track(r,horizon,theta) for s,r in initial.items()}
              for angle,theta in (("plus",math.pi/2),("minus",-math.pi/2),("off",0.))}
    for s,r in initial.items():
        alternate = model.track(model.symmetric_input(r),horizon,math.pi/2)
        for ordinary,transformed in zip(tracks["plus"][s],alternate):
            old,_,values = ordinary
            other,_,permuted = transformed
            assert model.add.equal(tuple((model.rename(u,length),w) for u,w in old),other)
            assert max(abs(a-b) for a,b in zip(values,permuted))<TOL

    files, summaries = {}, {}
    for ti,t in enumerate(times):
        stream = io.StringIO(newline="")
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(["angle","case","prep",*(rule+suffix for rule in RULES for suffix in ("_P0","_Ppi2"))])
        modes = {}
        for angle,theta in (("plus",math.pi/2),("minus",-math.pi/2),("off",0.)):
            ratios = {rule:[] for rule in RULES}
            unit,extra = {},{}
            for case,phases in meter.cases():
                if angle!="plus" and case!="q00":
                    continue
                data = {}
                for i,rule in enumerate(RULES):
                    reading,k = at(tracks[angle],kets,t,phases,i)
                    data[rule] = reading
                    ratios[rule].append(k)
                    counts = [sum(j<=t for j in logs[s][rule]) for s in PREPS]
                    delta = counts[3]+counts[0]-counts[1]-counts[2]
                    for s,m in zip(PREPS,counts):
                        x,y = kets[s]
                        g,p,q = phases
                        target = g*p**x*q**y*complex(math.cos(theta*m),math.sin(theta*m))
                        worst["individual"] = max(worst["individual"],abs(meter.amplitude(reading[s])-target))
                    target_k = complex(math.cos(theta*delta),math.sin(theta*delta))
                    worst["event_count"] = max(worst["event_count"],abs(k-target_k))
                    if angle=="plus" and rule in ("edge","first"):
                        frozen = template["K_94" if rule=="edge" else "K_first_overlap"][ti]
                        worst["frozen_K"] = max(worst["frozen_K"],abs(k-complex(*frozen)))
                    if case=="q00" and angle=="plus":
                        unit[rule]={s:[round(z,14) for z in reading[s]] for s in PREPS}
                    if case=="off_grid" and t==times[-1]:
                        extra[rule]={s:[round(z,14) for z in reading[s]] for s in PREPS}
                for s in PREPS:
                    writer.writerow([angle,case,s,*(f"{v:.13f}" for rule in RULES for v in data[rule][s])])
            modes[angle]=dict(K={rule:meter.encode(sum(v)/len(v)) for rule,v in ratios.items()},
                              phase_settings=len(ratios["edge"]))
            if unit:
                modes[angle]["unit"]=unit
            if extra:
                modes[angle]["off_grid"]=extra
        summaries[str(t)] = modes
        files[f"C{length}-F{t}.csv"] = stream.getvalue()
    return dict(events=logs, readouts=summaries),files


def run():
    frozen_file=HERE/"forecast.json"
    spec=json.loads(frozen_file.read_text())
    assert list(PREPS)==spec["input_order"] and spec["main_angle"]=="pi/2"
    worst=dict(individual=0.,event_count=0.,frozen_K=0.)
    results,files={},{}
    for n in (6,8):
        label=f"C{n}"
        result,raw=ring_run(n,spec[label],spec["steps_to_follow"],worst)
        results[label]=result
        files.update(raw)
    checks=dict(forecast=max(worst.values())<TOL, seven_observations=len(files)==7,
                complete_ledger=all(len(r.splitlines())==269 for r in files.values()))
    for n,t in ((6,11),(8,22)):
        unit=results[f"C{n}"]["readouts"][str(t)]["plus"]["unit"]
        assert unit["edge"]["00"]==spec["vacuum_at_distinguishing_readout_unit_plates"]["edge_94"]
        assert unit["first"]["00"]==spec["vacuum_at_distinguishing_readout_unit_plates"]["first_overlap"]
    packet=dict(producer="Q-06",recipient="Q10",interface="IF-Q06-Q10-FOCK",prep_order=list(PREPS),
                main_angle="pi/2",scope="Named R130, one a2 and b2, initial distinct sites, two preloaded forward arms. Phase couplings are specified model choices.",
                model_results=results,steps_audited=spec["steps_to_follow"],max_errors=worst,
                probability_count=sum((len(r.splitlines())-1)*6 for r in files.values()),
                forecast_sha256=checksum(frozen_file.read_bytes()),
                csv_sha256={k:checksum(v.encode()) for k,v in files.items()},
                physical_phase_coupling=None,physical_probabilities=None)
    return dict(outputs={"q06_native_phase_trigger":packet},assertions=checks),files


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),default="deep")
    parser.add_argument("--raw-dir",type=Path)
    args=parser.parse_args()
    report,files=run()
    if args.raw_dir:
        args.raw_dir.mkdir(parents=True,exist_ok=True)
        for name,raw in files.items():
            (args.raw_dir/name).write_text(raw)
    print(json.dumps(report,indent=2))
    raise SystemExit(0 if all(report["assertions"].values()) else 1)
