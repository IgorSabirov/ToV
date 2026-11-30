"""Compare measured connected amplitudes with the frozen t=9 and t=10 predictions."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys

import apparatus as dev

sys.path.insert(0, str(dev.EXPS / "EXP-q06-calibrated-exchange"))
import calibrate as meter

HERE = Path(__file__).resolve().parent
PREPS = ((0,0),(1,0),(0,1),(1,1))
TIMES = (9,10)
TOL = 1e-11


def connected(amps):
    den = amps[1]*amps[2]
    if abs(den)<1e-10:
        return None
    return amps[3]*amps[0]/den


def named_trajectory(x,y):
    ring=dev.seed(x,y)
    states=dev.trace(ring,max(TIMES))
    # Compare every named state after relabelling and cyclic rotation of the input.
    perm=(17,6,12,3,24,9)
    def rename(u):
        if u[0]=="atom":
            return ("atom",perm[u[1]])
        return (u[0],*(rename(v) for v in u[1:]))
    renamed=tuple((rename(u),w) for u,w in ring)
    check=dev.trace(renamed[2:]+renamed[:2],max(TIMES))
    for original,other in zip(states,check):
        assert dev.add.equal(tuple((rename(u),w) for u,w in original),other)
    return states


def run():
    frozen_file=HERE/"forecast.json"
    spec=json.loads(frozen_file.read_text())
    paths={f"{x}{y}":named_trajectory(x,y) for x,y in PREPS}
    assert list(paths)==spec["preparation_order"]
    assert spec["main_kick_radians"]=="pi/2"
    ledger=io.StringIO(newline="")
    writer=csv.writer(ledger,lineterminator="\n")
    writer.writerow(["step","case","mode","prep","P0","Ppi2"])
    errors=dict(individual_amplitude=0., connected=0., short_visibility=0.)
    diagnostic={}
    measured={}
    sample={}
    for key,states in paths.items():
        pre=states[9]
        interaction=dev.add.interact(pre,dev.EPS)
        out=dev.add.transport(interaction,2)
        assert dev.add.equal(out,states[10])
        diagnostic[key]=dict(bits_F1_to_F10=[dev.ports(s)["bit"] for s in states[1:]],
                             before_I10=dev.ports(pre),after_I10=dev.ports(interaction),
                             after_Q10=dev.ports(out))
    for t in TIMES:
        target=spec["echo_times"][str(t)]
        cs=[dev.ports(s[t])["bit"] for s in paths.values()]
        delta=cs[3]-cs[1]-cs[2]+cs[0]
        assert cs==target["reporter_bits"] and delta==target["delta"]
        # Construct all arms from the named engine before modelling the detector.
        arms={}
        forward_reversal={}
        for label,states in paths.items():
            trajectory=states[:t+1]
            forward_reversal[label]=dev.reverse_by_forward(trajectory)
            assert forward_reversal[label]
            complete=dev.backtrack(trajectory,t)
            short=dev.backtrack(trajectory,t-1)
            assert dev.add.equal(complete,states[0])
            assert not dev.add.equal(short,states[0])
            arms[label]=(complete,short)
        summaries={}
        for mode,theta in (("echo",math.pi/2),("kick_off",0.),("opposite_kick",-math.pi/2),
                           ("short_inverse",math.pi/2),("common_forward",math.pi/2)):
            ratios=[]
            for case,phases in meter.cases():
                if mode!="echo" and case!="q00":
                    continue
                amps=[]
                raw={}
                for index,((x,y),(label,states)) in enumerate(zip(PREPS,paths.items())):
                    complete,short=arms[label]
                    held=states[t] if mode=="common_forward" else states[0]
                    evolved={"common_forward":states[t],"short_inverse":short}.get(mode,complete)
                    z=dev.plates(states[0],phases)*dev.phases_at_sites(states[t],theta)
                    probs=dev.interfere(held,evolved,z)
                    amp=meter.amplitude(probs)
                    amps.append(amp)
                    raw[label]=[round(p,14) for p in probs]
                    writer.writerow([t,case,mode,label,*(f"{p:.14f}" for p in probs)])
                    if mode=="short_inverse":
                        errors["short_visibility"]=max(errors["short_visibility"],abs(amp))
                    else:
                        g,p,q=phases
                        # This side of the comparison alone consults the frozen bit.
                        expected=g*p**x*q**y*complex(math.cos(theta),math.sin(theta))**target["reporter_bits"][index]
                        errors["individual_amplitude"]=max(errors["individual_amplitude"],abs(amp-expected))
                k=connected(amps)
                if mode=="short_inverse":
                    assert k is None
                else:
                    assert k is not None
                    if mode in ("kick_off","opposite_kick"):
                        field="kick_off" if mode=="kick_off" else "kick_minus_pi_over_two"
                        expected=complex(*spec["controls"][field][str(t)])
                    else:
                        expected=complex(*target["connected_amplitude"])
                    errors["connected"]=max(errors["connected"],abs(k-expected))
                    ratios.append(k)
                if case in ("q00","off_grid") and mode=="echo":
                    sample[f"{t}_{case}"]=dict(probabilities=raw,K=meter.encode(k))
            summaries[mode]=dict(ratio=meter.encode(sum(ratios)/len(ratios)) if ratios else None,
                                 phase_settings=len(ratios) if ratios else 1)
        measured[str(t)]=dict(bits=cs, delta=delta, modes=summaries,
                              reverse_by_T_Ft_T=forward_reversal)
    raw=ledger.getvalue()
    first_joint_difference=next(t for t in range(1,11) if
        sum(coeff*row["bits_F1_to_F10"][t-1] for coeff,row in zip((1,-1,-1,1),diagnostic.values())))
    packet=dict(producer="Q-06",recipient="Q10",interface="IF-Q06-Q10-FOCK",
                prep_order=list(paths), main_theta="pi/2", echo=measured,
                first_nonzero_delta=first_joint_difference, path_diagnostic=diagnostic,
                examples=sample, max_errors=errors,
                forecast_sha256=hashlib.sha256(frozen_file.read_bytes()).hexdigest(),
                readings_sha256=hashlib.sha256(raw.encode()).hexdigest(),
                scope="Named R130, preloaded reporter, reversible basis permutation, one common gated local phase at a chosen discrete step, ideal coherent reference.",
                physical_phase_coupling=None, native_trigger=None, physical_quadratures=None)
    assertions=dict(raw_rows=len(raw.splitlines())-1==552, predictions=max(errors.values())<TOL,
                    first_connected_bit=first_joint_difference==10,
                    only_remote_singleton_changes=[k for k,d in diagnostic.items() if
                    d["before_I10"]["bit"]!=d["after_Q10"]["bit"]]==["01"])
    return dict(outputs={"q06_native_phase_echo":packet}, assertions=assertions),raw


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),default="deep")
    parser.add_argument("--raw",action="store_true")
    args=parser.parse_args()
    result,raw=run()
    print(raw if args.raw else json.dumps(result,indent=2),end="" if args.raw else "\n")
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
