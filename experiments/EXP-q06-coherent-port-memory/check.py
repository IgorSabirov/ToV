"""Read the register and interference on the complete matter-memory Hilbert space."""
import argparse
import cmath
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import prepare
import register
import native as prior

HERE=Path(__file__).resolve().parent
TOL=1e-11


def meter_read(length,steps,ket,phases,erase_last):
    g,p,q=phases
    ref={(sites,0):z for sites,z in ket.items()}
    out={}
    for sites,z in ket.items():
        target,events=register.trajectory(length,sites,steps,erase_last)
        assert target not in out
        for now,later,at0,rest in events:
            z *= cmath.exp(1j*math.pi*(now/8+later/6))*p**at0*q**rest
        out[target]=z
    return prior.readout(ref,out,g)


def purities(length,offset):
    # Equal coherent superposition of two singleton basis inputs. Distinct
    # material kets remain orthogonal; the Gram matrix of the memory states
    # gives the off-diagonal material elements exactly.
    traces=[]
    for i in (0,offset):
        rows=[]
        register.block(register.named(length,1<<i),trace=rows)
        traces.append(rows)
    data={}
    for x,y in zip(*traces):
        assert x["material"]!=y["material"]
        overlap=int(x["memory"]==y["memory"])
        data[x["stage"]]=(1+overlap**2)/2
    return data


def experiment():
    frozen=HERE/"forecasts.jsonl"
    rows=[json.loads(s) for s in frozen.read_text().splitlines()]
    assert rows==list(prepare.forecasts())
    forecasts={(r["prep"],r["case"]):r for r in rows}
    buffer=io.StringIO(newline="")
    writer=csv.writer(buffer,lineterminator="\n")
    writer.writerow(["prep","case","clean_P0","clean_Ppi2","uncleared_P0","uncleared_Ppi2","fock_P0","fock_Ppi2"])
    summary={};samples={}; peak=dict(controls=0.,clean=0.,fock=0.,uncleared_visibility=0.)
    for label,(length,d,steps,instant,delayed,exchange) in prepare.PREPS.items():
        pair=1|(1<<d)
        ket={pair:1}
        _,events=register.trajectory(length,pair,steps,True)
        h0,h1=(sum(column) for column in list(zip(*events))[:2])
        assert (h0,h1)==(instant,delayed)
        end,dirty=register.trajectory(length,pair,steps,False)[0]
        assert end==pair and dirty.bit_count()==2
        c={"vac":{0:1}}
        if exchange:
            z=math.sqrt(0.5)
            c.update(X={1:z,1<<d:z},Y={1:z,1<<d:1j*z})
        else:
            c.update(first={1:1},second={1<<d:1})
        inferred=[]
        for case,phases in prepare.meter.cases():
            pre=forecasts[label,case]
            for k,single in c.items():
                observed=meter_read(length,steps,single,phases,True)
                peak["controls"]=max(peak["controls"],*(abs(a-b) for a,b in zip(observed,pre["controls"][k])))
            clean=meter_read(length,steps,ket,phases,True)
            dirty_read=meter_read(length,steps,ket,phases,False)
            fock=prior.native_read(length,d,steps,phases,0)["fock"]
            writer.writerow([label,case,*(f"{p:.13f}" for p in (*clean,*dirty_read,*fock))])
            amp=prepare.meter.amplitude(clean)
            inferred.append(amp/complex(*pre["baseline"]))
            peak["clean"]=max(peak["clean"],abs(amp-complex(*pre["clean"])))
            peak["fock"]=max(peak["fock"],abs(prepare.meter.amplitude(fock)-complex(*pre["fock"])))
            peak["uncleared_visibility"]=max(peak["uncleared_visibility"],abs(prepare.meter.amplitude(dirty_read)))
            if case=="off_grid":
                samples[label]=dict(clean=clean,uncleared=dirty_read,fock=fock,forecast=pre)
        summary[label]=dict(instant=h0,delayed=h1,eta_clean=prepare.meter.encode(sum(inferred)/len(inferred)),
                            eta_fock=-1 if exchange else 1,
                            last_write_retained_names=[j for j in range(length) if dirty>>j&1])
    traces=[]
    register.block(register.named(6,1|1<<3),trace=traces)
    pur=purities(6,3)
    sizes={n:register.verify_permutation(n) for n in (4,6,8)}
    straight={n:register.native_straight(n) for n in (4,6,8)}
    raw=buffer.getvalue()
    packet=dict(producer="Q-06",recipient="Q10",interface="IF-Q06-Q10-FOCK",
                settings=len(rows),summary=summary,off_grid=samples,max_errors=peak,
                C6_first_block_named_trace=traces,C6_single_superposition_material_purity=pur,
                full_basis_block_checks=sizes,uncorrected_b2_endpoint=straight,
                forecast_sha256=hashlib.sha256(frozen.read_bytes()).hexdigest(),
                readings_sha256=hashlib.sha256(raw.encode()).hexdigest(),
                scope="Added controlled gates; quiet a1 matter and a single logical bit per site in the second channel. Shared coherent reference and sector-independent phase plates.",
                physical_memory_readout=None,native_phase_mechanism=None)
    checks=dict(complete=len(forecasts)==455,readouts=max(peak.values())<TOL,
                coherent_unwrite=list(pur.values())==[1,.5,.5,.5,.5,1,1],
                full_basis=sum(x["dimension"] for x in sizes.values())==69888,
                native_unturned_shift=all(out==[(j+1)%n for j in range(n)] for n,out in straight.items()))
    return dict(outputs={"q06_coherent_port_memory":packet},assertions=checks),raw


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","deep"),default="deep")
    p.add_argument("--raw",action="store_true")
    args=p.parse_args()
    report,raw=experiment()
    print(raw if args.raw else json.dumps(report,indent=2),end="" if args.raw else "\n")
    raise SystemExit(0 if all(report["assertions"].values()) else 1)
