"""Continue raw histories across two native F steps; run matrices only after admission."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
import runpy

from second_geometry import FIRST, g, inspect, same

first = runpy.run_path(str(FIRST / "check.py"))
model = first["previous"]
Matter, Output = first["Matter"], first["Output"]
mul, adj, data = first["mul"], first["adj"], first["data"]
identity,e1,zero = first["identity"],first["e1"],first["zero"]
read, field_step = first["read"],first["field_step"]
changed = first["changed"]
x,y,z,h,w = (model[k] for k in ("x","y","z","h","contact_b"))
archive = FIRST.parents[1] / "results/RUN-20261130-7c6f1336a05f/stdout.txt"


def gap_squared(p, q):
    return sum((a-b).norm2() for r,s in zip(p,q) for a,b in zip(r,s)) / 2


def root_string(n):
    num, den = isqrt(n.numerator),isqrt(n.denominator)
    if num*num==n.numerator and den*den==n.denominator:
        return str(Fraction(num,den))
    return f"sqrt({n})"


def operator_stats(mat):
    return {"U":data(mat.u),"psi":data(mat.psi),"W":data(mat.w)}


def field_rows(graph, output):
    return [[name,data(output.fields[name])] for name,_ in graph]


def encode_coarse_field(coarse, local, standard):
    fields = dict(coarse.fields)
    outgoing = fields.pop(coarse.mark)
    if local.incoming is not None:
        incoming = fields.pop(local.incoming)
        fields[local.first] = incoming
    fields.update({local.middle:standard,local.mark:mul(adj(standard),outgoing)})
    return Output(fields,local.mark,coarse.matter.moved(adj(standard)))


def covariance(physical_bridge, actual, fine_probe_at_H, logical_probe, logical, p, amp):
    # Read the same physical result independently in three changed endpoint frames.
    k_m,k_n,k_port = z,y,h
    bridge = changed(k_m,physical_bridge,k_n)
    right = Matter(mul(k_n,actual.matter.u),mul(k_n,actual.matter.psi),changed(k_n,actual.matter.w,k_port))
    shifted = right.moved(bridge)
    probe = mul(bridge,mul(k_n,fine_probe_at_H))
    shifted_p, shifted_amp = read(shifted,probe,mul(k_port,e1))
    return (probe==mul(k_m,logical_probe) and shifted_p==changed(k_m,p,k_m) and shifted_amp==amp
            and shifted.u==mul(k_m,logical.u) and shifted.w==changed(k_m,logical.w,k_port))


def defect_readings(logical, actual_raw, probe):
    pc, mc = read(logical,probe,e1)
    variants = {"omit_second_bridge":actual_raw,"central_sign":logical.moved(model["minus_identity"])}
    result = {}
    for name, state in variants.items():
        p,m = read(state,probe,e1)
        n2=gap_squared(pc,p)
        result[name]={"gap_squared":str(n2),"gap":root_string(n2),"m":m.data()}
    ok = (result["omit_second_bridge"]["gap_squared"]!="0" and result["omit_second_bridge"]["m"]!=mc.data()
          and result["central_sign"]["gap_squared"]=="0" and result["central_sign"]["m"]==(zero-mc).data())
    return ok,result


def compare(bundle, primary, first_log):
    co1,fi1,target1,co2,fi2,local,pair_rows,proposed_mid = bundle
    # These are the original preparation and first native steps of #33. No encoding is reapplied to fine1.
    original = Matter(identity,e1,w)
    coarse1=field_step(co1,{g.A:x,g.B:y,g.C:z},h,original)
    a=y
    fine1=field_step(fi1,{g.A:x,g.left(g.B):a,g.right(g.B):mul(adj(a),y),g.C:z},h,original.moved(adj(a)))
    checks={}
    if primary:
        prior=first_log["main"]["numerics"]
        checks["primary_first_raw_state_and_fields"] = (
            data(fine1.matter.u)==prior["U_at_right_raw"] and
            json.loads(json.dumps(field_rows(target1.graph,fine1)))==prior["field_actual_raw"])
    coarse2=field_step(co2,coarse1.fields,h,coarse1.matter)
    fine2=field_step(fi2,fine1.fields,h,fine1.matter)
    checks["physical_mark"] = coarse2.mark==co2.mark and fine2.mark==local.mark
    coarse_in=coarse1.fields[target1.previous]  # p → q
    bridge=fine2.fields[local.middle]  # M → N
    expected=encode_coarse_field(coarse2,local,y)
    aligned,frame=first["standardize"](fine2,local,y)
    logical=fine2.matter.moved(bridge)
    # At the first read the probe is in m (the A frame); the second native fusion leaves it on H.
    probe_first=e1
    probe_co=mul(coarse_in,probe_first)
    probe_fi=mul(bridge,probe_first)
    pc,mc=read(coarse2.matter,probe_co,e1)
    pf,mf=read(logical,probe_fi,e1)
    rel=mul(adj(coarse2.matter.u),logical.u)
    n2=gap_squared(pc,pf)
    checks.update({"standardized_all_fields_and_matter":aligned==expected,
                   "both_carried_probes_match":probe_fi==probe_co,
                   "full_maps_match":rel==identity and logical==coarse2.matter,
                   "observables_match":n2==0 and mc==mf,
                   "endpoint_frame_covariance":covariance(bridge,fine2,probe_first,probe_co,logical,pc,mc)})
    summary={"coarse_U":data(coarse2.matter.u),"fine_U":data(logical.u),"relative_U":data(rel),
             "probes":[data(probe_co),data(probe_fi)],"projectors":[data(pc),data(pf)],
             "gap":root_string(n2),"m_coarse":mc.data(),"m_fine":mf.data(),
             "bridge":data(bridge),"final_standard":data(y),
             "fine_right_raw":operator_stats(fine2.matter),"aligned_fine_right":operator_stats(aligned.matter),
             "encoded_coarse_right":operator_stats(expected.matter),"applied_right_frame":data(frame),
             "native_fine_final_fields":field_rows(local.graph,fine2),
             "aligned_fine_final_fields":field_rows(local.graph,aligned),"encoded_coarse_final_fields":field_rows(local.graph,expected)}
    if primary:
        checks["material_defects_detected"],summary["controls"]=defect_readings(logical,fine2.matter,probe_co)
        mid=g.rotate(co2.between,co2.between_mark)
        wrong=(pair_rows[1],pair_rows[0],*mid[1:])
        checks["swapped_mid_rows_rejected"]=not same(g.ref["transport"](wrong,2),fi2.final)
    summary["geometry"]={"coarse_second":first["trace_data"](co2),"fine_second":first["trace_data"](fi2),
                         "encoded_mid":proposed_mid,"encoded_final":local.graph,"reader_M_N":[local.middle,local.mark]}
    return checks,summary


def run():
    first_log=json.loads(archive.read_text())
    checks={}
    rows=[]
    outcomes=Counter()
    old=Counter()
    for context in first_log["contexts"]:
        pair=tuple(context["pair"])
        c=context["spectator"]
        for tag in context["tags_measured"]:
            row,control,bundle=inspect(pair,c,tag)
            outcomes[row["outcome"]]+=1
            old.update({"defined_contexts":int(control["defined"]),"undefined_contexts":int(not control["defined"]),
                        "candidates":control["candidates"],"hits":control["hits"],"names_only_hits":control["names_only_hits"]})
            if bundle is not None:
                primary=(pair,c,tag)==((1,2),12,1)
                material_checks,row["material"]=compare(bundle,primary,first_log)
                for name,ok in material_checks.items():
                    checks[name]=checks.get(name,True) and ok
            rows.append(row)
    keys={(tuple(r["initial_pair"]),r["C"],r["t"]) for r in rows}
    checks["complete_archive_inputs"] = len(keys)==len(rows)==first_log["matter_admitted"]==32
    checks["primary_two_step_case_present"]=any(tuple(r["initial_pair"])==(1,2) and r["C"]==12 and r["material"] is not None for r in rows)
    checks["gated_readout"]=all((r["outcome"]=="admitted")==(r["material"] is not None) for r in rows)
    checks["former_code_baseline_reproduced"] = dict(old)==dict(defined_contexts=30,undefined_contexts=2,candidates=1264,hits=0,names_only_hits=0)
    return {"assertions":checks,"outcomes":dict(outcomes),"former_code":dict(old),"rows":rows,
            "format":"Matrix entries are exact [real,imaginary] fraction strings. Coarse and fine maps start at the original B."}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","deep"),default="fast")
    p.parse_args()
    result=run()
    print(json.dumps(result,ensure_ascii=False))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
