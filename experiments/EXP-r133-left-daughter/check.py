"""Exact two-history test with explicit daughter occupations and a right-owner control."""
import argparse
from collections import Counter
import json
import runpy

from split_geometry import PREVIOUS, admit, right_trace, g, s, shift_names

old = runpy.run_path(str(PREVIOUS / "check.py"))
first, model = old["first"], old["model"]
Matter, Output, read = old["Matter"],old["Output"],old["read"]
mul, adj, data, identity, e1, zero = (first[k] for k in ("mul","adj","data","identity","e1","zero"))
x,y,z,h,w = (model[k] for k in ("x","y","z","h","contact_b"))
zero2 = ((zero,zero),(zero,zero))
inputs = {(1,2):(1,3,9,11), (8,4):(4,6,14)}


def rotated_fields(graph, fields, changes):
    return {u:first["changed"](changes.get(u,identity),fields[u],changes.get(graph[(i+1)%len(graph)][0],identity))
            for i,(u,_) in enumerate(graph)}


def target_field(co, pred, coarse):
    t_co,t_fi = shift_names(co.between,co.final),shift_names(pred.mid,pred.end)
    target = {t_fi[v]:coarse.fields[t_co[u]] for u,v in pred.external.items()}
    path = pred.path
    prefix_links = (y,) if len(path)==2 else (h,mul(adj(h),y))
    target.update(zip(path[:-1],prefix_links,strict=True))
    left,right = pred.daughters
    h_c = coarse.fields[coarse.mark]
    target[left] = mul(adj(y),h_c)
    target[right] = coarse.fields[t_co[g.right(co.initial_mark)]]
    return Output(target,left,coarse.matter.moved(adj(y)))


def align(fine, graph, pred, h_c):
    left,right = pred.daughters
    bridge = old["path_link"](fine.fields,pred.path)
    kl = mul(adj(y),bridge)
    kr = mul(adj(h_c),mul(bridge,fine.fields[left]))
    fields = rotated_fields(graph,fine.fields,{left:kl,right:kr})
    return Output(fields,left,fine.matter.moved(kl)), (kl,kr)


def populations(state):
    return [str(sum(row[0].norm2() for row in side)) for side in (state[:2],state[2:])]


def occupation(index, source, out, tr, side):
    # Named projectors select orthogonal two-component summands.
    split = (identity + zero2) if side=="left" else (zero2 + adj(h))
    embedded = source.matter.moved(split)
    left,right = g.left(tr.initial_mark),g.right(tr.initial_mark)
    end = shift_names(tr.between,tr.final)
    empty = ((zero,),(zero,))
    post = tuple(row for node in (end[left],end[right])
                 for row in (out.matter.psi if node==out.mark else empty))
    pre_pop, post_pop = populations(embedded.psi), populations(post)
    sel = slice(0,2) if side=="left" else slice(2,4)
    native = Matter(embedded.u[sel],embedded.psi[sel],embedded.w[sel])
    return {"names_I":[index.name(left),index.name(right)],"names_Q":[index.name(end[left]),index.name(end[right])],
            "pair_psi_I":index.matrix(embedded.psi),"pair_W_I":index.matrix(embedded.w),
            "pair_psi_Q":index.matrix(post),"n_I":pre_pop,"n_Q":post_pop,
            "registered_owner":index.name(out.mark),"native_agrees":out.matter==native and post==embedded.psi}


def meter(matter):
    projector,amp=read(matter,e1,e1)
    quadratures=old["quadratures"](matter.w,e1,e1)
    assert quadratures==amp.data()
    return projector,quadratures


def first_states(co1,fi1):
    initial=Matter(identity,e1,w)
    step=first["field_step"]
    coarse=step(co1,{g.A:x,g.B:y,g.C:z},h,initial)
    fine=step(fi1,{g.A:x,g.left(g.B):y,g.right(g.B):mul(adj(y),y),g.C:z},h,initial.moved(adj(y)))
    return coarse,fine


def record_branch(index, co1, fi1, co, fi, pred, side):
    if side=="right":
        co,fi=right_trace(co),right_trace(fi)
    step=first["field_step"]
    coarse=step(co,co1.fields,h,co1.matter,marked_daughter=side)
    fine=step(fi,fi1.fields,h,fi1.matter,marked_daughter=side)
    coarse_pair=occupation(index,co1,coarse,co,side)
    fine_pair=occupation(index,fi1,fine,fi,side)
    coarse_left=shift_names(co.between,co.final)[g.left(co.initial_mark)]
    coarse_path=(coarse_left,) if side=="left" else (coarse_left,coarse.mark)
    path=pred.path if side=="left" else (*pred.path,pred.daughters[1])
    assert coarse_path[-1]==coarse.mark and path[-1]==fine.mark
    bridge=old["path_link"](fine.fields,path)
    lc=coarse.matter.moved(old["path_link"](coarse.fields,coarse_path))
    lf=fine.matter.moved(bridge)
    pc,qc=meter(lc)
    pf,qf=meter(lf)
    pf_native,mf=read(lf,e1,e1)
    assert pf_native==pf and old["covariance"](fine,fi.final,path,lf,e1,pf,mf)
    rel=mul(adj(lc.u),lf.u)
    pops=["1","0"] if side=="left" else ["0","1"]
    equal={"full_maps":rel==identity,"logical_state_and_W":lc==lf,"projectors":pc==pf,"contact":qc==qf,
           "named_occupancy":all(o["n_I"]==o["n_Q"]==pops and o["native_agrees"] for o in (coarse_pair,fine_pair))}
    record={"checks":equal,"coarse_occupations":coarse_pair,"fine_occupations":fine_pair,
            "coarse_path":[index.name(n) for n in coarse_path],"fine_path":[index.name(n) for n in path],
            "coarse_raw":index.state(coarse.matter),"fine_raw":index.state(fine.matter),
            "coarse_logical":index.state(lc),"fine_logical":index.state(lf),"relative_U":index.matrix(rel),
            "coarse_P":index.matrix(pc),"fine_P":index.matrix(pf),"gap":old["gap"](pc,pf),
            "coarse_quadratures":qc,"fine_quadratures":qf}
    if side=="left":
        expected=target_field(co,pred,coarse)
        aligned,ks=align(fine,fi.final,pred,coarse.fields[coarse.mark])
        equal["all_links"]=aligned.fields==expected.fields
        equal["standardized_owner"]=aligned.mark==expected.mark and aligned.matter==expected.matter
        # Independently rotate the two raw daughter frames, then align again using the changed links.
        left,right=pred.daughters
        raw=Output(rotated_fields(fi.final,fine.fields,{left:z,right:h}),left,fine.matter.moved(z))
        rotated,_=align(raw,fi.final,pred,coarse.fields[coarse.mark])
        assert aligned==rotated
        wrong={}
        for label,mat in (("central_sign",lf.moved(model["minus_identity"])),("omit_path",fine.matter)):
            proj,quads=meter(mat)
            wrong[label]={"gap":old["gap"](pf,proj),"quadratures":quads}
        record.update(controls=wrong,bridge=index.matrix(bridge),daughter_frame_changes=[index.matrix(k) for k in ks],
                      coarse_fields=index.fields(co.final,coarse.fields),raw_fields=index.fields(fi.final,fine.fields),
                      aligned_fields=index.fields(pred.end,aligned.fields),target_fields=index.fields(pred.end,expected.fields))
    return record


def run():
    saved=json.loads(old["archive"].read_text())
    rows,selected=[],set()
    index=old["Index"]()
    counts=Counter()
    n_first=0
    for entry in saved["contexts"]:
        pair,c=tuple(entry["pair"]),entry["spectator"]
        for tag in entry["tags_measured"]:
            n_first+=1
            ok,marked,co1,fi1,enc=g.admission(pair,c,tag)
            assert ok and marked
            if s.event(co1.final,co1.mark)[0]!="split":
                continue
            selected.add((pair,c,tag))
            co,fi,pred,reader,failed=admit(co1,fi1,enc,tag)
            row=old["named_row"](index,co,fi,pred,reader,failed)
            row.update(pair=pair,C=c,t=tag,predicted_daughters=[index.name(n) for n in pred.daughters],
                       coarse_daughters_I=[index.name(f(co.initial_mark)) for f in (g.left,g.right)],
                       fine_daughters_I=[index.name(f(fi.initial_mark)) for f in (g.left,g.right)])
            if failed is None:
                coarse1,fine1=first_states(co1,fi1)
                left=record_branch(index,coarse1,fine1,co,fi,pred,"left")
                right=record_branch(index,coarse1,fine1,co,fi,pred,"right")
                comparison={k:left[k]==right[k] for k in ("coarse_P","fine_P","coarse_quadratures",
                                                           "fine_quadratures","coarse_logical","fine_logical")}
                for scale in ("coarse","fine"):
                    a,b=(br[scale+"_occupations"] for br in (left,right))
                    comparison[scale+"_occupations_distinguish"]=a["n_I"]!=b["n_I"] and a["n_Q"]!=b["n_Q"]
                row["material"]={"left":left,"right_control":right,"left_vs_right":comparison}
                outcome="agreement" if all(left["checks"].values()) else "field_or_material_difference"
            else:
                outcome="named_refusal"
            row["outcome"]=outcome
            counts[outcome]+=1
            rows.append(row)
    wanted={(p,c,p[0]) for p,cs in inputs.items() for c in cs}
    return {"assertions":{"seven_from_all_32":n_first==32 and selected==wanted and len(rows)==7,
                          "gated":all((r["first_failed_check"] is None)==(r["material"] is not None) for r in rows)},
            "counts":dict(counts),"rows":rows,"names":list(index.names),"matrices":[data(m) for m in index.matrices],
            "format":"Indices start at zero. Graph pairs give name and label in cyclic order. Matrices contain exact [Re,Im] entries. A daughter pair stacks left above right."}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),required=True)
    parser.parse_args()
    result=run()
    print(json.dumps(result,ensure_ascii=False,separators=(",",":")))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
