"""One preregistered third step with an independent native control."""
import argparse
from collections import Counter
import json

from codec import (arc, arc_length, bare, cycle_edges, decorated, lift, predicted_track)
from inputs import adj, e1, first, g, h, identity, inputs, model, mul, old, s


def native(graph, owner):
    role, children = s.event(graph,owner)
    mid = s.native_i(graph,g.EPS)
    end = s.native_q(mid,2)
    after = s.shift_names(mid,end)
    return g.Trace(graph,owner,mid,children[0],end,after[children[0]],role=="merge_right")


def frame(graph, name, links):
    rows = g.rotate(graph,name)
    return links[rows[-1][0]] if s.event(graph,name)[0]=="merge_right" else identity


def geometry(v, index):
    co = native(v.coarse,v.coarse_owner)
    fi = native(v.actual,v.owner)
    probe = native(v.actual,v.path[0])
    dc,de = decorated(v.coarse),decorated(v.encoded)
    mid, overlap_i = lift(dc,de,decorated(co.between),interaction=True)
    end, overlap_q = lift(decorated(co.between),mid,decorated(co.final),interaction=False)
    owner = predicted_track(v.encoded,v.owner,mid)
    reader = predicted_track(v.encoded,v.path[0],mid)
    length = arc_length(v.encoded,v.path)
    path = arc(end,reader[1],length)
    checks = {
        "I":s.same(bare(mid),fi.between), "Q":s.same(bare(end),fi.final),
        "owners":owner==(fi.between_mark,fi.mark), "readers":reader==(probe.between_mark,probe.mark),
        "arc_endpoint":path[-1]==fi.mark,
        "inverse":all(s.same(g.ref["backward"](t.final,g.EPS),t.graph) for t in (co,fi)),
        "native_F":all(s.same(s.native_f(t.graph,g.EPS),t.final) for t in (co,fi))}
    cyclic = True
    for t in (co,fi,probe):
        for rot in g.rotations(t.graph):
            other = native(rot,t.initial_mark)
            cyclic &= (s.same(t.final,other.final) and s.same(t.between,other.between)
                       and t.mark==other.mark and t.between_mark==other.between_mark)
    for rot in g.rotations(de):
        rotated_mid,_ = lift(dc,rot,decorated(co.between),interaction=True)
        cyclic &= mid==rotated_mid and predicted_track(bare(rot),v.owner,mid)==owner
    checks["cyclic"] = cyclic
    # Removing one directed edge must spoil the comparison, even on a singleton.
    signed = cycle_edges(end)
    checks["deleted_edge_control"] = signed-{next(iter(signed))} != cycle_edges(decorated(fi.final))
    failed = next((key for key,ok in checks.items() if not ok),None)
    record = {"key":v.key,"source":v.source, "coarse2":index.graph(v.coarse),"fine2":index.graph(v.actual),
              "coarse_I":index.graph(co.between),"pred_I":index.graph(bare(mid)),"actual_I":index.graph(fi.between),
              "coarse_F":index.graph(co.final),"pred_F":index.graph(bare(end)),"actual_F":index.graph(fi.final),
              "owners_I_F":[[index.name(x) for x in pair] for pair in
                            ((co.between_mark,co.mark),owner,(fi.between_mark,fi.mark))],
              "readers_I_F":[[index.name(x) for x in pair] for pair in (reader,(probe.between_mark,probe.mark))],
              "old_path":[index.name(x) for x in v.path],"path":[index.name(x) for x in path],
              "common_stencils_I_Q":[overlap_i,overlap_q],"checks":checks,"first_failure":failed}
    return co,fi,path,record


def field_and_matter(v, co, fi, path, idx):
    step = first["field_step"]
    coarse = step(co,v.coarse_fields,h,v.coarse_matter,marked_daughter="left")
    fine = step(fi,v.fine_fields,h,v.fine_matter,marked_daughter="left")
    coarse_i = {u[0]:coarse.fields[v[0]] for u,v in zip(co.between,co.final,strict=True)}
    d_mid = decorated(co.between,coarse_i)
    mid,_ = lift(decorated(v.coarse,v.coarse_fields),decorated(v.encoded,v.fine_fields),d_mid,interaction=True)
    end,_ = lift(d_mid,mid,decorated(co.final,coarse.fields),interaction=False)
    path_link = old["path_link"]
    tc = frame(v.coarse,v.coarse_owner,v.coarse_fields)
    tr = frame(v.actual,v.path[0],v.fine_fields)
    to = frame(v.actual,v.owner,v.fine_fields)
    align = mul(tc,adj(tr))
    bridge2,bridge3 = path_link(v.fine_fields,v.path),path_link(fine.fields,path)
    def loop(graph,fields,base):
        return path_link(fields,arc(graph,base,len(graph)))
    hc2,hf2 = loop(v.coarse,v.coarse_fields,v.coarse_owner),loop(v.actual,v.fine_fields,v.path[0])
    hc3,hf3 = loop(co.final,coarse.fields,co.mark),loop(fi.final,fine.fields,path[0])
    changed = first["changed"]
    cp,fp = mul(tc,v.probes[0]),mul(tr,v.probes[1])
    logical = fine.matter.moved(bridge3)
    aligned = logical.moved(align)
    pc,mc = old["read"](coarse.matter,cp,e1)
    pf,mf = old["read"](logical,fp,e1)
    gap = old["gap"](pc,changed(align,pf,align))
    qc,qf = old["quadratures"](coarse.matter.w,cp,e1),old["quadratures"](logical.w,fp,e1)
    relative = mul(adj(coarse.matter.u),aligned.u)
    ordered = [u for u,_ in g.rotate(fi.final,path[0])]
    shortest = tuple(ordered[:ordered.index(fi.mark)+1])
    short = fine.matter.moved(path_link(fine.fields,shortest))
    ps,ms = old["read"](short,fp,e1)
    pn,mn = old["read"](logical.moved(model["minus_identity"]),fp,e1)
    checks = {
        "all_links":{n:a for n,_,a in end}==fine.fields,
        "open_path":bridge3==changed(tr,bridge2,to),
        "loops":hc2==hf2 and hc3==changed(tc,hc2,tc) and hf3==changed(tr,hf2,tr) and hc3==changed(align,hf3,align),
        "physical_probes":cp==mul(align,fp),
        "full_maps":relative==identity,"spinor":aligned.psi==coarse.matter.psi,"W":aligned.w==coarse.matter.w,
        "projectors":gap=="0","contact":qc==qf==mc.data()==mf.data(),
        "central_sign":pn==pf and mn==model["Gaussian"]()-mf and mn!=mf}
    def matrices(*items):
        return [idx.matrix(a) for a in items]
    return {"checks":checks,"coarse_links":idx.fields(co.final,coarse.fields),
            "pred_links":idx.fields(bare(end),{n:a for n,_,a in end}), "actual_links":idx.fields(fi.final,fine.fields),
            "T_c_r_o_S":matrices(tc,tr,to,align),"nontrivial_S":align!=identity,"raw_maps_equal":logical.u==coarse.matter.u,
            "B2_B3":matrices(bridge2,bridge3),"H2c_H2f_H3c_H3f":matrices(hc2,hf2,hc3,hf3),
            "coarse":idx.state(coarse.matter),"fine_raw":idx.state(fine.matter),"fine_read":idx.state(logical),
            "aligned":idx.state(aligned),"relative":idx.matrix(relative),"probes":matrices(cp,fp),
            "P_coarse_fine_local":matrices(pc,pf),"gap":gap,"m_c":qc,"m_f":qf,
            "shortest":{"length":len(shortest)-1,"path_differs":shortest!=path,"map_equal":short.u==logical.u,
                        "gap":old["gap"](pf,ps),"m":ms.data()},
            "central_sign":{"gap":old["gap"](pf,pn),"m":mn.data()}}


def run():
    index = old["Index"]()
    rows,counts = [],Counter()
    for v in inputs():
        co,fi,path,row = geometry(v,index)
        mat = None
        if row["first_failure"] is None:
            mat = field_and_matter(v,co,fi,path,index)
            row["first_failure"] = next((k for k,ok in mat["checks"].items() if not ok),None)
        row["material"] = mat
        counts[row["first_failure"] or "agreement"] += 1
        rows.append(row)
    return {"assertions":{"all_32":len(rows)==len({r["key"] for r in rows})==32,
                          "named_gate":all((r["material"] is not None)==all(r["checks"].values()) for r in rows),
                          "outcomes_accounted":sum(counts.values())==32},
            "counts":dict(counts),"rows":rows,"names":list(index.names),
            "matrices":[old["data"](a) for a in index.matrices],
            "format":"Exact [Re,Im] rational entries. Zero-based name/matrix dictionaries. Graph rows are (name,label) with cyclic oriented order. Paths include both endpoints."}


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),required=True)
    parser.parse_args()
    result = run()
    print(json.dumps(result,ensure_ascii=False,separators=(",",":")))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
