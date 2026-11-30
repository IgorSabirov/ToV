"""Second-step left merger, including the four links reconstructed from the coarse loop."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parents[2]
PREVIOUS = ROOT / "experiments/EXP-r133-surviving-mark"
sys.path.insert(0, str(PREVIOUS))
import survival as geom
from survival import g, shift_names

old = runpy.run_path(str(PREVIOUS / "check.py"))
first = old["first"]
Matter, mul, adj, data = (old[k] for k in ("Matter","mul","adj","data"))
identity,e1,x,y,z,h,w = (old[k] for k in ("identity","e1","x","y","z","h","w"))
step_field, changed = first["field_step"], first["changed"]
minus = old["model"]["minus_identity"]


def encode(final, tag):
    """Decode q,p from the output singleton and use only the coarse data to predict the fine ring."""
    if len(final) != 1:
        raise ValueError("coarse_end_not_singleton")
    o, j = final[0]
    if j not in g.SPLITS:
        raise ValueError("coarse_label_has_no_merge_preimage")
    p, q = g.left(o), g.right(o)
    k = g.join(q,p)
    e, d = g.SPLITS[j]
    enc = g.encode_output(((p,d),(q,e)),q,tag)
    P,m,qr = enc.first,enc.middle,enc.mark
    f,v,ew = (dict(enc.graph)[n] for n in (P,m,qr))
    if (f,v,ew) != (0,12,8):
        raise ValueError("coarse_decode_outside_registered_motif")
    l,r = g.SPLITS[v]
    mid = ((g.left(m),l),(g.right(m),r),(qr,ew),(P,f))
    end = geom.q_formula(mid)
    return k,j,mid,end


def compare_names(co1,fi1,tag):
    co = geom.native_trace(co1.final,co1.mark)
    fi = geom.native_trace(fi1.final,fi1.mark)
    log = {"coarse":first["trace_data"](co), "fine":first["trace_data"](fi)}
    try:
        k,j,mid,end = encode(co.final,tag)
    except ValueError as problem:
        return co,fi,None,log,str(problem)
    nodes = tuple(n for n,_ in end)
    start_code = g.encode_output(co1.final,co1.mark,tag)
    probe_kind,desc = geom.event(fi.graph,start_code.middle)
    reader = shift_names(fi.between,fi.final)[desc[0]]
    observed = tuple(n for n,_ in g.rotate(fi.final,reader))
    checks = {
        "coarse_mid":geom.same(co.between,((k,j),)) and co.between_mark==k,
        "coarse_decode":g.left(k)==co1.mark and g.right(k)==start_code.previous,
        "fine_I":geom.same(mid,fi.between),
        "fine_Q":geom.same(end,fi.final),
        "owner_before_Q":fi.between_mark==mid[2][0]==fi1.mark,
        "reader_before_Q":probe_kind=="split" and desc[0]==mid[0][0],
        "named_owner_after_Q":fi.mark==nodes[2]==g.C and co.mark==co.final[0][0],
        "reading_path_and_return":observed==nodes and reader==nodes[0],
        "inverse":geom.same(g.ref["backward"](end,g.EPS),fi.graph) and
                  geom.same(g.ref["backward"](co.final,g.EPS),co.graph)}
    for tr in (co,fi):
        for rot in g.rotations(tr.graph):
            other=geom.native_trace(rot,tr.initial_mark)
            assert geom.same(other.between,tr.between) and geom.same(other.final,tr.final)
            assert (other.between_mark,other.mark)==(tr.between_mark,tr.mark)
    log.update(predicted_mid=mid,predicted_end=end,reader=reader,checks=checks)
    failed=next((name for name,ok in checks.items() if not ok),None)
    return co,fi,nodes,log,failed


def chain(links):
    result=identity
    for link in links:
        result=mul(result,link)
    return result


def meter(state):
    p,amp=old["read"](state,e1,e1)
    values=old["quadratures"](state.w,e1,e1)
    assert values==amp.data()
    return p,values


def stats(state):
    return {key:data(getattr(state,key)) for key in ("u","psi","w")}


def covariance(links, targets, fine, logical, coarse, loop):
    rotations=(z,h,x,y)
    shifted=tuple(changed(rotations[i],link,rotations[(i+1)%4]) for i,link in enumerate(links))
    predicted=tuple(changed(rotations[i],link,rotations[(i+1)%4]) for i,link in enumerate(targets))
    bridge=chain(links[:2])
    transformed=chain(shifted[:2])
    assert transformed==changed(rotations[0],bridge,rotations[2])
    assert chain(shifted)==changed(rotations[0],chain(links),rotations[0])
    p,amp=old["read"](logical,e1,e1)
    # Test pointwise rotations of the actual continued probe and of the prepared input.
    k_r,k_n,k_port,k_in=rotations[0],rotations[2],h,w
    raw=fine.matter
    rotated=Matter(changed(k_n,raw.u,k_in),mul(k_n,raw.psi),changed(k_n,raw.w,k_port))
    readout=rotated.moved(transformed)
    rp,rm=old["read"](readout,mul(k_r,e1),mul(k_port,e1))
    return {"four_links":shifted==predicted,
            "loop":chain(shifted)==changed(k_r,loop,k_r),
            "full_map":readout.u==changed(k_r,coarse.matter.u,k_in),
            "projector":rp==changed(k_r,p,k_r),"contact":rm==amp}


def measure(co1,fi1,co,fi,nodes):
    initial=Matter(identity,e1,w)
    coarse1=step_field(co1,{g.A:x,g.B:y,g.C:z},h,initial)
    fine1=step_field(fi1,{g.A:x,g.left(g.B):y,g.right(g.B):mul(adj(y),y),g.C:z},h,initial.moved(adj(y)))
    coarse=step_field(co,coarse1.fields,h,coarse1.matter)
    fine=step_field(fi,fine1.fields,h,fine1.matter)
    p=g.right(co.between_mark)
    a,b,H=coarse1.matter.u,coarse1.fields[p],coarse.fields[coarse.mark]
    target=(h,mul(adj(h),a),chain((adj(a),H,adj(b))),b)
    links=tuple(fine.fields[n] for n in nodes)
    bridge,loop=chain(links[:2]),chain(links)
    at_owner=chain(links[2:]+links[:2])
    logical=fine.matter.moved(bridge)
    pc,qc=meter(coarse.matter)
    pf,qf=meter(logical)
    rel=mul(adj(coarse.matter.u),logical.u)
    cov=covariance(links,target,fine,logical,coarse,H)
    closing_defect=links[:3]+(mul(minus,links[3]),)
    defective=fine.matter.moved(chain(closing_defect[:2]))
    p_bad,q_bad=meter(defective)
    controls={}
    for label,state in (("omit_open_path",fine.matter),("central_material_sign",logical.moved(minus))):
        proj,quads=meter(state)
        controls[label]={"gap":old["gap"](pf,proj),"quadratures":quads}
    bad_loop=chain(closing_defect)
    _, amplitude=first["read"](logical,e1,e1)
    expected_sign=(first["zero"]-amplitude).data()
    controls["negate_closing_edge"]={"open_unchanged":chain(closing_defect[:2])==bridge,
        "loop":data(bad_loop),"loop_negated":bad_loop==mul(minus,loop),"loop_distinguished":bad_loop!=loop,
        "gap":old["gap"](pf,p_bad),"quadratures":q_bad}
    checks={"all_four_named_links":links==target,"registered_raw_links":links==(h,mul(adj(h),x),y,z),
            "coarse_carrier_inherited":coarse.matter==coarse1.matter,
            "fine_carrier_inherited":fine.matter==fine1.matter,
            "physical_owners":fine.mark==nodes[2] and coarse.mark==co.mark,
            "open_path":bridge==x,"based_loop":loop==H==chain((x,y,z)),
            "rebased_loop":at_owner==changed(adj(bridge),H,adj(bridge)),
            "full_maps":rel==identity and logical.u==coarse.matter.u==x,
            "spinor_W_and_probes":logical==coarse.matter,"projectors":pf==pc,"quadratures":qf==qc,
            "frame_covariance":all(cov.values()),
            "control_sensitivity":controls["omit_open_path"]["gap"]!="0" and
                controls["omit_open_path"]["quadratures"]!=qf and
                controls["central_material_sign"]=={"gap":"0","quadratures":expected_sign} and
                bad_loop==mul(minus,loop) and bad_loop!=loop and p_bad==pf and q_bad==qf}
    trace=lambda mat:(mat[0][0]+mat[1][1]).data()
    return {"checks":checks,"a":data(a),"b":data(b),"H":data(H),
            "four_edges":[{"from":n,"to":nodes[(i+1)%4],"predicted":data(target[i]),"observed":data(links[i])}
                          for i,n in enumerate(nodes)],
            "bridge":data(bridge),"based_loop":data(loop),"rebased_at_owner":data(at_owner),
            "traces":[trace(t) for t in (H,loop,at_owner)],"relative_U":data(rel),
            "raw_coarse_first":stats(coarse1.matter),"raw_fine_first":stats(fine1.matter),
            "coarse":stats(coarse.matter),"fine_raw":stats(fine.matter),"fine_logical":stats(logical),
            "probes":[data(e1),data(e1)],"coarse_P":data(pc),"fine_P":data(pf),
            "gap":old["gap"](pc,pf),"coarse_quadratures":qc,"fine_quadratures":qf,
            "covariance":cov,"controls":controls}


def saved(run):
    return json.loads((ROOT/"results"/("RUN-20261130-"+run)/"stdout.txt").read_text())


def coverage(initial, local):
    sources=(("right_merge","fb8072672b8d","admitted","initial_pair"),
             ("survives","9c4622f965e3","agreement","pair"),("split","29c09869aea5","agreement","pair"))
    groups={}
    for label,run,positive,field in sources:
        groups[label]=[(*r[field],r["C"],r["t"]) for r in saved(run)["rows"]
                       if r["outcome"]==positive and r["material"] is not None]
    groups["left_merge"]=local
    counts=Counter(k for keys in groups.values() for k in keys)
    return {"keys_are":["s_A","s_B","s_C","t"],"groups":groups,"unique":len(counts),
            "missing":sorted(initial-counts.keys()),"extra":sorted(counts.keys()-initial),
            "duplicates":sorted(k for k,n in counts.items() if n>1)}


def run():
    archive=saved("7c6f1336a05f")
    initial=set()
    rows=[]
    for entry in archive["contexts"]:
        pair=tuple(entry["pair"])
        c=entry["spectator"]
        for t in entry["tags_measured"]:
            key=(*pair,c,t)
            initial.add(key)
            ok,marked,co1,fi1,_=g.admission(pair,c,t)
            assert ok and marked
            if geom.event(co1.final,co1.mark)[0]!="merge_left":
                continue
            co,fi,nodes,named,failed=compare_names(co1,fi1,t)
            mat=measure(co1,fi1,co,fi,nodes) if failed is None else None
            outcome="named_refusal" if failed else ("agreement" if all(mat["checks"].values()) else "field_or_material_difference")
            rows.append({"key":key,"named":named,"first_failed_gate":failed,"material":mat,"outcome":outcome})
    union=coverage(initial,[r["key"] for r in rows if r["outcome"]=="agreement"])
    return {"assertions":{"all_first_inputs":len(initial)==32,"selected_single_left_merger":[r["key"] for r in rows]==[(8,4,0,8)],
                          "material_gated":all((r["first_failed_gate"] is None)==(r["material"] is not None) for r in rows)},
            "rows":rows,"coverage":union,"format":"A,B,C have atom indices 0,1,2. Matrix elements are exact [real,imaginary] pairs."}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),required=True)
    parser.parse_args()
    result=run()
    print(json.dumps(result,ensure_ascii=False,separators=(",",":")))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
