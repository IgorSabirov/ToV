"""Exact continuation of the registered raw preparations through the surviving q."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
from math import isqrt

from survival import FIRST, admission, event, g, shift_names, signature

first = runpy.run_path(str(FIRST / "check.py"))
model = first["previous"]
Matter, Output = first["Matter"], first["Output"]
mul, adj, data, read = (first[n] for n in ("mul", "adj", "data", "read"))
identity, e1, x, y, z, h, w = (model[k] for k in ("identity", "e1", "x", "y", "z", "h", "contact_b"))
inputs = {(1,2):(2,4,5,6,7,8,10,13,14,15), (8,4):(1,2,3,5,7,8,9,10,11,12,13,15)}
archive = FIRST.parents[1] / "results/RUN-20261130-7c6f1336a05f/stdout.txt"


def gap(p, q):
    square = sum((a-b).norm2() for r,s in zip(p,q) for a,b in zip(r,s)) / 2
    n, d = isqrt(square.numerator), isqrt(square.denominator)
    if n*n == square.numerator and d*d == square.denominator:
        return str(n) if d == 1 else f"{n}/{d}"
    return f"sqrt({square})"


class Index:
    """Lossless dictionaries keep the 22 complete named and matrix traces readable."""
    def __init__(self):
        self.names = {}
        self.matrices = {}

    def name(self, term):
        if term not in self.names:
            self.names[term] = len(self.names)
        return self.names[term]

    def matrix(self, matrix):
        if matrix not in self.matrices:
            self.matrices[matrix] = len(self.matrices)
        return self.matrices[matrix]

    def graph(self, rows):
        return [[self.name(u),s] for u,s in rows]

    def state(self, matter):
        return {key:self.matrix(getattr(matter,key)) for key in ("u","psi","w")}

    def fields(self, graph, fields):
        return [[self.name(u),self.matrix(fields[u])] for u,_ in graph]


def path_link(fields, path):
    link = identity
    for name in path[:-1]:
        link = mul(link, fields[name])
    return link


def encoded_fields(co, pred, coarse):
    """Lift the actual coarse field using only the preregistered substitution."""
    s_co, s_tar = shift_names(co.between,co.final), shift_names(pred.mid,pred.end)
    fields = {s_tar[v]:coarse.fields[s_co[u]] for u,v in pred.coarse_to_mid.items()}
    path = pred.path
    total = y if len(path)>1 else identity
    for name,link in zip(path[:-1], {1:(),2:(y,),3:(h,mul(adj(h),y))}[len(path)], strict=True):
        fields[name]=link
    fields[path[-1]]=mul(adj(total),coarse.fields[coarse.mark])
    return Output(fields,path[-1],coarse.matter.moved(adj(total)))


def standardize(fine, path, bridge):
    if len(path)==1:
        return fine
    k=mul(adj(y),bridge)
    fields=dict(fine.fields)
    fields[path[-2]]=mul(fields[path[-2]],adj(k))
    fields[path[-1]]=mul(k,fields[path[-1]])
    return Output(fields,fine.mark,fine.matter.moved(k))


def covariance(fine, graph, path, logical, probe, expected_p, expected_m):
    # Actual outgoing links are transformed at both ends before multiplying the path.
    ks={u:(h if u==path[0] else z if u==path[-1] else y) for u,_ in graph}
    kp=x
    links={u:first["changed"](ks[u],fine.fields[u],ks[graph[(i+1)%len(graph)][0]])
           for i,(u,_) in enumerate(graph)}
    k=ks[path[-1]]
    m=fine.matter
    rotated=Matter(mul(k,m.u),mul(k,m.psi),first["changed"](k,m.w,kp))
    reread=rotated.moved(path_link(links,path))
    kr=ks[path[0]]
    p,amp=read(reread,mul(kr,probe),mul(kp,e1))
    return (p==first["changed"](kr,expected_p,kr) and amp==expected_m
            and reread.u==mul(kr,logical.u) and reread.w==first["changed"](kr,logical.w,kp))


def quadratures(block, probe, port):
    # Hermitian block (0,W; W†,0). The 1/2 is the normalization of the direct sum.
    out=[]
    for phase in (model["Gaussian"](1), model["Gaussian"](0,-1)):
        lower=tuple((phase*row[0],) for row in port)
        a=mul(adj(probe),mul(block,lower))[0][0]
        b=mul(adj(lower),mul(adj(block),probe))[0][0]
        mean=a+b
        assert mean.im==0
        out.append(str(mean.re/2))
    return out


def material(index, co1, fi1, co, fi, pred, probe_role, *, field_encoder=encoded_fields):
    start=Matter(identity,e1,w)
    step=first["field_step"]
    coarse1=step(co1,{g.A:x,g.B:y,g.C:z},h,start)
    a=y
    fine1=step(fi1,{g.A:x,g.left(g.B):a,g.right(g.B):mul(adj(a),y),g.C:z},h,start.moved(adj(a)))
    coarse=step(co,coarse1.fields,h,coarse1.matter)
    fine=step(fi,fine1.fields,h,fine1.matter)
    # Probe at m inherits its complete frame in each of these three admitted events.
    assert probe_role in ("split","merge_left","keep")
    probe=e1
    bridge=path_link(fine.fields,pred.path)
    logical=fine.matter.moved(bridge)
    pc,mc=read(coarse.matter,probe,e1)
    pf,mf=read(logical,probe,e1)
    qc=quadratures(coarse.matter.w,probe,e1)
    qf=quadratures(logical.w,probe,e1)
    assert qc==mc.data() and qf==mf.data()
    assert covariance(fine,fi.final,pred.path,logical,probe,pf,mf)
    target=field_encoder(co,pred,coarse)
    aligned=standardize(fine,pred.path,bridge)
    rel=mul(adj(coarse.matter.u),logical.u)
    d=gap(pc,pf)
    comparison={"all_links":aligned.fields==target.fields,"full_map":rel==identity,
                "aligned_mark_and_state":(aligned.mark,aligned.matter)==(target.mark,target.matter),
                "projectors":pc==pf,"quadratures":qc==qf}
    controls={}
    def control(label, wrong):
        p,m=read(wrong,probe,e1)
        controls[label]={"gap_from_fine":gap(pf,p),"m":m.data()}
    control("central_sign",logical.moved(model["minus_identity"]))
    assert controls["central_sign"]=={"gap_from_fine":"0","m":(model["Gaussian"]()-mf).data()}
    if len(pred.path)>1:
        control("omit_entire_path",fine.matter)
    fields=index.fields
    return {"comparison":comparison,"raw_coarse_first":index.state(coarse1.matter),
            "raw_fine_first":index.state(fine1.matter),"coarse_final":index.state(coarse.matter),
            "raw_fine_final":index.state(fine.matter),"logical_fine":index.state(logical),
            "aligned_fine":index.state(aligned.matter),"encoded_owner":index.state(target.matter),
            "coarse_fields":fields(co.final,coarse.fields),"raw_fine_fields":fields(fi.final,fine.fields),
            "aligned_fields":fields(pred.end,aligned.fields),"target_fields":fields(pred.end,target.fields),
            "bridge":index.matrix(bridge),"U_coarse_dagger_U_fine":index.matrix(rel),
            "projectors":[index.matrix(pc),index.matrix(pf)],"gap":d,
            "quadratures_coarse":qc,"quadratures_fine":qf,"controls":controls}


def named_row(index,co,fi,pred,reader,failed):
    graphs={k:index.graph(rows) for k,rows in (("coarse1",co.graph),("fine1",fi.graph),
            ("coarse_I",co.between),("predicted_I",pred.mid),("actual_I",fi.between),
            ("coarse_F",co.final),("predicted_F",pred.end),("actual_F",fi.final))}
    row={"graphs":graphs,"coarse_marks":[index.name(n) for n in (co.initial_mark,co.between_mark,co.mark)],
         "fine_marks":[index.name(n) for n in (fi.initial_mark,fi.between_mark,fi.mark)],
         "reader_actual":index.name(reader),"predicted_path":[index.name(n) for n in pred.path],
         "first_failed_check":failed,"material":None}
    if failed in ("I","Q"):
        goal,actual=(pred.mid,fi.between) if failed=="I" else (pred.end,fi.final)
        def diff(a,b):
            return [[index.name(n),s,index.name(v)] for n,s,v in sorted(signature(a)-signature(b))]
        row["witness"]={"target_only":diff(goal,actual),"actual_only":diff(actual,goal)}
    return row


def run():
    saved=json.loads(archive.read_text())
    index=Index()
    rows=[]
    selected=set()
    first_count=0
    counts=Counter()
    for entry in saved["contexts"]:
        pair=tuple(entry["pair"])
        c=entry["spectator"]
        for t in entry["tags_measured"]:
            first_count+=1
            ok,marked,co1,fi1,enc=g.admission(pair,c,t)
            assert ok and marked
            if event(co1.final,co1.mark)[0]!="keep":
                continue
            assert t==pair[0]
            selected.add((pair,c))
            co,fi,pred,reader,probe_role,failed=admission(co1,fi1,enc,t)
            right=g.rotate(co.graph,co.initial_mark)[1][0]
            right_role=event(co.graph,right)[0]
            row=named_row(index,co,fi,pred,reader,failed)
            row.update(pair=pair,C=c,t=t,right_neighbor_event=right_role,probe_event=probe_role)
            if failed is None:
                row["material"]=material(index,co1,fi1,co,fi,pred,probe_role)
                outcome="agreement" if all(row["material"]["comparison"].values()) else "material_or_field_difference"
            else:
                outcome="structural_refusal"
            counts[outcome]+=1
            rows.append(row)
    wanted={(pair,c) for pair,cs in inputs.items() for c in cs}
    checks={"all_22_from_archive":selected==wanted and len(rows)==22 and first_count==32,
            "measure_only_admitted":all((r["first_failed_check"] is None)==(r["material"] is not None) for r in rows),
            "all_outcomes_accounted":sum(counts.values())==22}
    return {"assertions":checks,"counts":dict(counts),"rows":rows,"names":list(index.names),
            "matrices":[data(m) for m in index.matrices],
            "format":"Zero-based names and matrix dictionaries; graph rows are (name,label) in directed cyclic order. Witness triples are (name,label,next). Matrix entries and quadratures give exact [real,imaginary]."}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=("fast","deep"),required=True)
    p.parse_args()
    report=run()
    print(json.dumps(report,ensure_ascii=False,separators=(",",":")))
    raise SystemExit(0 if all(report["assertions"].values()) else 1)
