"""Prospective native check of the frozen reader/owner formula."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import runpy
import sys

from formula import predict

ROOT = Path(__file__).resolve().parents[2]
PREV = ROOT / "experiments/EXP-r133-surviving-mark"
sys.path.insert(0,str(PREV))
import survival as s

g = s.g
old = runpy.run_path(str(PREV / "check.py"))
step, Matter = old["first"]["field_step"],old["Matter"]
identity,e1,h,w,x,y,z,mul,adj = (old[k] for k in ("identity","e1","h","w","x","y","z","mul","adj"))
A,B,C,D = (("atom",i) for i in range(4))


def trace(graph, owner):
    role,child = s.event(graph,owner)
    mid = s.native_i(graph,g.EPS)
    end = s.native_q(mid,2)
    name = child[0]  # Left daughter and the outgoing Q row.
    return g.Trace(graph,owner,mid,name,end,s.shift_names(mid,end)[name],role=="merge_right")


def probe_transport(graph, name, fields, probe):
    if s.event(graph,name)[0] == "merge_right":
        return mul(fields[g.rotate(graph,name)[-1][0]],probe)
    return probe


def path(graph, reader, owner):
    names = tuple(row[0] for row in g.rotate(graph,reader))
    return names[:names.index(owner)+1]


def loop(graph, fields, reader):
    nodes = tuple(u for u,_ in g.rotate(graph,reader))
    return old["path_link"](fields,(*nodes,reader))


def raw_step(t, fields, matter):
    return step(t,fields,h,matter,marked_daughter="left")


def prepare(left, pair, spectators):
    a,b = pair
    sites = (left,B,C) if len(spectators)==1 else (left,B,C,D)
    coarse0 = tuple(zip(sites,(*pair,*spectators),strict=True))
    fine0 = g.children(coarse0,1,(a,b))
    co1,fi1 = trace(coarse0,B),trace(fine0,g.right(B))
    enc = g.encode_output(co1.final,co1.mark,a)
    if not (s.same(enc.graph,fi1.final) and enc.mark==fi1.mark):
        return "first_named",None
    fields = dict(zip(sites,(x,y,z,identity)[:len(sites)],strict=True))
    fine_fields = dict(fields)
    del fine_fields[B]
    fine_fields.update({g.left(B):y,g.right(B):mul(adj(y),y)})
    start = Matter(identity,e1,w)
    coarse1 = raw_step(co1,fields,start)
    fine1 = raw_step(fi1,fine_fields,start.moved(adj(y)))
    co2,fi2 = trace(co1.final,co1.mark),trace(fi1.final,fi1.mark)
    probe2 = trace(fi1.final,enc.middle)
    coarse = raw_step(co2,coarse1.fields,coarse1.matter)
    fine = raw_step(fi2,fine1.fields,fine1.matter)
    cp = probe_transport(co1.final,co1.mark,coarse1.fields,e1)
    fp = probe_transport(fi1.final,enc.middle,fine1.fields,e1)
    reader = probe2.mark
    if co2.consumed_on_right:
        if not fi2.consumed_on_right or reader!=fi2.mark:
            return "second_right_merge",None
        reader = g.rotate(fi2.final,fi2.mark)[-1][0]
        fp = mul(fine.fields[reader],fp)
    arc = path(fi2.final,reader,fi2.mark)
    if fine.matter.moved(old["path_link"](fine.fields,arc)) != coarse.matter or fp!=cp:
        return "second_matter_or_probe",None
    if loop(co2.final,coarse.fields,co2.mark)!=loop(fi2.final,fine.fields,reader):
        return "second_loop",None
    return None,(co2,fi2,coarse,cp,reader,len(arc)==1)


def forecast(prepared,anchor):
    co,fi,coarse,cp,reader,empty = prepared
    tr = trace(co.final,co.mark)
    state = raw_step(tr,coarse.fields,coarse.matter)
    probe = probe_transport(co.final,co.mark,coarse.fields,cp)
    ring = g.rotate(tr.final,tr.mark)
    rows = (ring[-1],ring[0],ring[1%len(ring)])
    names = tuple(u for u,_ in rows)
    answers = [predict(names,rows[1][1],empty,anchor=a) for a in (None,anchor)]
    sig = (tuple((u,s,state.fields[u]) for u,s in rows),len(ring),state.matter.u,
           state.matter.psi,state.matter.w,probe,empty)
    return answers,sig,tr


def native_end(prepared):
    _,fine,_,_,reader,_ = prepared
    return trace(fine.final,reader).mark,trace(fine.final,fine.mark).mark


def freeze(a):
    return tuple(map(freeze,a)) if isinstance(a,list) else a


def archived():
    doc = json.loads((ROOT/"results/RUN-20261130-8485ff977777/stdout.txt").read_text())
    names = tuple(map(freeze,doc["names"]))
    out = {}
    for row in doc["rows"]:
        graph = tuple((names[i],s) for i,s in row["coarse_F"])
        mark = names[row["owners_I_F"][0][1]]
        actual = (names[row["path"][0]],names[row["path"][-1]])
        out[tuple(row["key"][:3])] = (graph,mark,len(row["old_path"])==1,actual)
    return out


def signature_data(idx,sig):
    rows,size,u,psi,w,probe,bit = sig
    return {"neighborhood":[[idx.name(n),s,idx.matrix(a)] for n,s,a in rows],
            "ring_size":size,"U_psi_W_probe":[idx.matrix(a) for a in (u,psi,w,probe)],
            "empty":bit}


def score(answer,truth):
    ok = (answer.reader==truth[0],answer.owner==truth[1])
    present = (answer.reader is not None,answer.owner is not None)
    return ("pair" if all(ok) else "wrong" if any(p and not o for p,o in zip(present,ok))
            else "incomplete" if any(present) else "no_match"),ok


def run():
    training = archived()
    index = old["Index"]()
    codes,logs,summary = {},{},{}
    groups = defaultdict(lambda:defaultdict(list))
    witnesses = {}
    coverage = {}
    for batch in ("calibration","renamed","four_sites"):
        left = D if batch=="renamed" else A
        spectators = list(product(range(16),repeat=2 if batch=="four_sites" else 1))
        rows,counters = [],[Counter(),Counter()]
        admission = Counter()
        for pair in ((1,2),(8,4)):
            for labels in spectators:
                key = (*pair,*labels)
                reason,prepared = prepare(left,pair,labels)
                admission[reason or "admitted"] += 1
                if reason:
                    rows.append([*key,reason])
                    continue
                answers,sig,tr = forecast(prepared,left)
                truth = native_end(prepared)
                if batch=="calibration":
                    graph,mark,bit,known = training[key]
                    assert s.same(tr.final,graph) and (tr.mark,sig[-1],truth)==(mark,bit,known)
                def number(term):
                    return index.name(term) if term is not None else None
                record = [*key, int(sig[-1]), number(truth[0]),number(truth[1])]
                for mode,answer in enumerate(answers):
                    verdict,ok = score(answer,truth)
                    counters[mode][verdict] += 1
                    counters[mode]["reader_correct"] += ok[0]
                    counters[mode]["owner_correct"] += ok[1]
                    codes.setdefault(answer.rule,len(codes))
                    record.extend((codes[answer.rule],number(answer.reader),number(answer.owner)))
                    if verdict!="pair":
                        wkey = f"{batch}_{mode}_{verdict}"
                        if wkey not in witnesses:
                            witnesses[wkey] = {"key":key,"signature":signature_data(index,sig),"actual":record[len(key)+1:len(key)+3],
                                               "prediction":[number(answer.reader),number(answer.owner)],"rule":answer.rule}
                rows.append(record)
                subset = "four_sites" if batch=="four_sites" else "three_and_renamed"
                groups[subset][sig].append((batch,key,truth))
        logs[batch] = rows
        summary[batch] = [{key:count[key] for key in
                          ("pair","wrong","incomplete","no_match","reader_correct","owner_correct")} for count in counters]
        coverage[batch] = dict(admission)
    collisions = {}
    for label,bins in groups.items():
        conflicts = [group for group in bins.values() if len({r[2] for r in group})>1]
        collisions[label] = {"signatures":len(bins),"conflicting":len(conflicts)}
        def example(sig, group, first, second):
            return {"signature":signature_data(index,sig),"cases":[
                [batch,key,[index.name(u) for u in actual]] for batch,key,actual in (first,second)]}
        for sig,group in bins.items():
            if len({r[2] for r in group})<2:
                continue
            other = next(r for r in group if r[2]!=group[0][2])
            if "example" not in collisions[label]:
                collisions[label]["example"] = example(sig,group,group[0],other)
            wanted = [r for r in group if r[1]==(8,4,4)]
            if len(wanted)==2 and wanted[0][2]!=wanted[1][2]:
                collisions[label]["preregistered_pair"] = example(sig,group,*wanted)
    return {"assertions":{"archived_32":coverage["calibration"]=={"admitted":32},
                          "all_new_assessed":len(logs["renamed"])==32 and len(logs["four_sites"])==512,
                          "all_admissions_accounted":all(sum(v.values())==len(logs[k]) for k,v in coverage.items()),
                          "scoring_complete":all(sum(row[k] for k in ("pair","wrong","incomplete","no_match"))==
                          coverage[b].get("admitted",0) for b,counts in summary.items() for row in counts)},
            "admission":coverage,"summary":summary,"collisions":collisions,"witnesses":witnesses,"rules":list(codes),
            "rows":logs,"names":list(index.names),"matrices":[old["data"](a) for a in index.matrices],
            "format":"Keys (pair, spectator labels), followed by admission failure OR empty bit, actual reader/owner, then rule ID and predicted reader/owner twice (strict, anchor). Indices zero-based; null = no prediction. Outcomes 'wrong' count rows containing any wrong proposed name; incomplete contains only correct proposed names."}


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep"),required=True)
    parser.parse_args()
    result = run()
    print(json.dumps(result,ensure_ascii=False,separators=(",",":")))
    raise SystemExit(0 if all(result["assertions"].values()) else 1)
