"""Run the frozen finite ensemble and write complete, deterministic raw evidence."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from collections import Counter, defaultdict
from dataclasses import asdict
from itertools import product
from pathlib import Path
import tempfile

from audit import TARGET, observe, require
from model import Case, WORDS, cases, prepare, probe


def encoded(obj):
    return (json.dumps(obj,sort_keys=True,separators=(",",":"))+"\n").encode()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def calibrants():
    return [Case("H2","01"),Case("H1","11",restore=False),
            Case("H2","00","flip","absent",True,2),Case("H1","10","flip","flip",False,2),
            Case("H2","01",fault="no_contact"),Case("H2","00",fault="D_F8"),
            Case("H2","11",fault="D_P1"),Case("H2","10",fault="reader_disabled")]


def execute(selected, folder, full):
    folder.mkdir(parents=True,exist_ok=True)
    raw, flat = folder/"events.jsonl.gz", folder/"cases.csv"
    if raw.exists() or flat.exists():
        raise FileExistsError(f"choose an empty output directory: {folder}")
    rows = []
    transport_profiles = defaultdict(set)
    with raw.open("xb") as fp, gzip.GzipFile(fileobj=fp,mode="wb",filename="",mtime=0,compresslevel=3) as gz:
        for c in selected:
            w = prepare(c)
            branches = {key: probe(w,*key).log for key in product((0,1),WORDS,(0,1))}
            row = observe(c,w,branches)
            rows.append(row)
            tails = [{"slot":s,"word":q,"loss":l,"events":ev} for (s,q,l),ev in branches.items()]
            gz.write(encoded(dict(case=asdict(c),prefix=w.log,continuations=tails)))
            if c.fault=="none":
                matched = (c.arm,c.word,c.memory,c.restore,c.delay)
                profile = [dict(e) for e in w.log]
                for e in profile:
                    e.pop("residual",None)
                transport_profiles[matched].add(hashlib.sha256(encoded([profile,tails])).digest())
    with flat.open("x",newline="") as fp:
        out = csv.DictWriter(fp,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    summary = dict(assertions={"all_event_ledgers_and_ownership_replayed":True,
                               "all_action_operands_traced":True,"independent_outcomes_match":True},
                   preparation_count=len(rows), continuation_count=sum(r["second_cases"] for r in rows),
                   next_task_correct=sum(r["second_correct"] for r in rows),
                   artifacts={raw.name:sha(raw),flat.name:sha(flat)})
    if not full:
        return summary
    require(len(rows)==244 and len(set(r["case"] for r in rows))==244, "ensemble cardinality")
    matrix = [r for r in rows if r["fault"]=="none"]
    index = {r["case"]:r for r in matrix}
    def lookup(arm,word,m,p,on,d):
        return index[Case(arm,word,m,p,on,d).key]
    mem_pairs = []
    restore_pairs = []
    for arm,word,p,on,d in product(("H1","H2"),WORDS,("original","flip","absent"),(False,True),(0,2)):
        x,y = [lookup(arm,word,m,p,on,d) for m in ("original","flip")]
        mem_pairs.append(x["first_action"] != y["first_action"])
    for arm,word,m,p,d in product(("H1","H2"),WORDS,("original","flip"),("original","flip","absent"),(0,2)):
        x,y = [lookup(arm,word,m,p,on,d) for on in (False,True)]
        restore_pairs.append((m,y["ready"]-x["ready"],y["ready_other"]-x["ready_other"]))
    strata = {}
    for m,on in product(("original","flip"),(False,True)):
        rr = [r for r in matrix if r["memory"]==m and r["restore"]==on]
        strata[f"{m}/restore={int(on)}"] = {f:sum(r[f] for r in rr) for f in
                                             ("first_correct","ready","ready_other","ready_both")}
        strata[f"{m}/restore={int(on)}"]["n"] = len(rr)
    fault_groups = {}
    for name in sorted({r["fault"] for r in rows} - {"none"}):
        rr = [r for r in rows if r["fault"]==name]
        fault_groups[name]=dict(n=len(rr),first_correct=sum(r["first_correct"]==1 for r in rr),
                                nominal=sum(r["ready_nominal"] for r in rr),robust=sum(r["ready"] for r in rr),
                                first_failures=dict(Counter(r["first_failure"][1] if r["first_failure"]
                                                            else "none_before_retire" for r in rr)))
    clean = [r for r in matrix if r["memory"]=="original" and r["residual"]=="absent"]
    fidelity = sum(r["read_bits"] == r["word"] for r in clean)
    summary.update(source_off_no_residual=dict(cases=len(clean), original_record_faithful=fidelity,
                                               by_delay={str(d):sum(r["read_bits"]==r["word"]
                                                        for r in clean if r["delay"]==d) for d in (0,2)}),
                   matrix=strata,faults=fault_groups,
                   contrasts=dict(memory_pairs=len(mem_pairs),memory_changed=sum(mem_pairs),
                                  residual_triples=len(transport_profiles),
                                  residual_any_effect=sum(len(v)>1 for v in transport_profiles.values()),
                                  restore_pairs=len(restore_pairs),
                                  restore_gain_at_target=sum(g==1 for m,g,h in restore_pairs),
                                  restore_gain_at_other=sum(h==1 for m,g,h in restore_pairs)),
                   h2_transferred_pair_used=sum(r["reader"]=="C.1.R" and r["writer"]=="C.1.W"
                                                for r in matrix if r["arm"]=="H2"))
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile",choices=("fast","deep","calibrate"),required=True)
    parser.add_argument("--out",type=Path)
    args = parser.parse_args()
    if args.profile=="fast":
        rows=list(cases())
        result=dict(assertions={"declared_matrix":len({c.key for c in rows})==244},
                    evaluated_preparations=0,profile="static_contract")
    else:
        root=Path("build")
        root.mkdir(exist_ok=True)
        directory=args.out or os.environ.get("U010_OUTPUT") or tempfile.mkdtemp(prefix="u010-",dir=root)
        selection=list(cases()) if args.profile=="deep" else calibrants()
        result=execute(selection,Path(directory),args.profile=="deep")
    print(json.dumps(result,sort_keys=True,ensure_ascii=False))
