"""Post-run distinguishability of readers from the final coarse marked neighborhood."""
from collections import defaultdict
import json
from pathlib import Path

log = Path(__file__).resolve().parents[2] / "results/RUN-20261130-8485ff977777/stdout.txt"


def signature(row, radius):
    rows = row["coarse_F"]
    marked = row["owners_I_F"][0][-1]
    center = next(i for i,(u,_) in enumerate(rows) if u == marked)
    fields = dict(row["material"]["coarse_links"])
    local = []
    for j in range(-radius,radius+1):
        u,s = rows[(center+j)%len(rows)]
        local.append((u,s,fields[u]))
    m = row["material"]
    state = m["coarse"]
    return len(rows), state["u"], state["psi"], state["w"], m["probes"][0], tuple(local)


def run():
    doc = json.loads(log.read_text())
    rows = doc["rows"]
    results = {}
    for radius in range(3):
        groups = defaultdict(list)
        for row in rows:
            groups[signature(row,radius)].append(row)
        conflicts = [[(r["key"],r["path"]) for r in group] for group in groups.values()
                     if len({tuple(r["path"]) for r in group}) > 1]
        results[radius] = {"distinct":len(groups),"conflicting":conflicts}
    with_bit = defaultdict(set)
    for row in rows:
        with_bit[signature(row,1), len(row["old_path"]) == 1].add(tuple(row["path"]))
    results["radius_one_with_empty_old_path_bit"] = {
        "distinct":len(with_bit),"conflicting":sum(len(paths)>1 for paths in with_bit.values())}
    cases = {tuple(r["key"]):r for r in rows}
    a,b = (cases[(1,2,k,1)] for k in (2,6))
    sig = signature(a,1)
    assert sig == signature(b,1) and a["path"][0] != b["path"][0]
    results["witness"] = {"radius":1,"ring_size":sig[0],"U_psi_W_probe":sig[1:-1],
                          "incoming_center_outgoing_rows":sig[-1],"keys":[a["key"],b["key"]],
                          "paths":[a["path"],b["path"]],"names_and_fields":"indices of the registered stdout"}
    return results


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
