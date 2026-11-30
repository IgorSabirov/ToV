"""Materialise and validate one full archived calibration field by exact replay."""
import argparse,json
from pathlib import Path
import numpy as np
from driver import ROOT, SEEDS, advance, digest, initial, row_path

def replay(ns,seed,cycle,output):
    if ns not in (24,48) or seed not in SEEDS or cycle<8 or cycle%8:
        raise ValueError("Unknown grid, seed or save")
    root=ROOT/("run" if ns==24 else "primary_run")/str(seed)
    nt,beta=(4,5.69275) if ns==24 else (8,6.06239)
    # Start strictly before target so that a stored target still has an independent replay.
    anchors=[(int(x.stem.split("-")[1]),x) for x in root.glob("links-*.npy") if int(x.stem.split("-")[1])<cycle]
    if anchors:
        at,path=max(anchors)
        m=json.loads(row_path(root,at).read_text())
        field=np.load(path,allow_pickle=False)
        if digest(field)!=m["source_sha256"]:
            raise ValueError("Anchor field hash mismatch")
        state=np.array(m["state"],np.uint64)
    else:
        at=0
        field,state=initial(seed,(nt,ns,ns,ns))
    for i in range(at+8,cycle+1,8):
        advance(field,state,8,beta=beta)
        m=json.loads(row_path(root,i).read_text())
        if digest(field)!=m["source_sha256"] or state.tolist()!=m["state"]:
            raise ValueError(f"Replay differs at cycle {i}")
    if output:
        with output.open("xb") as stream:
            np.save(stream,field,allow_pickle=False)
    return {"seed":seed,"grid":[nt,ns,ns,ns],"cycle":cycle,"replay_from":at,"verified_sha256":digest(field)}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--ns",type=int,required=True)
    p.add_argument("--seed",type=int,required=True)
    p.add_argument("--cycle",type=int,required=True)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    print(json.dumps(replay(a.ns,a.seed,a.cycle,a.output)))
