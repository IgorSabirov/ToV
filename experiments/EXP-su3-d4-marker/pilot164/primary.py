"""Round-robin calibration on the primary 8 x 48^3 lattice, one field in memory."""
import argparse, json, os, time
from fcntl import flock, LOCK_EX, LOCK_NB
from pathlib import Path
import numpy as np
from driver import ROOT, SEEDS, advance, atomic_json, checkpoint, digest, filehash, initial, lattice, row_path
GEOMETRY=(8,48,48,48)
BETA=6.06239
DEST=ROOT/"primary_run"

def one_block(seed,cycle):
    f=DEST/str(seed)
    f.mkdir(exist_ok=True)
    path=row_path(f,cycle)
    if path.exists():
        return
    start=cycle-8
    if start:
        prev=json.loads(row_path(f,start).read_text())
        u=np.load(f/f"links-{start:05}.npy", allow_pickle=False)
        if digest(u)!=prev["source_sha256"]:
            raise ValueError("Invalid raw restart field")
        state=np.array(prev["state"],np.uint64)
    else:
        u,state=initial(seed,GEOMETRY)
    t0=time.monotonic()
    advance(u,state,8,beta=BETA)
    sha=digest(u)
    row=lattice.measure(u,chain_id=f"pilot164-L48-{seed}",config_id=f"L48-{seed}-{cycle}",
         sweep=cycle,role="calibration",beta=BETA,seed=seed,start="cold" if seed%2 else "hot",
         stride=2,source_sha256=sha,verify_gauge=(cycle==8))
    row.update(state=state.tolist(),seconds=time.monotonic()-t0,raw_digest_encoding="C-order uncompressed complex128 little-endian",update="HB3+4OR3",cycle=cycle)
    checkpoint(f,cycle,u)
    atomic_json(path,row)
    if start>8:
        (f/f"links-{start:05}.npy").unlink(missing_ok=True)
    print(seed,cycle,repr(row["plaquette"]),round(row["seconds"],2),flush=True)

def main(target):
    if target%8 or not 8<=target<=2048:
        raise ValueError("Bad cycle limit")
    for name,sha in json.loads((ROOT/"primary_registration.json").read_text())["files"].items():
        if filehash(ROOT/name)!=sha:
            raise ValueError("Files differ from the primary preregistration")
    DEST.mkdir(exist_ok=True)
    with (DEST/"active.lock").open("a") as lock:
        flock(lock,LOCK_EX|LOCK_NB)
        for cycle in range(8,target+1,8):
            for seed in SEEDS:
                one_block(seed,cycle)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--target",type=int,default=2048)
    main(p.parse_args().target)
