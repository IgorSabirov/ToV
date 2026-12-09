"""Local calibration on the first registered lattice. No held-out interface."""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "verify_pr24/full_run/software"))
from r135 import lattice

KERNEL = ctypes.CDLL(str(ROOT / "kernel.so"))
PTR = ctypes.c_void_p
KERNEL.advance.argtypes = [PTR, ctypes.c_int, ctypes.c_int, ctypes.c_double, PTR, ctypes.c_int, ctypes.c_int]
KERNEL.advance.restype = None
GEOMETRY = (4, 24, 24, 24)
BETA = 5.69275
SEEDS = (13501, 13502, 13503, 13504)
RUN = ROOT / "run"

def filehash(path):
    return hashlib.file_digest(path.open("rb"), "sha256").hexdigest()

def initial(seed, shape):
    # Initial field and transitions have disjoint SeedSequence spawn keys per seed.
    init, transition = np.random.SeedSequence(seed).spawn(2)
    start = "cold" if seed % 2 else "hot"
    links = lattice.initial_links(shape, start, np.random.Generator(np.random.PCG64(init)))
    return np.ascontiguousarray(links), transition.generate_state(4, dtype=np.uint64)

def advance(field, state, cycles, mode=0, beta=BETA):
    nt, ns, ny, nz = field.shape[:4]
    if (ns, ns) != (ny, nz) or not field.flags.c_contiguous or field.dtype != np.complex128:
        raise ValueError("Unsupported field layout")
    if state.shape != (4,) or state.dtype != np.uint64 or not state.flags.c_contiguous or not state.any():
        raise ValueError("Invalid RNG state")
    KERNEL.advance(field.ctypes.data, nt, ns, beta, state.ctypes.data, cycles, mode)

def digest(field):
    return hashlib.sha256(memoryview(field).cast("B")).hexdigest()

def atomic_json(path, item):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as f:
        json.dump(item, f, sort_keys=True, separators=(",",":"), allow_nan=False)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)

def checkpoint(folder, cycle, field):
    path = folder / f"links-{cycle:05}.npy"
    tmp = path.with_suffix(".tmp")
    with tmp.open("wb") as f:
        np.save(f, field, allow_pickle=False)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)

def row_path(folder, cycle):
    return folder / f"sample-{cycle:05}.json"

def recover(seed, folder):
    # A checkpoint commits when its sample JSON exists and binds the exact raw bytes.
    for path in sorted(folder.glob("links-*.npy"), reverse=True):
        cycle = int(path.stem.split("-")[1])
        if row_path(folder, cycle).is_file():
            row = json.loads(row_path(folder, cycle).read_text())
            field = np.load(path, allow_pickle=False)
            if digest(field) != row["source_sha256"]:
                raise RuntimeError(f"Corrupt checkpoint {path}")
            return cycle, field, np.array(row["state"], dtype=np.uint64)
    links, state = initial(seed, GEOMETRY)
    return 0, links, state

def run(seed, target):
    from fcntl import flock, LOCK_EX, LOCK_NB
    if seed not in SEEDS or target % 8 or not 8 <= target <= 2048:
        raise ValueError("Unregistered chain or cycle bound")
    plan=json.loads((ROOT/"registration.json").read_text())
    if any(filehash(ROOT / filename) != sha for filename, sha in plan["files"].items()):
        raise RuntimeError("The launch code differs from registration")
    folder = RUN / str(seed)
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "active.lock").open("a") as lock:
        flock(lock, LOCK_EX | LOCK_NB)
        start, field, state = recover(seed, folder)
        print(seed, "resume", start, "target", target, flush=True)
        for cycle in range(start+8, target+1, 8):
            t0 = time.monotonic()
            advance(field, state, 8)
            sha = digest(field)
            path = row_path(folder, cycle)
            if path.exists():
                prior = json.loads(path.read_text())
                if prior["source_sha256"] != sha or prior["state"] != state.tolist():
                    raise RuntimeError("Deterministic replay differs")
                continue
            row = lattice.measure(field, chain_id=f"pilot164-L24-{seed}", config_id=f"L24-{seed}-{cycle}",
                        sweep=cycle, role="calibration", beta=BETA, seed=seed,
                        start="cold" if seed%2 else "hot", stride=1,
                        source_sha256=sha, verify_gauge=(cycle==8))
            row.update(state=state.tolist(), seconds=time.monotonic()-t0,
                       raw_digest_encoding="C-order uncompressed complex128 little-endian",
                       update="HB3+4OR3", cycle=cycle)
            checkpoint(folder, cycle, field)
            atomic_json(path, row)
            # Promote sample 8 and all 128-cycle anchors to permanent raw checkpoints.
            # All other sampled raw fields are replayable from the preceding anchor.
            prev = cycle-8
            if prev>8 and prev%128:
                (folder/f"links-{prev:05}.npy").unlink(missing_ok=True)
            print(seed, cycle, f'{row["plaquette"]:.9f}', f'{row["seconds"]:.3f}', sha[:12], flush=True)

if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("seed",type=int,choices=SEEDS)
    p.add_argument("--target",type=int,default=2048)
    args=p.parse_args()
    run(args.seed,args.target)
