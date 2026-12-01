"""Continue the same four L24 chains if the initial registered mixing check fails."""
import concurrent.futures
import json,os,shutil,time
from fcntl import flock,LOCK_EX
from driver import ROOT,RUN,SEEDS,BETA,advance,atomic_json,checkpoint,digest,filehash,lattice,recover,row_path
from diagnostics import summary

def run_seed(seed):
    folder=RUN/str(seed)
    with (folder/'active.lock').open('a') as guard:
        flock(guard,LOCK_EX)
        at,u,state=recover(seed,folder)
        if at<2048: raise RuntimeError("Initial calibration has no final raw checkpoint")
        for cycle in range(at+8,4097,8):
            t=time.monotonic()
            advance(u,state,8)
            sha=digest(u)
            path=row_path(folder,cycle)
            if path.exists():
                r=json.loads(path.read_text())
                if r['source_sha256']!=sha or r['state']!=state.tolist():
                    raise ValueError("Extension replay mismatch")
                continue
            if shutil.disk_usage(folder).free < 1200*1024**2:
                print(seed,"insufficient space for a new verified checkpoint",flush=True)
                return
            row=lattice.measure(u,chain_id=f"pilot164-L24-{seed}",config_id=f"L24-{seed}-{cycle}",
                        sweep=cycle,role="calibration",beta=BETA,seed=seed,start="cold" if seed%2 else "hot",
                        stride=1,source_sha256=sha,verify_gauge=False)
            row.update(state=state.tolist(),seconds=time.monotonic()-t,
                       raw_digest_encoding="C-order uncompressed complex128 little-endian",
                       update="HB3+4OR3",cycle=cycle)
            checkpoint(folder,cycle,u)
            atomic_json(path,row)
            if (cycle-8)%128:
                (folder/f"links-{cycle-8:05}.npy").unlink(missing_ok=True)
            print(seed,cycle,sha[:12],flush=True)

if __name__=='__main__':
    for label in ['registration.json','extension_registration.json']:
        if any(filehash(ROOT/f)!=sha for f,sha in json.loads((ROOT/label).read_text())['files'].items()):
            raise RuntimeError("Version differs from registration")
    while not all(row_path(RUN/str(s),2048).exists() for s in SEEDS):
        time.sleep(40)
    result=summary(RUN,2048)
    if result.get('all_stability_checks'):
        print('archive stability criteria passed at 2048',flush=True)
    else:
        print('2048-cycle diagnostics unresolved; continue same chains to 4096',flush=True)
        with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
            list(pool.map(run_seed,SEEDS))
        atomic_json(ROOT/'extension_diagnostics.json',summary(RUN,4096))
