"""Independent reconstruction on the 64 calibration anchors, with no four-site target."""
from pathlib import Path
import argparse,json
import hashlib
import numpy as np
from graph_test import ROOT

def audit(run):
    baseline=json.loads((ROOT/'orientation_results.json').read_text())
    sizes=0
    for r in baseline['raw_anchors']:
        u=np.load(run/str(r['seed'])/f"links-{r['cycle']:05}.npy",mmap_mode='r',allow_pickle=False)
        if hashlib.sha256(memoryview(u).cast('B')).hexdigest()!=r['raw_sha256']:
            raise ValueError("Raw SHA mismatch")
        t=u[...,0,:,:]
        ell=np.einsum("...ab,...bc,...cd,...da->...",*t,optimize=True)/3
        theta=np.angle(ell)%(2*np.pi)
        label=np.floor(theta/(2*np.pi/3)+.5).astype(int)%3
        offset=np.abs((theta-label*(2*np.pi/3)+np.pi)%(2*np.pi)-np.pi)
        for mask,reference in zip((0.,np.pi/30),r['H6_counts']):
            labels=np.where((ell!=0)&(offset<np.pi/3-mask-1e-12),label,-1)
            same=accepted=0
            for axis in range(3):
                a=np.moveaxis(labels,axis,-1)
                pad=np.concatenate((a,a[...,:5]),axis=-1)
                w=np.lib.stride_tricks.sliding_window_view(pad,6,axis=-1).reshape(-1,6)
                valid=(w>=0).all(axis=1)
                same+=int((valid & (w.max(axis=1)==w.min(axis=1))).sum())
                accepted+=int(valid.sum())
            if [same,accepted]!=reference: raise ValueError("Six-site data mismatch")
            sizes+=1
    return dict(verified_configurations=len(baseline['raw_anchors']),verified_count_pairs=sizes,
                max_integer_discrepancy=0,raw_four_point_target_read=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('run',type=Path)
    result=audit(p.parse_args().run)
    (ROOT/'orientation_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
