"""Six-site orientation only. Read the calibration inputs, never the four-site response."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from graph_test import ROOT, LOCK, registration

SEEDS=(13501,13502,13503,13504)
CUTS=(0.,float(np.pi/30))

def temporal_trace(u):
    product=u[0,...,0,:,:].copy()
    for t in range(1,u.shape[0]):
        product=product @ u[t,...,0,:,:]
    return product.trace(axis1=-2,axis2=-1)/3

def labels_and_distance(l):
    if l.ndim!=3 or not np.isfinite(l).all():
        raise ValueError("Nonfinite or incorrectly shaped Polyakov field")
    centres=np.exp(2j*np.pi*np.arange(3)/3)
    arc=np.abs(np.angle(l[...,None]*centres.conj()))
    return arc.argmin(axis=-1),arc.min(axis=-1)

def six_counts(l,stride,cut):
    if not 0<=cut<np.pi/3 or stride<1 or any(n%stride or n//stride<6 for n in l.shape):
        raise ValueError("Six distinct physical sites needed")
    labels,distance=labels_and_distance(l)
    accepted=(l!=0)&(distance<np.pi/3-cut-1e-12)
    same=valid=0
    for a in range(3):
        ok=accepted.copy()
        eq=np.ones_like(accepted)
        for j in range(1,6):
            ok &= np.roll(accepted,-stride*j,axis=a)
            eq &= (np.roll(labels,-stride*j,axis=a)==labels)
        valid+=int(ok.sum())
        same+=int((ok&eq).sum())
    return [same,valid]

def collect(run):
    registration()
    plaques=[]
    raw=[]
    for s in SEEDS:
        for cycle in range(2056,4097,8):
            f=run/str(s)/f"sample-{cycle:05}.json"
            record=json.loads(f.read_text())
            if (record['role'],record['seed'],record['cycle'],record['geometry'],record['beta'])!=('calibration',s,cycle,[4,24,24,24],5.69275):
                raise ValueError("Calibration provenance mismatch")
            p=record['plaquette']
            if not np.isfinite(p):
                raise ValueError("Nonfinite plaquette")
            plaques.append([s,cycle,p])
            if cycle%128!=0:
                continue
            links=run/str(s)/f"links-{cycle:05}.npy"
            u=np.load(links,allow_pickle=False,mmap_mode='r')
            if u.shape!=(4,24,24,24,4,3,3) or u.dtype!=np.dtype('<c16') or not u.flags.c_contiguous:
                raise ValueError("Unexpected link layout")
            sha=hashlib.sha256(memoryview(u).cast("B")).hexdigest()
            if sha!=record['source_sha256']:
                raise ValueError(f"Link hash mismatch at {s}:{cycle}")
            l=temporal_trace(u)
            raw.append(dict(seed=s,cycle=cycle,p=p,raw_sha256=sha,
                            H6_counts=[six_counts(l,1,c) for c in CUTS]))
    lo,hi=map(float,np.quantile([x[-1] for x in plaques],[.25,.75],method='linear'))
    if not lo<hi:
        raise ValueError("Coincident cuts")
    assert len(raw)==64 and len(plaques)==1024
    return plaques,raw,lo,hi

def reduce_h6(rows,lo,hi,k):
    groups=[[r for r in rows if r['p']<=lo],[r for r in rows if r['p']>=hi]]
    counts=[np.array([r['H6_counts'][k] for r in g],dtype=np.int64).reshape(-1,2).sum(axis=0).tolist() for g in groups]
    rates=[n/d if d else None for n,d in counts]
    return dict(configurations=[len(g) for g in groups],counts=counts,H6_low_high=rates,
                delta_H6_high_minus_low=None if None in rates else rates[1]-rates[0])

def controls():
    s=np.arange(12)
    l=np.exp(2j*np.pi*(s//6)/3)[:,None,None]*np.ones((1,6,6))
    a=six_counts(l,1,0)
    # Only two longitudinal origins have six equal sectors; the two transverse axes are constant.
    assert a==[(2+24)*36,36*36]
    assert six_counts(l.conj()*np.exp(2j*np.pi/3),1,0)==a
    l[:]=0
    assert six_counts(l,1,0)==[0,0]
    l[:]=np.exp(1j*np.pi/3)
    assert six_counts(l,1,0)==[0,0]

def main(run):
    controls()
    plaques,rows,lo,hi=collect(run)
    result=dict(status="EXPLORATORY_CALIBRATION_ONLY",lock=LOCK,calibration_count=len(plaques),
                input_rows=plaques,thresholds=[lo,hi],order="low, high",raw_anchors=rows,available_primary_heldout=0,
                measurement="H6 only; no D4 evaluated",cuts={})
    for i,cut in enumerate(CUTS):
        result['cuts'][str(cut)]={"pooled":reduce_h6(rows,lo,hi,i),
            "by_seed":{s:reduce_h6([r for r in rows if r['seed']==s],lo,hi,i) for s in SEEDS},
            "omit_one":{s:reduce_h6([r for r in rows if r['seed']!=s],lo,hi,i) for s in SEEDS}}
    ledger = (json.dumps(result, indent=2) + '\n').encode()
    (ROOT / 'orientation_results.json').write_bytes(ledger)
    summary = {k: v for k, v in result.items() if k not in ('raw_anchors', 'input_rows')}
    summary['raw_sample_hashes'] = [
        dict(seed=row['seed'], cycle=row['cycle'], sha256=row['raw_sha256']) for row in rows
    ]
    summary['full_data_sha256'] = hashlib.sha256(ledger).hexdigest()
    (ROOT / 'orientation_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({'thresholds':result['thresholds'],'cuts':result['cuts']},indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('run',type=Path,help="pilot164/run in the 4096 calibration workspace")
    main(p.parse_args().run)
