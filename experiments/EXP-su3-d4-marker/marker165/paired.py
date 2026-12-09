"""Paired block-bootstrap statistics; scientific release and size/power evidence are external inputs."""
import argparse
import hashlib
from itertools import permutations, product
import json
from math import ceil, factorial
from pathlib import Path
import numpy as np
from graph_test import LOCK, registration, partitions, k4
from field_orientation import six_counts, temporal_trace, CUTS

WORDS=np.array(list(product(range(3),repeat=4)))
SHAPES=[(a,b,a,b) for a,b in permutations(range(3),2)]
MASKS=np.array([[(WORDS[:,[j for j in range(4) if mask>>j&1]] ==
                  np.array(shape)[[j for j in range(4) if mask>>j&1]]).all(axis=1)
                 for mask in range(1,16)] for shape in SHAPES],float)
PART=[((-1)**(len(p)-1)*factorial(len(p)-1),
       [sum(1<<j for j in block)-1 for block in p]) for p in partitions(list(range(4)))]

def connected(count):
    probs=count/count.sum(axis=-1,keepdims=True)
    moments=(probs @ MASKS.reshape(90,81).T).reshape(-1,6,15)
    result=np.zeros(len(probs))
    for c,blocks in PART:
        result+=c*np.prod(moments[:,:,blocks],axis=-1).sum(axis=-1)
    return result

def field_row(raw,row):
    """Adapter for archive #164 measurement JSON and its externally released raw links."""
    if row['role']!='heldout' or row['seed'] not in range(13505,13509):
        raise ValueError("Confirmation role or seed mismatch")
    if tuple(raw.shape)!=(*row['geometry'],4,3,3) or raw.dtype!=np.dtype('<c16') or not raw.flags.c_contiguous:
        raise ValueError("Invalid raw link shape or format")
    if hashlib.sha256(memoryview(raw).cast('B')).hexdigest()!=row['source_sha256']:
        raise ValueError("Link digest mismatch")
    ell=temporal_trace(raw)
    cuts=[]
    for cut in CUTS:
        original=[t for t in row['counts_by_cut'] if abs(t['cut_rad']-cut)<1e-12]
        if len(original)!=1:
            raise ValueError("Incorrect four-site mask")
        t=original[0]
        if t['stride']!=2 or tuple(t['shape'])!=tuple(row['geometry'][1:]):
            raise ValueError("The primary field requires stride two on the stated geometry")
        for a in 'xyz':
            cells=np.array(t['axes'][a]['counts'])
            if cells.shape!=(81,) or cells.dtype.kind not in 'iu' or np.any(cells<0) or cells.sum()!=t['axes'][a]['accepted']:
                raise ValueError("Invalid archived four-site counts")
        c=np.sum([t['axes'][a]['counts'] for a in 'xyz'],axis=0)
        h=six_counts(ell,t['stride'],cut)
        cuts.append([*map(int,c),*h])
    return dict(seed=row['seed'],cycle=row['cycle'],p=row['plaquette'],stats=cuts,
                shape=row['geometry'],beta=row['beta'],source_sha256=row['source_sha256'])

def estimate(sums):
    # Last axis = 81 tetragram counts, six-equal count, six-valid count.
    good=(sums[:,:,:81].sum(axis=2)>0).all(axis=1)&(sums[:,:,82]>0).all(axis=1)
    selected=sums[good]
    if not len(selected): return good,np.empty((0,2))
    dh=selected[:,1,81]/selected[:,1,82]-selected[:,0,81]/selected[:,0,82]
    dk=connected(selected[:,1,:81])-connected(selected[:,0,:81])
    return good,np.column_stack((dh,dk))

def bootstrap(rows,limits,block_length,cut=0):
    lower,upper=limits
    if not lower<upper or block_length<1: raise ValueError("Bad cuts or block")
    draws=4000
    rng=np.random.default_rng(13590)
    actual=np.zeros((2,83),np.int64)
    sample=np.zeros((draws,2,83),np.int64)
    occupied=np.zeros(2,int)
    for seed in sorted({r['seed'] for r in rows}):
        group=[r for r in rows if r['seed']==seed]
        if len(group)<2 or not np.all(np.diff([r['cycle'] for r in group])==8):
            raise ValueError("Missing or unordered save")
        blocks=np.zeros((ceil(len(group)/block_length),2,83),np.int64)
        for i,r in enumerate(group):
            vec=np.array(r['stats'][cut])
            if vec.shape!=(83,) or vec.dtype.kind not in 'iu' or np.any(vec<0) or vec[81]>vec[82] or not np.isfinite(r['p']):
                raise ValueError("Invalid sufficient statistics")
            if r['p']<=lower or r['p']>=upper:
                blocks[i//block_length,int(r['p']>=upper)]+=vec
        both=(blocks[:,:,:81].sum(axis=2)>0)&(blocks[:,:,82]>0)
        occupied+=both.sum(axis=0)
        actual+=blocks.sum(axis=0)
        for i in range(0,draws,32):
            n=min(32,draws-i)
            idx=rng.integers(len(blocks),size=(n,len(blocks)))
            sample[i:i+n]+=blocks[idx].sum(axis=1)
    _,point=estimate(actual[None,:,:])
    good,values=estimate(sample)
    return dict(contrast_order=['DeltaH6','D4'],point=point[0].tolist() if len(point) else None,
        intervals=np.quantile(values,[.025,.975],axis=0).T.tolist() if len(values) else None,
        empty_fraction=float(1-good.mean()),occupied_blocks=occupied.tolist(),size=block_length)

def classify(result):
    if (result['empty_fraction']>0.01 or min(result['occupied_blocks'])<20 or result['intervals'] is None):
        return 'INCONCLUSIVE'
    (hl,hu),(dl,du)=result['intervals']
    if hu<0: return 'ORIENTATION_REJECTED'
    if hl<=0: return 'INCONCLUSIVE'
    if dl>.001: return 'BOTH_POSITIVE'
    if du<-.001: return 'OPPOSITE_RESPONSE'
    if dl>=-.001 and du<=.001: return 'PRACTICALLY_NULL_RESPONSE'
    return 'INCONCLUSIVE'

def with_controls(rows,thresholds,block):
    out=[]
    for cut in range(2):
        main=bootstrap(rows,thresholds,block,cut)
        twice=bootstrap(rows,thresholds,block*2,cut)
        omitted={s:bootstrap([r for r in rows if r['seed']!=s],thresholds,block,cut)
                 for s in sorted({r['seed'] for r in rows})}
        out.append({'cut':CUTS[cut],'primary':main,'double_block':twice,'omit_one_chain':omitted,
                    'interval_classification_before_external_checks':classify(main)})
    return {'cuts':out,'release':'Auxiliary statistics only. Apply the #164 diagnostics, registered stability checks and measured power for a verdict.'}

def self_test():
    from collections import Counter
    from fractions import Fraction
    from graph_test import windows
    a,b=(tuple(map(int,s)) for s in registration()['words'].values())
    samples=[]
    for w in (a,b):
        c=Counter(windows(w,4))
        v=np.array([c[tuple(x)] for x in WORDS])
        assert abs(connected(v[None,:])[0]-float(k4(c)))<1e-12
        samples.append([*map(int,v),sum(len(set(t))==1 for t in windows(w,6)),24])
    rows=[dict(seed=s,cycle=i*8,p=0.7 if i%2 else 0.3,stats=[(samples[0] if i%2 else samples[1])]*2)
          for s in range(4) for i in range(1,81)]
    observed=bootstrap(rows,[.4,.6],4)
    assert np.allclose(observed['point'],[1/6,1/12])
    assert classify(observed)=='BOTH_POSITIVE'
    assert classify(bootstrap([{**r,'p':1-r['p']} for r in rows],[.4,.6],4))=='ORIENTATION_REJECTED'
    for d,expected in [([-.04,-.02],'OPPOSITE_RESPONSE'),([-.0003,.0006],'PRACTICALLY_NULL_RESPONSE'),([-.001,.003],'INCONCLUSIVE')]:
        assert classify({**observed,'intervals':[[.02,.03],d]})==expected
    assert classify(bootstrap(rows,[-2,2],4))=='INCONCLUSIVE'
    return {'type':'manufactured software control','observed':observed,'no_heldout_access':True}

def require_release(gate):
    registration()
    if (gate.get('registration_sha256')!=LOCK or gate.get('shape')!=[8,48,48,48] or gate.get('beta')!=6.06239
        or gate.get('calibration_seeds')!=list(range(13501,13505)) or gate.get('heldout_seeds')!=list(range(13505,13509))
        or gate.get('calibration_stable') is not True or gate.get('starts_agree') is not True or gate.get('H6_calibration_oriented') is not True):
        raise ValueError("Primary calibration / H6 orientation has not been released")
    # Freeze length, primary cuts, measured power and underlying audit identifiers before opening any held-out row.
    tau=gate.get('tau_max')
    powers=gate.get('marginal_power',[])
    if (not isinstance(tau,(int,float)) or not np.isfinite(tau) or tau<.5 or gate['burn_saved']<ceil(20*tau)
        or gate['saves_per_chain']<ceil(200*tau) or len(powers)!=2 or not all(.9<=v<=1 for v in powers)
        or gate.get('calibration_audit_id') in ('',None) or gate.get('power_audit_id') in ('',None)
        or not gate['cuts'][0]<gate['cuts'][1]):
        raise ValueError("Missing or insufficient locked pre-unblinding evidence")

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--release',type=Path)
    parser.add_argument('--rows',type=Path,help='Post-burn JSONL serialized by field_row, one geometry')
    parser.add_argument('--manifest',type=Path,help='JSONL entries with metadata and raw .npy paths relative to the manifest')
    args=parser.parse_args()
    if args.self_test:
        print(json.dumps(self_test(),indent=2))
    else:
        if not args.release or bool(args.rows)==bool(args.manifest): parser.error('supply release and either reduced rows or a raw manifest')
        gate=json.loads(args.release.read_text())
        require_release(gate)
        if args.manifest:
            rows=[]
            root=args.manifest.parent
            for line in args.manifest.read_text().splitlines():
                if not line.strip(): continue
                item=json.loads(line)
                meta=json.loads((root/item['metadata']).read_text())
                raw=np.load(root/item['raw'],allow_pickle=False,mmap_mode='r')
                rows.append(field_row(raw,meta))
        else:
            rows=[json.loads(line) for line in args.rows.read_text().splitlines() if line.strip()]
        seeds=set(range(13505,13509))
        if ({r['seed'] for r in rows}!=seeds or any(r['shape']!=gate['shape'] or r['beta']!=gate['beta'] for r in rows)
            or any([r['cycle'] for r in rows if r['seed']==s]!=list(range(8*(gate['burn_saved']+1),8*(gate['burn_saved']+gate['saves_per_chain']+1),8)) for s in seeds)):
            raise ValueError('Confirmation series differ from locked geometry, IDs or post-burn schedule')
        print(json.dumps(with_controls(rows,gate['cuts'],ceil(10*gate['tau_max'])),indent=2))
