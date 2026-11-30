"""Track crossings, quantify preparation uncertainty and compare archive controls."""
import argparse
import hashlib
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from scan import Path, RS, P, gen, path_for, tables

SCALE=P.kappa/P.j


def spectral(r):
    bright,dark=gen.frame(r)
    def mat(x):
        return gen.operator(x,.1,r,P)[0]
    q=brentq(lambda x:bright@mat(x)@dark,-1.6,1.6)
    def weight(x):
        _,v=np.linalg.eigh(mat(x))
        k=np.argmax(abs(dark@v))
        return float(v[2,k]**2)
    return dict(r=r,y=SCALE*q,analytic=-(r-1/r)/2,water=weight(q),
                water_at_offset_minus=weight(q-.005),water_at_offset_plus=weight(q+.005))


def crossings(y,values):
    spline=CubicSpline(y,values,extrapolate=False)
    root=spline.roots(extrapolate=False)
    root=root[np.abs(root)<=7.2]
    return root, np.sign(spline(root,1))


def branch(sets):
    # Resolve base by the predetermined rule and keep the same orientation in both directions.
    base,ori=sets[2]
    result=np.full(5,np.nan)
    if not len(base):
        return result
    k=int(np.argmin(abs(base)))
    if np.count_nonzero(np.isclose(abs(base),abs(base[k]),atol=1e-10,rtol=0))>1 or ori[k]==0:
        return result
    result[2]=base[k]
    sign=ori[k]
    others=np.delete(base,k)
    jump=np.min(abs(others-base[k]))/2 if len(others) else np.inf
    for steps in ((1,0),(3,4)):
        prev=2
        for i in steps:
            candidates=sets[i][0][sets[i][1]==sign]
            old_candidates=sets[prev][0][sets[prev][1]==sign]
            if not len(candidates):
                break
            dist=abs(candidates-result[prev])
            idx=np.argmin(dist)
            if np.count_nonzero(np.isclose(dist,dist[idx],atol=1e-10,rtol=0))>1:
                break
            best=candidates[idx]
            revdist=abs(old_candidates-best)
            if (revdist.min() < dist[idx]-1e-10 or dist[idx]>jump or
                np.count_nonzero(np.isclose(revdist,revdist.min(),atol=1e-10,rtol=0))>1):
                break
            result[i]=best
            prev=i
    return result


def get_profiles(cache,model,dx,s):
    out=[]
    for i in range(5):
        with (np.load(path_for(cache,model,i,dx,s)) as a,
              np.load(path_for(cache,model,i,dx,-s)) as b):
            y=a['x']*SCALE
            m=(a['parents']-b['parents'])/(2*s)
        out.append(m)
    return y,out


def summarize(data,cache,out):
    specs=[spectral(r) for r in RS]
    fw=np.array([row['y'] for row in specs])
    all_results={}
    file_names=['forcegrid_FW3mode_v3','forcegrid_fixed','block2D_B22_legA_control_raw',
                'block24_chiA','block2D_B23_leg3','block2D_B23_leg4']
    sha={n:hashlib.sha256((data/(n+'.npz')).read_bytes()).hexdigest() for n in file_names}
    weights=np.random.default_rng(2411308).multinomial(300,[1/300]*300,size=2000).T/300
    target_y=np.linspace(-7.2,7.2,1441)
    for model in 'LBC':
        result={}
        for dx,s in ((.02,.01),(.01,.04),(.01,.02),(.01,.01),(.005,.01)):
            y,profiles=get_profiles(cache,model,dx,s)
            sets=[crossings(y,p.mean(1)) for p in profiles]
            track=branch(sets)
            result[f'{dx:g}/{s:g}']=dict(roots=[rr.tolist() for rr,_ in sets],
                                        tracked=track.tolist())
        dense=np.array([CubicSpline(y,p.mean(1))(target_y) for p in profiles]).T
        np.savetxt(out/f'profile-{model}.csv',np.c_[target_y,dense],fmt='%.9g',delimiter=',',
                   header=','.join(['y']+[f'r={r:.8g}' for r in RS]),comments='')
        curves=[p@weights for p in profiles]
        samples=np.asarray([branch([crossings(y,c[:,i]) for c in curves])
                            for i in range(weights.shape[1])])
        fail=~np.isfinite(samples).all(1)
        base_switch=np.isfinite(samples[:,2]) & (abs(samples[:,2]-track[2]) >
                    .5*min((abs(v-track[2]) for v in sets[2][0] if abs(v-track[2])>1e-8),default=np.inf))
        good=~(fail|base_switch)
        def measure(a):
            e=a[..., [0,2,4]]-fw[[0,2,4]]
            move=a[..., [0,4]]-a[...,2,None]
            return np.concatenate([e,move,move-fw[[0,4]]+fw[2]],axis=-1)
        point=measure(track)
        # Invalid branch draws are assigned infinite joint error rather than silently omitted.
        vals=measure(samples[good])
        se=vals.std(axis=0,ddof=1)
        maxerr=np.full(len(samples),np.inf)
        maxerr[good]=np.max(abs(vals-point)/np.maximum(se,1e-15),axis=1)
        critical=np.quantile(maxerr,.95,method='higher')
        intervals=np.c_[point-critical*se,point+critical*se] if np.isfinite(critical) else None
        result['bootstrap']=dict(replicates=2000,unresolved=int(fail.sum()),base_switch=int(base_switch.sum()),
                                 quantile=float(critical) if np.isfinite(critical) else None,
                                 names=['e_low','e_base','e_high','move_low','move_high','D_low','D_high'],
                                 point=point.tolist(),intervals=intervals.tolist() if intervals is not None else None)
        all_results[model]=result
    with np.load(data/'block2D_B22_legA_control_raw.npz') as a:
        absq=abs(a['WIN'][:,:,0,0])
    mask=[np.ones_like(absq,bool),absq<.15,absq>.6]
    ctrl={}
    for v in 'LC':
        with np.load(path_for(cache,v,2,.01,0.)) as a:
            orig=a['joint']
        for u in (.1,.3,1.):
            with np.load(path_for(cache,v,2,.01,u)) as b:
                d=b['joint']-orig
            ctrl[f'{v}/{u:g}']=[float(d[m].mean()) for m in mask]
    with np.load(data/'block24_chiA.npz') as a:
        archive24=dict(zip(map(str,a['rhos']),a['dAs'].tolist()))
    b23={}
    for leg,pairs in [('3',['det','g']),('4',['fw','of'])]:
        with np.load(data/f'block2D_B23_leg{leg}.npz') as a:
            for pair in pairs:
                b23[pair]=float((a[pair+'_on']-a[pair+'_off']).mean())
    with np.load(data/'forcegrid_FW3mode_v3.npz') as a:
        base=np.stack([a['Fp'],a['Fh']],axis=-1)
    anchors={v:float(abs(tables(data,v,2).fields[...,:2]-base).max()) for v in 'LBC'}
    payload=dict(sha256=sha,spectrum=specs,results=all_results,archive_baseline_max_abs=anchors,
                 start_counts=[int(m.sum()) for m in mask],control_fields=['all','inside','outside'],
                 controls=ctrl,archive24=archive24,archive23=b23)
    (out/'scan-result.json').write_text(json.dumps(payload,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('data','cache','out'):
        p.add_argument(name,type=Path)
    args=p.parse_args()
    summarize(args.data,args.cache,args.out)
