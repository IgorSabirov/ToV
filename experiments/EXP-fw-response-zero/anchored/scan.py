"""Expected 250-step action under three archive-anchored FW continuations."""
import argparse
import os
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.ndimage import gaussian_filter
from scipy.special import ndtr
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "force_candidate"))
import generator as gen
from archived_lookup import ArchivedLookup, _weights

RS = np.exp(np.linspace(-np.log(1.25), np.log(1.25), 5))
P = gen.Settings(kappa=.3, j=.05, g=.1, water_energy=.25)
KT = gen.KB * P.temperature
MOB = 2. / 535
SIG = np.sqrt(2 * KT * MOB)
BOUNDS = ((-1.6, 1.6), (-.6, .75))


def shift_nodes(axis, table, x):
    """Archive cubic along Qp; linear edge segments join both endpoint values."""
    i = np.clip(np.searchsorted(axis, x)-1, 1, len(axis)-3)
    w = _weights(np.clip((x-axis[i])/(axis[i+1]-axis[i]), 0, 1))
    out = np.einsum('ik,ikj->ij', w, table[i[:, None]+np.arange(-1, 3)])
    for j, mask in ((0, x < axis[1]), (len(axis)-2, x > axis[-2])):
        t = np.clip((x[mask]-axis[j])/(axis[j+1]-axis[j]), 0, 1)
        out[mask] = (1-t[:, None])*table[j]+t[:, None]*table[j+1]
    return out


def tables(data, variant, ri):
    r = RS[ri]
    path = data / 'forcegrid_FW3mode_v3.npz'
    lookup = ArchivedLookup(path)
    q, h = lookup.axes
    x, z = np.meshgrid(q, h, indexing='ij')
    c = gen.electronic(x, z, r, P)
    c1 = gen.electronic(x, z, 1., P)
    with np.load(path) as archive:
        d = {k: archive[k]-c1[k] for k in ('Fp','Fh','ND')}
        if variant == 'B' and ri != 2:
            xfw = -.5 * P.j/P.kappa * (r-1/r)
            s = 2*r/(1+r*r)*(q-xfw)
            d = {k:shift_nodes(q, v, s) for k,v in d.items()}
        fields = [np.asarray(archive[k],float) if ri == 2 else c[k]+d[k] for k in ('Fp','Fh')]
    residual = gen.frozen_residual(x,z,r,P)
    if variant != 'C':
        residual = residual + d['ND']
    lookup.fields = np.stack([*fields,residual],axis=-1)
    return lookup


def interpolation_parts(axis, coord):
    u = (coord-axis[0])/(axis[1]-axis[0])
    mid = np.floor(u).astype(int)
    t = u-mid
    w = np.stack([-t*(t-1)*(t-2)/6,(t+1)*(t-1)*(t-2)/2,
                  -(t+1)*t*(t-2)/2,(t+1)*t*(t-1)/6],axis=-1)
    n = len(axis)-1
    idx = (mid[...,None]+np.arange(-1,3))%(2*n)
    return np.minimum(idx,2*n-idx), w


def mean_reflected(m, lo, hi):
    def correction(d):
        t = d/SIG
        return SIG*np.exp(-.5*t*t)/np.sqrt(2*np.pi)-d*ndtr(-t)
    return m+2*(correction(m-lo)-correction(hi-m))


def propagate(x,h,force):
    xx,hh=np.meshgrid(x,h,indexing='ij')
    mx,mh = xx+MOB*force[...,0],hh+MOB*force[...,1]
    reward=(force[...,0]*(mean_reflected(mx,*BOUNDS[0])-xx)
            +force[...,1]*(mean_reflected(mh,*BOUNDS[1])-hh))/KT
    ix,wx = interpolation_parts(x,mx.ravel())
    ih,wh = interpolation_parts(h,mh.ravel())
    ixh=ix[:,:,None]*len(h)+ih[:,None,:]
    w=wx[:,:,None]*wh[:,None,:]
    count=reward.size
    op=csr_matrix((w.ravel(),ixh.astype(np.int32).ravel(),np.arange(count+1,dtype=np.int32)*16),
                  shape=(count,count))
    v=reward.copy()
    sigma = SIG/np.array([x[1]-x[0],h[1]-h[0]])
    for _ in range(249):
        smooth=gaussian_filter(v,sigma,mode='mirror',truncate=6.)
        v=reward+(op@smooth.ravel()).reshape(reward.shape)
    return v


def path_for(out, variant, ri, dx, u):
    if variant=='B' and ri==2:
        variant='L'
    return out/f'{variant}-{ri}-{dx:g}-{u:g}.npz'


def solve(job):
    data,out,variant,ri,dx,u = job
    dest=path_for(out,variant,ri,dx,u)
    if dest.exists():
        return
    lookup=tables(data,variant,ri)
    x,h=[np.linspace(a,b,round((b-a)/dx)+1) for a,b in BOUNDS]
    xx,hh=np.meshgrid(x,h,indexing='ij')
    residual=lookup.electronic(xx,hh)[...,2]
    f=lookup.electronic(xx-P.detuning_gain*u*residual,hh)[...,:2].copy()
    f[...,0]-=P.spring*xx
    f[...,1]-=P.spring*hh
    v=propagate(x,h,f)
    with np.load(data/'block2D_B22_legA_control_raw.npz') as archive:
        starts=archive['WIN'][:,:,0,:].astype(float)
    q0,h0=starts[...,0], starts[...,1]
    if np.any((q0<x[0])|(q0>x[-1])|(h0<h[0])|(h0>h[-1])):
        raise ValueError('preparations outside the reflecting box')
    wh=CubicSpline(h,np.eye(len(h)),axis=0)(h0).mean(axis=1)
    parents=v@wh.T
    joint=RectBivariateSpline(x,h,v).ev(q0.ravel(),h0.ravel()).reshape(q0.shape)
    tmp=dest.with_suffix('.tmp.npz')
    np.savez(tmp,x=x,parents=parents,joint=joint)
    os.replace(tmp,dest)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    jobs=[]
    for dx,amplitudes in ((.01,(.01,.02,.04)),(.005,(.01,)),(.02,(.01,))):
        for v in 'LBC':
            for ri in (2,0,4,1,3):
                if ri==2 and v=='B':
                    continue
                for s in amplitudes:
                    for u in (s,-s):
                        jobs.append((args.data,args.out,v,ri,dx,u))
    for v in 'LC':
        for u in (0.,.1,.3,1.):
            jobs.append((args.data,args.out,v,2,.01,u))
    with ProcessPoolExecutor(args.workers) as pool:
        fut={pool.submit(solve,j):j for j in jobs}
        for i,task in enumerate(as_completed(fut),1):
            task.result()
            if i%10==0 or i==len(fut):
                print(f'{i}/{len(fut)} solved',flush=True)


if __name__=='__main__':
    main()
