"""Run one frozen GitHub stage. Calibration and confirmation use disjoint seeds."""
import argparse
import ctypes
import hashlib
import json
import os
import platform
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

import numpy as np
import scipy
from analyze import analyze, zero_components
from model import P_AXIS, H_AXIS, X, U, SETTINGS, SIG, KT, fields, interpolate, spectral
from reach import run as reach_control

HERE = Path(__file__).resolve().parent
SEEDS = {'calibration': 290071, 'main': 290072, 'precision': 290073}


def native(temp):
    library = Path(temp) / 'paths.so'
    subprocess.run(['cc','-O3','-ffp-contract=off','-std=c11','-shared','-fPIC',
                    str(HERE/'paths.c'),'-lm','-o',str(library)],check=True)
    fn = ctypes.CDLL(str(library)).path_means
    arr = np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes = [arr,arr,ctypes.c_int,arr,ctypes.c_int,arr,arr,ctypes.c_int,arr]
    fn.restype = None
    return fn


def software_checks(fn,table):
    noise=np.random.default_rng(909).standard_normal((2,250,2))
    x=np.array([1.59])
    hstart=np.array([.745,-.595])
    u=np.array([.14])
    calc=np.empty((1,1))
    fn(table,x,1,u,1,noise,hstart,2,calc)
    p=np.repeat(x,2); h=hstart.copy(); act=np.zeros(2)
    for step in range(250):
        f=interpolate(table,p,h)
        fp,fh=f[:,0]+u[0]*f[:,2],f[:,1]+u[0]*f[:,3]
        pp=p+2*fp/535+SIG*noise[:,step,0]
        hh=h+2*fh/535+SIG*noise[:,step,1]
        pp=np.where(pp>1.6,3.2-pp,pp)
        pp=np.where(pp< -1.6,-3.2-pp,pp)
        hh=np.where(hh>.75,1.5-hh,hh)
        hh=np.where(hh< -.6,-1.2-hh,hh)
        act+=(fp*(pp-p)+fh*(hh-h))/KT
        p,h=pp,hh
    err=float(abs(calc.item()-act.mean()))
    assert err<1e-9
    z=zero_components(X,X-.123,X-.123)
    assert len(z)==1 and abs(z[0]['interval'][0]-.123)<1e-12
    assert zero_components(X,X*0+1,X*0+2)==[]
    return err


def write_json(path,data):
    path.write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+'\n')


def run(phase, out):
    start=perf_counter()
    out.mkdir(parents=True,exist_ok=False)
    n={'calibration':2, 'main':32, 'precision':256}[phase]
    tables=[fields(l)[0] for l in SETTINGS]
    roots=[spectral(l) for l in SETTINGS]
    pilot_time=[]
    actions=np.empty((n,len(SETTINGS),len(X),len(U)))
    with tempfile.TemporaryDirectory() as temp:
        fn=native(temp)
        err=software_checks(fn,tables[1])
        for k in range(n):
            since=perf_counter()
            rng=np.random.default_rng(np.random.SeedSequence([SEEDS[phase],k]))
            eps=rng.standard_normal((32,250,2))
            noise=np.ascontiguousarray(np.concatenate([eps,-eps]))
            h=rng.uniform(-.2,.2,32)
            starts=np.r_[h,-h]
            for j,table in enumerate(tables):
                fn(table,X,len(X),U,len(U),noise,starts,len(starts),actions[k,j])
            pilot_time.append(perf_counter()-since)
    assert np.isfinite(actions).all()
    then=perf_counter()
    extras={}
    if phase!='precision':
        reach,dist,s0=reach_control(SEEDS[phase]+1000)
        extras=dict(reach_distances=dist,reach_s0=s0)
    reach_time=perf_counter()-then
    np.savez_compressed(out/'blocks.npz',actions=actions,setting=SETTINGS,x=X,u=U,
                        **extras)
    result=dict(phase=phase,seed=SEEDS[phase],n_blocks=n,paths_per_block=64,
                shapes=list(actions.shape),steps=250,spectral=roots,scalar_error=err,
                grid_shape=[len(P_AXIS),len(H_AXIS)],block_seconds=pilot_time,
                reach_seconds=reach_time, archive_dynamics_recovered=False,
                environment=dict(system=platform.platform(),machine=platform.machine(),
                    cpu=next((s.split(':',1)[1].strip() for s in Path('/proc/cpuinfo').read_text().splitlines()
                              if s.startswith('model name')),platform.processor()),
                    python=platform.python_version(), numpy=np.__version__,scipy=scipy.__version__,
                    compiler=subprocess.check_output(['cc','--version'],text=True).splitlines()[0]),
                execution=dict(sha=os.environ.get('GITHUB_SHA'),run_id=os.environ.get('GITHUB_RUN_ID'),
                               command=f'python run.py {phase} OUTPUT'),
                raw_sha256=hashlib.sha256((out/'blocks.npz').read_bytes()).hexdigest())
    if phase!='calibration':
        result.update(analyze(actions))
    if phase=='main':
        result['reach']=reach
    result['seconds']=perf_counter()-start
    if phase=='calibration':
        overhead=result['seconds']-sum(pilot_time)
        result['forecast']=[max(0.1,.65*(overhead+32*min(pilot_time))),
                                  1.65*(overhead+32*max(pilot_time))]
        result['forecast_centre']=overhead+32*np.mean(pilot_time)
    write_json(out/'result.json',result)
    print('FW_RESULT '+json.dumps(result,allow_nan=False),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('phase',choices=SEEDS)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    run(args.phase,args.output)
