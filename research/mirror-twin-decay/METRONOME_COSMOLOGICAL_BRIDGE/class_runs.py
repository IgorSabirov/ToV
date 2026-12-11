"""Run native and independently patched class_twin on equal final energy endpoints."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
FRACTIONS=pd.read_csv(OUT/'partition.csv').set_index('history').photon_fraction.to_dict()
ZCHECK=np.array([0.,1.,10.,100.,1000.,1e4,1e5,1e6,1e7])
RAW=OUT/'class_inputs_logs'
RAW.mkdir(exist_ok=True)


def run(job):
    r, history, grid, he=job
    stem=f'{r}_{history}_{grid}_{he}'
    original=(ROOT/'inputs'/f'{r}.ini').read_text()
    kv={k.strip():v.strip() for k,v in (line.split('=',1) for line in original.splitlines() if '=' in line)}
    kv.pop('k_output_values')
    kv['write thermodynamics']='no'
    kv['output']='mPk'
    kv['background_verbose']='1'
    # Change the two wave-number sampling controls for the refinement run.
    if grid=='refined':
        kv.update(k_per_decade_for_pk='100', k_step_sub='0.0125')
    if history!='native':
        kv['twin_photon_fraction']=format(FRACTIONS[history],'.17g')
    if he!='table':
        kv['YHe_twin']=he
    content=''.join(f'{k} = {v}\n' for k,v in kv.items())
    config=RAW/f'{stem}.ini'
    config.write_text(content)
    with TemporaryDirectory(prefix='endpoint-') as temp:
        cwd=Path(temp)
        (cwd/'output').mkdir()
        binary=args.native if history=='native' else args.patched
        proc=subprocess.run([binary,config],cwd=cwd,env={**os.environ,'OMP_NUM_THREADS':'1'},
                            text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (RAW/f'{stem}.log').write_text(proc.stdout)
        if proc.returncode or 'Error' in proc.stdout:
            raise RuntimeError(f'{stem}: {proc.stdout[-1900:]}')
        pkfile=next((cwd/'output').glob('*pk.dat'))
        pk=np.loadtxt(pkfile)
        bgfile=next((cwd/'output').glob('*background.dat'))
        with bgfile.open() as f:
            for line in f:
                if 'H [1/Mpc]' in line:
                    header=re.findall(r'\d+:([^\n]*?)(?=\s+\d+:|\s*$)',line)
                    break
            else:
                raise ValueError('background header not found')
        iz=header.index('z')
        ih=header.index('H [1/Mpc]')
        z,H=np.loadtxt(bgfile,usecols=[iz,ih],unpack=True)
        order=np.argsort(z)
        H=PchipInterpolator(np.log1p(z[order]),np.log(H[order]))(np.log1p(ZCHECK))
        yhe=re.search(r'Y_He_twin=([.0-9]+)',proc.stdout)
        return job, pk, np.exp(H), yhe.group(1) if yhe else kv['YHe_twin']


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--native',type=lambda x:str(Path(x).resolve()),required=True)
    parser.add_argument('--patched',type=lambda x:str(Path(x).resolve()),required=True)
    parser.add_argument('--jobs',type=int,default=3)
    args=parser.parse_args()
    jobs=[(r,h,'fine','table') for r in ['r01','r05','r10'] for h in ['native',*FRACTIONS]]
    jobs += [(r,h,'refined','table') for r in ['r01','r05','r10'] for h in ['native','near','late','dual_near','dual_broad']]
    jobs += [('r05','near','fine',y) for y in ['0.60','0.68']]
    spectra,background,metrics=[],[],[]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for (r,h,grid,he),pk,H,Y in pool.map(run,jobs):
            spectra.extend((r,h,grid,he,k,p) for k,p in pk)
            background.extend((r,h,grid,he,z,val) for z,val in zip(ZCHECK,H))
            ks=[.02,.1,.2,.5,1.]
            assert pk[0,0]<=min(ks) and pk[-1,0]>=max(ks)
            interp=PchipInterpolator(np.log(pk[:,0]),np.log(pk[:,1]))
            for k,p in zip(ks,np.exp(interp(np.log(ks)))):
                metrics.append([r,h,grid,he,Y,k,p])
    tags=['r','history','grid','helium']
    pd.DataFrame(spectra,columns=tags+['k_h_Mpc','P_Mpc_h3']).to_csv(OUT/'class_spectra.csv.gz',index=False)
    pd.DataFrame(background,columns=tags+['z','H_inv_Mpc']).to_csv(OUT/'class_background.csv',index=False)
    dat=pd.DataFrame(metrics,columns=tags+['YHe_log','k_h_Mpc','P_Mpc_h3'])
    base=dat[dat.history=='native'].set_index(['r','grid','k_h_Mpc']).P_Mpc_h3.rename('P_native')
    dat=dat.join(base,on=['r','grid','k_h_Mpc'])
    dat['delta_pct']=100*(dat.P_Mpc_h3/dat.P_native-1)
    dat.to_csv(OUT/'class_effects.csv',index=False)
    print(dat[(dat.k_h_Mpc==.2)&(dat.grid=='fine')].to_string(index=False))
