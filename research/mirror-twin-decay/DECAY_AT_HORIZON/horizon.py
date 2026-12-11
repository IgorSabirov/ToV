"""Paired Einstein–Boltzmann runs with a rest-frame photon source, all times in Mpc/c within CLASS."""
import os, re, subprocess, tempfile, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator, CubicSpline

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'/'horizon'
OUT.mkdir(parents=True,exist_ok=True)
BINARY=os.environ.get('HORIZON_CLASS','/tmp/cosmo_decay/class')
WAVES=[.05,.10,.15,.20,.25,.30,.40]
K=.2
H=.674
FINAL_A=1/10001.
BASE={k.strip():v.strip() for k,v in (l.split('=',1) for l in (ROOT/'base.ini').read_text().splitlines() if '=' in l)}
NU=3*(7/8)*(4/11)**(4/3)
GAMMA_FINAL=.8/(1+NU)+.2
DELTA=float(BASE['Delta_N_twin'])
HE=np.loadtxt(ROOT/'helium_q7.csv',delimiter=',',skiprows=1)
YHE=float(CubicSpline(HE[:,0],HE[:,1])(.8*DELTA))
def columns(f):
    lines=[]
    with f.open() as stream:
        for ln in stream:
            if not ln.startswith('#'): break
            if '1:' in ln: lines=re.findall(r'\d+:(.+?)(?=\s+\d+:|\s*$)',ln)
    return pd.DataFrame(np.loadtxt(f),columns=lines)

def run(label,b=0.,c=0.,refine=0,angular=False,heat=.2/GAMMA_FINAL,he=YHE,baseline=False,external=None,primordial=None,scale=1.65e-5):
    name=f'{label}_L{refine}'+('_Cl' if angular else '')
    kv=BASE.copy()
    kv.update({'output':'tCl,pCl,mPk' if angular else 'mPk','l_max_scalars':2000,
        'root':'out_','write thermodynamics':'no','write background':'yes','format':'class',
        'k_step_sub':[.025,.018,.010][refine],'k_per_decade_for_pk':[60,80,120][refine],'P_k_max_h/Mpc':.6, 'k_output_values':','.join(str(k*H) for k in (WAVES if angular else [K])),
        'start_small_k_at_tau_c_over_tau_h':[4e-6,3e-6,1.5e-6][refine]*(scale/1.65e-5),
        'heat_fraction':heat,'heat_scale':scale,'heat_b':b,'heat_c':c,
        'twin_photon_fraction':GAMMA_FINAL,'YHe_twin':he,'background_verbose':1,
        'tol_perturb_integration':[2e-7,2e-8,3e-9][refine],
        'back_integration_stepsize':[.005,.002,.001][refine],
        'idm_dr_tight_coupling_trigger_tau_c_over_tau_k':[.001,.0001,.000025][refine],
        'idm_dr_tight_coupling_trigger_tau_c_over_tau_h':[.001,.0001,.000025][refine]})
    if primordial is not None:
        kv.pop('n_s'); kv.pop('A_s')
        kv['P_k_ini type']='external_Pk'
        kv['command']='cat primordial.dat'
    if baseline:
        for key in ['heat_b','heat_c','heat_scale','heat_fraction','twin_photon_fraction']:
            kv.pop(key)
        for key in ['r_all_twin','Delta_N_twin','ratio_vev_twin','YHe_twin','alpha_idm_dr','nindex_idm_dr']:
            kv.pop(key)
        kv.update(N_ur=3.245282515443697,r_all_twin=0,ratio_vev_twin=0,Delta_N_twin=0)
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        (tmp/'output').mkdir()
        if primordial is not None:
            (tmp/'primordial.dat').write_bytes(primordial.read_bytes())
        cfg=tmp/'in.ini'
        cfg.write_text(''.join(f'{k} = {v}\n' for k,v in kv.items()))
        (OUT/(name+'.ini')).write_text(cfg.read_text())
        proc=subprocess.run([external or BINARY,str(cfg)],cwd=tmp,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env={**os.environ,'OMP_NUM_THREADS':'1'})
        (OUT/(name+'.log')).write_text(proc.stdout)
        if proc.returncode or 'Error' in proc.stdout:
            raise RuntimeError(proc.stdout[-2200:])
        pkfile=next(tmp.rglob('*pk.dat'))
        pk=np.loadtxt(pkfile)
        pd.DataFrame(pk,columns=['k','P']).to_csv(OUT/(name+'_pk.csv'),index=False)
        pp=float(np.exp(PchipInterpolator(np.log(pk[:,0]),np.log(pk[:,1]))(np.log(K))))
        if angular:
            cl=columns(next(tmp.rglob('*cl.dat')))
            cl.to_csv(OUT/(name+'_cl.csv.gz'),index=False)
        if baseline:
            return dict(label=label,Pk=pp)
        bg=columns(next(tmp.rglob('*background.dat'))).sort_values('z')
        a=1/(1+bg.z.to_numpy())
        hk=bg['H [1/Mpc]'].to_numpy()*a
        mask=(a<.001)&(a>1e-7)
        az=PchipInterpolator(np.log(hk[mask]),np.log(a[mask]))
        aa=float(np.exp(az(np.log(K*H))))
        get_z=lambda col,red:float(PchipInterpolator(np.log1p(bg.z),bg[col])(np.log1p(red)))
        zz=1/aa-1
        zsec=get_z('proper time [Gyr]',zz)*31557600e9
        names=[i for i in bg.columns if 'twin' in i or 'cdm' in i]
        cols=['z','H [1/Mpc]','proper time [Gyr]',*names]
        bg[cols].iloc[::8].to_csv(OUT/(name+'_background.csv.gz'),index=False)
        transfers=[]
        for f in sorted(tmp.rglob('*perturbations_k*_s.dat')):
            with f.open() as stream:
                k=float(re.search(r'k = ([0-9.eE+-]+)',stream.readline()).group(1))/H
            track=columns(f).drop_duplicates('a').sort_values('a')
            assert track.a.min()<FINAL_A<track.a.max()
            after=CubicSpline(np.log(track.a),track[['zeta_uniform','phi','delta_g']].values,extrapolate=False)(np.log(FINAL_A))
            transfers.append([k,*after,track.a.min()])
            if abs(k-K)<1e-8:
                tp=track
        pd.DataFrame(transfers,columns=['k_h_Mpc','zeta_f','phi_f','delta_g_f','a_first']).to_csv(OUT/(name+'_transfer.csv'),index=False)
        good=tp.a.between(1e-8,.0006)
        tp[good].to_csv(OUT/(name+'_pert.csv.gz'),index=False)
        def obs(col,aa):
            return float(CubicSpline(np.log(tp.a),tp[col],extrapolate=False)(np.log(aa)))
        result=dict(label=label,b=b,c=c,grid=refine,heat=heat,z_entry=zz,t_entry_s=zsec,
            zeta_final=obs('zeta_uniform',FINAL_A),zeta_early=obs('zeta_uniform',2e-6),
            phi_final=obs('phi',FINAL_A),delta_g_final=obs('delta_g',FINAL_A),
            Pk=pp,therm_helium=he)
        (OUT/(name+'.json')).write_text(json.dumps(result,indent=2))
        return result
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:
        jobs=[pool.submit(run,label,b,c,1) for label,b,c in [('A',0,0),('B',1,0),('C',0,1)]]
        for j in jobs:print(j.result())
