"""A second experiment equates the full final curvature field using compensated initial spectra."""
import json,os,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator, CubicSpline
from horizon import OUT,ROOT,BINARY,H,columns,run

dest=ROOT/'results'/'field'
dest.mkdir(exist_ok=True)

def curvature(args):
    name,b,c,level=args
    key=f'{name}_L{level}'
    kv=dict(line.strip().split(' = ',1) for line in (OUT/'B_L1.ini').read_text().splitlines())
    kv.pop('k_output_values')
    kv.update(output='dTk',z_pk=10000,heat_b=b,heat_c=c,**{'extra metric transfer functions':'yes',
        'P_k_max_h/Mpc':1.5,'k_per_decade_for_pk':[0,160,300][level],
        'start_small_k_at_tau_c_over_tau_h':[0,3e-6,1.5e-6][level],'k_per_decade_for_bao':[0,160,300][level], 'k_step_sub':[0,.018,.009][level],
        'perturb_sampling_stepsize':[0,.025,.012][level],'back_integration_stepsize':[0,.002,.001][level],
        'tol_perturb_integration':[0,2e-8,3e-9][level],
        'idm_dr_tight_coupling_trigger_tau_c_over_tau_k':[0,.0001,.000025][level],
        'idm_dr_tight_coupling_trigger_tau_c_over_tau_h':[0,.0001,.000025][level]})
    ini=dest/(key+'.ini')
    ini.write_text(''.join(f'{k} = {v}\n' for k,v in kv.items()))
    with tempfile.TemporaryDirectory() as td:
        path=Path(td)
        (path/'output').mkdir()
        proc=subprocess.run([BINARY,str(ini)],cwd=td,env={**os.environ,'OMP_NUM_THREADS':'1'},stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (dest/(key+'.log')).write_text(proc.stdout)
        if proc.returncode or 'Error' in proc.stdout:raise RuntimeError(proc.stdout[-1800:])
        tk=columns(next(path.rglob('*tk.dat')))
        bg=columns(next(path.rglob('*background.dat'))).sort_values('z')
        rho=bg['(.)rho_tot']
        factor=(rho-bg['(.)rho_lambda'])/(3*(rho+bg['(.)p_tot']))
        f=float(CubicSpline(np.log1p(bg.z),factor)(np.log1p(10000)))
        raw=tk.iloc[:,0].to_numpy()*H
        zz=-tk.eta+f*tk.d_tot
        pd.DataFrame({'k_inv_Mpc':raw,'zeta':zz,'eta':tk.eta,'delta_total':tk.d_tot,'density_factor':f}).to_csv(dest/(key+'_zeta.csv.gz'),index=False)
        return raw,zz.to_numpy()

def experiment(level):
    mix=json.loads((OUT/'mix.json').read_text())['c_comparison']
    labels=[('ref',1,0,level),('mix',0,mix,level)]
    with ThreadPoolExecutor(2) as pool:
        fields=list(pool.map(curvature,labels))
    # Smooth, non-singular compensation. The same positive denominator is used on both branches.
    # k range covers the perturbation domain and CLASS's primordial interpolation margins.
    k=np.geomspace(1e-8,50,16000)
    z=[]
    for raw,zeta in fields:
        v=PchipInterpolator(np.log(raw),zeta)(np.clip(np.log(k),np.log(raw[0]),np.log(raw[-1])))
        z.append(v)
    p0=2.1e-9*(k/.05)**(-.035)
    norm=.5*(z[0]**2+z[1]**2)+1e-6
    jobs=[]
    for i,(name,b,c,_) in enumerate(labels):
        file=dest/f'{name}_L{level}_primordial.dat'
        np.savetxt(file,np.column_stack([k,p0*z[1-i]**2/norm]),fmt='%.16e')
        jobs.append((name,b,c,file))
    def one(data):
        label,b,c,file=data
        return run(label+'_field',b,c,level,angular=True,primordial=file)
    with ThreadPoolExecutor(2) as pool:
        for res in pool.map(one,jobs):print(res,flush=True)
if __name__=='__main__':
    for level in (1,2):experiment(level)
