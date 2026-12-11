"""Re-evaluate the old split with the corrected total matter transfer function."""
import os,sys,json
from types import SimpleNamespace
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from scipy.interpolate import PchipInterpolator
from horizon import ROOT,OUT,BINARY,YHE,run
sys.path.insert(0,str(ROOT.parent/'METRONOME_COSMOLOGICAL_BRIDGE'))
import class_runs
native=os.environ.get('NATIVE_CLASS','/tmp/horizon_class/class')
class_runs.args=SimpleNamespace(patched=BINARY,native=native)
directory=ROOT/'results'/'corrected'
directory.mkdir(exist_ok=True)
class_runs.RAW=directory
jobs=[(r,h,g,'table') for r in ['r01','r05','r10'] for h in ['dual_near','dual_broad'] for g in ['fine','refined']]
jobs.extend(('r05',h,'refined',str(YHE)) for h in ['dual_near','dual_broad'])
spectra=[]
with ThreadPoolExecutor(2) as pool:
    for job,pk,H,Y in pool.map(class_runs.run,jobs):
        spectra.extend([*job,k,p] for k,p in pk)
s=pd.DataFrame(spectra,columns=['r','history','grid','YHe','k','P'])
s.to_csv(directory/'spectra.csv.gz',index=False)
rows=[]
for name,group in s.groupby(['r','history','grid','YHe']):
    p=np.exp(PchipInterpolator(np.log(group.k),np.log(group.P)) (np.log(.2)))
    rows.append([*name,p])
table=pd.DataFrame(rows,columns=['r','history','grid','YHe','P'])
tab=table.pivot(index=['r','grid','YHe'],columns='history',values='P')
tab['contrast_percent']=100*(tab.dual_broad/tab.dual_near-1)
tab.to_csv(directory/'compare.csv')
print(tab,flush=True)
for label,binary in [('LCDM_native',native),('LCDM_patch',BINARY)]:
    run(label,refine=1,baseline=True,external=binary)
for label,b in [('off_A',0.),('off_B',1.)]:
    run(label,b=b,heat=0.,refine=1)
def zero(a,b):
    x,y=[pd.read_csv(OUT/(key+'_L1_pk.csv')).to_numpy() for key in [a,b]]
    assert np.array_equal(x[:,0],y[:,0])
    return float(np.max(np.abs(x[:,1]/y[:,1]-1)))
result={'lcdm_plus_DR_max_rel_P':zero('LCDM_native','LCDM_patch'),'zero_dose_schedule_max_rel_P':zero('off_A','off_B')}
(directory/'nulls.json').write_text(json.dumps(result,indent=2))
print(result)
