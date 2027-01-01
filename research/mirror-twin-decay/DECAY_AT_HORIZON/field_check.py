"""With the coarser spectra frozen, check both independently refined curvature transfers on a dense k grid."""
import numpy as np,pandas as pd
from scipy.interpolate import PchipInterpolator
from horizon import ROOT
out=ROOT/'results'/'field'
profiles=[pd.read_csv(out/f'{n}_L2_zeta.csv.gz') for n in ['ref','mix']]
k=np.geomspace(max(p.k_inv_Mpc.min() for p in profiles),min(p.k_inv_Mpc.max() for p in profiles),12000)
z=[PchipInterpolator(np.log(p.k_inv_Mpc),p.zeta)(np.log(k)) for p in profiles]
ps=[np.loadtxt(out/f'{n}_L1_primordial.dat').T for n in ['ref','mix']]
v=[np.exp(PchipInterpolator(np.log(vk),np.log(p))(np.log(k))) for vk,p in ps]
e=z[1]/z[0]*np.sqrt(v[1]/v[0])-1
rows=[]
for hi in [.2696,.4,.6,k.max()]:
    sel=k<=hi
    j=np.argmax(abs(e[sel]))
    rows.append([k[0],hi,sel.sum(),np.max(abs(e[sel])),np.sqrt(np.mean(e[sel]**2)),k[j]])
df=pd.DataFrame(rows,columns=['kmin_inv_Mpc','kmax_inv_Mpc','points','max_relative_residual','rms_relative_residual','k_at_max'])
df.to_csv(out/'cross_grid_check.csv',index=False)
print(df.to_string(index=False))
