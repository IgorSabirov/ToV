"""Independent beta-CDF background check and a gauge-invariant post-release entropy contrast."""
from math import log
import json
import numpy as np,pandas as pd
from scipy.special import betainc
from scipy.interpolate import CubicSpline
from horizon import ROOT,OUT,GAMMA_FINAL,FINAL_A
mix=json.loads((OUT/'mix.json').read_text())['c_comparison']
F=.2/GAMMA_FINAL
a0=1.65e-5
shapes=[[(1.,.23,1.)],[(.36,.16,.5),(1.64,.16,.5)],[(.68,.18,.8),(2.28,.22,.2)]]
rows=[]
for level in (1,2):
    for name,weights in [('ref',(0.,1.,0.)),('mix',(1.-mix,0.,mix))]:
        stem=f'{name}_L{level}_Cl'
        bg=pd.read_csv(OUT/(stem+'_background.csv.gz'))
        a=1/(1+bg.z.to_numpy())
        cdm=bg['(.)rho_cdm'].to_numpy()*a**3
        em=bg['(.)rho_g_twin'].to_numpy()*a**4
        N=(cdm-cdm[0])*a0/(em[0]*F)
        E=(em/em[0]-1+F)/F
        surv=0.;energy=0.
        for w,shape in zip(weights,shapes):
            for center,hw,p in shape:
                left=center-hw;v=np.clip((a/a0-left)/(2*hw),0,1)
                cdf=betainc(3,3,v)
                surv+=w*p*(1-cdf)
                energy+=w*p*(left*cdf+hw*betainc(4,3,v))
        bn=np.max(abs(N-surv));be=np.max(abs(E-energy))
        track=pd.read_csv(OUT/(stem+'_pert.csv.gz'))
        def value(s):return float(CubicSpline(np.log(track.a),s,extrapolate=False)(log(FINAL_A)))
        entropy=.75*value(track.delta_idr-track.delta_ur)
        velocity=value(track.theta_idr-track.theta_ur)
        rows.append((name,level,bn,be,entropy,velocity))
df=pd.DataFrame(rows,columns=['history','grid','max_parent_error','max_emission_error','S_photon_minus_ur','relative_theta_inv_Mpc'])
df.to_csv(ROOT/'results'/'balance.csv',index=False)
assert max(df.max_parent_error.max(),df.max_emission_error.max())<1e-8
print(df.to_string(index=False))
