"""Spectral differences at fixed composition, pivot curvature and full-field projection."""
from pathlib import Path
import pandas as pd, numpy as np, json
from scipy.interpolate import PchipInterpolator
from scipy.integrate import simpson
from horizon import ROOT,OUT,H
raw=ROOT/'results'
def obs(name):return json.loads((OUT/(name+'.json')).read_text())
def smooth_power(name,k):
    frame=pd.read_csv(OUT/(name+'_pk.csv'))
    return np.exp(PchipInterpolator(np.log(frame.k),np.log(frame.P),extrapolate=False)(np.log(k)))
def records():
    summary=[];ks=[];bands=[]
    for kind in ['pivot','field']:
        for level in (1,2):
            names=[n+('_field' if kind=='field' else '')+f'_L{level}_Cl' for n in ['ref','mix']]
            a,b=map(obs,names)
            spec=[pd.read_csv(OUT/(n+'_cl.csv.gz')) for n in names]
            for lo,hi in [(30,299),(300,799),(800,1499),(1500,2000)]:
                cut=spec[0].l.between(lo,hi)
                weight=2*spec[0].l[cut]+1
                pp=[s.loc[cut,['TT','EE']].multiply(weight,axis=0).sum() for s in spec]
                diff=100*(pp[1]/pp[0]-1)
                bands.append([kind,level,lo,hi,*diff])
            ta,tb=[pd.read_csv(OUT/(n+'_transfer.csv')) for n in names]
            k=ta.k_h_Mpc
            za,zb=ta.zeta_f.to_numpy(),tb.zeta_f.to_numpy()
            # Verify fitted spectra on independently output modes, excluding reconstruction from dTk.
            ratio=zb/za
            if kind=='field':
                pa,pb=[np.loadtxt(raw/'field'/f'{n}_L{level}_primordial.dat').T for n in ['ref','mix']]
                eval_power=lambda p:np.exp(PchipInterpolator(np.log(p[0]),np.log(p[1]))(np.log(k*H)))
                ratio=ratio*np.sqrt(eval_power(pb)/eval_power(pa))
            pr=smooth_power(names[1],k)/smooth_power(names[0],k)
            for kval,pt,rt,pair in zip(k,pr,ratio,zb/za):
                ks.append([kind,level,kval,100*(pt-1),rt-1,pair-1])
            summary.append([kind,level,zb[3]-za[3],ratio[3]-1,np.max(np.abs(ratio-1)),
                            b['phi_final']-a['phi_final'],b['delta_g_final']-a['delta_g_final'],
                            a['Pk'],b['Pk'],100*(b['Pk']/a['Pk']-1)])
    pd.DataFrame(summary,columns=['experiment','grid','raw_transfer_zeta_delta_at_pivot','relative_field_delta_at_pivot','max_relative_field_delta_seven_modes','delta_phi_transfer','delta_visible_photon_transfer','P_ref','P_mix','P_contrast_percent']).to_csv(raw/'horizon_comparison.csv',index=False)
    pd.DataFrame(bands,columns=['experiment','grid','ell_lo','ell_hi','TT_percent','EE_percent']).to_csv(raw/'cmb_bands.csv',index=False)
    pd.DataFrame(ks,columns=['experiment','grid','k_h_Mpc','P_contrast_percent','relative_final_field_diff','relative_curvature_transfer_diff']).to_csv(raw/'curvature_check.csv',index=False)
    print(pd.read_csv(raw/'horizon_comparison.csv').to_string(index=False))
    print(pd.read_csv(raw/'cmb_bands.csv').to_string(index=False))
if __name__=='__main__':records()
