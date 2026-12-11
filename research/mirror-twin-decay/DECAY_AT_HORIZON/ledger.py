"""Independent quadratures. Never import transfer.py to compute these values."""
from pathlib import Path
import json, numpy as np, pandas as pd
from math import exp,sqrt,gamma
from scipy.integrate import quad, simpson
root=Path(__file__).resolve().parent
base=root.parent/'METRONOME_COSMOLOGICAL_BRIDGE'/'results'
out=root/'results'
d=.2
b=3*7/8*(4/11)**(4/3)
b/=1+b
def j(t,p,g):
    if p==g:return p**2*t*exp(-p*t)
    return p*g/(g-p)*exp(-p*t)*(-np.expm1(-(g-p)*t))
def old(p,g):
    # x=sqrt(u) regularizes the integrable origin of the proper Q
    C=1/quad(lambda x:2*x*x*j(x*x,p,g),0,np.inf)[0]
    w=lambda x:exp(-x**-3)
    ans=lambda f:quad(f,0,np.inf,epsabs=2e-12)[0]
    return [d*C*ans(lambda x:2*j(x*x,p,g)/x**2),d,
            1-b+d*b*C*ans(lambda x:2*x*x*j(x*x,p,g)*w(x)),
            C*ans(lambda x:2*x**4*j(x*x,p,g))]
def review(p,g,td):
    f=2/7.25
    return f+(1-f)*quad(lambda t:j(t,p,g)*exp(-(td/t)**1.5),0,np.inf)[0]
g=np.sqrt(8)
r=2.8068
p=np.sqrt((1+1/r+1/r**2)/.375)
checks={'our_exact_equal':old(1,1),'our_exact_hierarchy':old(.10588156309839167,100),
        'review_equal':review(g,g,1.04069/g),'review_hierarchy':review(p,p*r,1.04069/g),
        'moment_2':quad(lambda t:t*t*j(t,1,10),0,np.inf)[0],
        'moment_10':quad(lambda t:t**10*j(t,1,1),0,np.inf)[0]}
e=pd.read_csv(base/'class_effects.csv')
piv=e.query('k_h_Mpc==.2 and helium=="table"').pivot(index=['r','grid'],columns='history',values='P_Mpc_h3')
q=(100*(piv.dual_broad/piv.dual_near-1)).unstack()
q['shift_pp']=q.refined-q.fine
q['relative_grid_percent']=100*abs(q.shift_pp/q.refined)
q['amplitude_per_baryon_pp']=-q.refined/np.array([1,5,10])
q.to_csv(out/'original_grid.csv')
po=pd.read_csv(base/'history_counts.csv.gz')
zp=po[po.t==0].groupby(po.p.clip(upper=2))[['n','fail']].sum()
zp.to_csv(out/'tick0.csv')
d4=pd.read_csv(out/'d4/predictors.csv').query('start==0 and shrink==16').set_index('feature')
checks['d4_bits']=[d4.at[i,'bits_per_exposure'] for i in ['geometry','full_coarse']]
checks['d4_improvement']=1-checks['d4_bits'][1]/checks['d4_bits'][0]
checks['base_rate']=po.fail.sum()/po.n.sum()
checks['mean_energy_increase']=1.8030853547393915/1.6008517799836874-1
checks['heldout_sum_bits']=pd.read_csv(base/'predictors.csv').query('start==0 and shrink==16 and feature=="full_coarse"').logloss_bits.iloc[0]
checks['lower_entropy_bits']=pd.read_csv(base/'census.csv').query('start==0 and feature=="full_coarse"').conditional_entropy_bits.iloc[0]
tr=pd.read_csv(base/'transfer.csv.gz').pivot(index='u',columns='history',values='direct_gamma')
checks['time_profile_TV']=simpson(np.abs(tr.near-tr.matched),x=tr.index)/(2*d)
assert abs(checks['moment_2']-2.22)<1e-12 and abs(checks['moment_10']-39916800)<1e-6
assert abs(checks['our_exact_equal'][2]-.6477882347356461)<1e-11
assert abs(checks['our_exact_hierarchy'][2]-.6692515118531663)<1e-11
(out/'reconciliation.json').write_text(json.dumps(checks,indent=2))
print(checks);print(q)
