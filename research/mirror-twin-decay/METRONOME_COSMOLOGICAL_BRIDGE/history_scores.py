"""Held-out next-step failure for coarse T9 observations. No iid exposure errors."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.special import entr

OUT=Path(__file__).resolve().parent/'results'
parser=argparse.ArgumentParser()
parser.add_argument('--cyclic',action='store_true')
if parser.parse_args().cyclic:
    OUT=OUT/'cyclic'
counts=pd.read_csv(OUT/'history_counts.csv.gz')
current=['t','p','length']
lagged=current+['previous_p','previous_length']
levels={'tick':['t'], 'degree':['t','p'], 'geometry':current,'one_lag':lagged,
        'lag_and_start':lagged+['p0'], 'full_coarse':['history']}
metrics, census, windows = [], [], []
for start in [0,1]:
    d=counts[counts.t>=start].copy()
    groups=d.groupby(d.p.clip(upper=2))[['n','fail']].sum()
    rr=(groups.at[2,'fail']/groups.at[2,'n'])/(groups.at[1,'fail']/groups.at[1,'n'])
    windows.append([start,d.n.sum(),d.fail.sum(),rr])
    for name,cols in levels.items():
        cells=d.groupby(cols)[['n','fail']].sum()
        rate=cells.fail/cells.n
        mixed=(rate>0)&(rate<1)
        H=np.sum((entr(rate)+entr(1-rate))*cells.n)/cells.n.sum()/np.log(2)
        census.append((start,name,len(cells),mixed.sum(),cells.n[mixed].sum(),H))
    for fold in range(5):
        train=d[d.fold!=fold]
        val=d[d.fold==fold].copy()
        # Use no information from held-out words when estimating probabilities.
        for strength in [4,16,64]:
            prob=(train.fail.sum()+.5)/(train.n.sum()+1)
            for name,cols in levels.items():
                agg=train.groupby(cols)[['n','fail']].sum()
                held=val[cols].join(agg,on=cols).fillna(0)
                prob=(held.fail+strength*prob)/(held.n+strength)
                prob=np.clip(prob,1e-15,1-1e-15)
                ll=-np.sum(val.fail*np.log2(prob)+(val.n-val.fail)*np.log2(1-prob))
                brier=np.sum(val.fail*(1-prob)**2+(val.n-val.fail)*prob**2)
                metrics.append((start,fold,strength,name,val.n.sum(),ll,brier))
scores=pd.DataFrame(metrics,columns=['start','fold','shrink','feature','exposure','logloss_bits','brier_sum'])
scores.to_csv(OUT/'fold_scores.csv',index=False)
pooled=scores.groupby(['start','shrink','feature'])[['exposure','logloss_bits','brier_sum']].sum().reset_index()
pooled['bits_per_exposure']=pooled.logloss_bits/pooled.exposure
pooled['brier']=pooled.brier_sum/pooled.exposure
pooled.to_csv(OUT/'predictors.csv',index=False)
pd.DataFrame(census,columns=['start','feature','cells','mixed_cells','mixed_exposures','conditional_entropy_bits']).to_csv(OUT/'census.csv',index=False)
pd.DataFrame(windows,columns=['start','exposures','failures','RR']).to_csv(OUT/'risk_windows.csv',index=False)
print(windows)
print(pooled[pooled.shrink==16].to_string(index=False))
print(census)
