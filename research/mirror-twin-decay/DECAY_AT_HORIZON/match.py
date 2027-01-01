"""Choose a single lifetime mixture at fixed primordial amplitude on the reference grid.
The two finer/independent angular checks keep the chosen mixture frozen."""
import json
from concurrent.futures import ThreadPoolExecutor
from scipy.optimize import brentq
import numpy as np
import pandas as pd
from horizon import run, OUT, ROOT, K

def matched_histories():
    with ThreadPoolExecutor(3) as pool:
        seeds=list(pool.map(lambda args:run(*args,refine=1),[('A',0,0),('B',1,0),('C',0,1)]))
    za,zb,zc=[row['zeta_final'] for row in seeds]
    assert min(za,zc)<zb<max(za,zc)
    steps=[]
    def residual(c):
        if c==0:return za-zb
        if c==1:return zc-zb
        m=run(f'fit{len(steps)}',c=c,refine=1)
        steps.append(m)
        return m['zeta_final']-zb
    c=brentq(residual,0.,1.,xtol=2e-7)
    pd.DataFrame(steps).to_csv(OUT/'root.csv',index=False)
    (OUT/'mix.json').write_text(json.dumps({'b_reference':1,'c_comparison':c,'reference_grid':1},indent=2))
    jobs=[(name,b,cval,level,True) for level in [1,2] for name,b,cval in [('ref',1,0),('mix',0,c)]]
    with ThreadPoolExecutor(2) as pool:
        for result in pool.map(lambda args:run(*args),jobs):
            print(result,flush=True)

if __name__=='__main__':
    matched_histories()
