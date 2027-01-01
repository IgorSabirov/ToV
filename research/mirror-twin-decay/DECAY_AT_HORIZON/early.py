"""Move both nonzero emission histories to one hundredth of the fiducial scale factor."""
from concurrent.futures import ThreadPoolExecutor
import json
import pandas as pd
from horizon import OUT,ROOT,run
c=json.loads((OUT/'mix.json').read_text())['c_comparison']
rows=[]
for grid in (1,2):
    with ThreadPoolExecutor(2) as pool:
        a,b=[task.result() for task in [pool.submit(run,'early_ref',b=1,refine=grid,scale=1.65e-7),pool.submit(run,'early_mix',c=c,refine=grid,scale=1.65e-7)]]
    rows.append([grid,a['Pk'],b['Pk'],100*(b['Pk']/a['Pk']-1),b['zeta_final']-a['zeta_final']])
tab=pd.DataFrame(rows,columns=['grid','P_ref','P_mix','P_contrast_percent','delta_zeta_transfer'])
tab.to_csv(ROOT/'results'/'early_emission.csv',index=False)
print(tab.to_string(index=False))
