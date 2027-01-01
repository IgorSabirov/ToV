"""Interaction-history and branching controls in the two-radiation-moment system."""
from pathlib import Path
import numpy as np
import pandas as pd
from transfer import B, source, integrate

out=Path(__file__).resolve().parent/'results'
profiles={'early':source(100),'near':source(1),'late':source(.01),'broad':source(100,False)}
rows=[]
for name, profile in profiles.items():
    for optical_depth in [.25,1,4]:
        for exponent in [1.,1.5,2.]:
            survival=integrate(profile,lambda u:np.exp(-optical_depth*u**-exponent))
            for dose in [.02,.10,.20]:
                for branch in [0.,B,1.]:
                    fraction=1-B+dose*(B-branch)*survival
                    rows.append([name,optical_depth,exponent,dose,branch,survival,fraction])
df=pd.DataFrame(rows,columns=['history','optical_depth_at_1','exponent','dose','direct_nu_branch','survival_integral','photon_fraction'])
assert np.ptp(df[df.direct_nu_branch==B].photon_fraction)==0.
df.to_csv(out/'sensitivity.csv',index=False)
