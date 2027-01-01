from pathlib import Path
import hashlib,json
import numpy as np,pandas as pd
from scipy.interpolate import PchipInterpolator
from horizon import ROOT,OUT
p=ROOT/'results'
reg=pd.read_csv(p/'original_rerun.csv')
assert len(reg)==22 and reg.equal.all()
assert all(v==0 for v in json.loads((p/'corrected/nulls.json').read_text()).values())
check=json.loads((p/'reconciliation.json').read_text())
assert abs(check['time_profile_TV']-.714)<.001
assert check['review_equal']>check['review_hierarchy']
assert check['our_exact_equal'][2]<check['our_exact_hierarchy'][2]
actual=pd.read_csv(p/'tick0.csv')
assert list(actual.n)==[1024,37632,26880] and list(actual.fail)==[0,0,8]
rr=pd.read_csv(p/'d4/risk_windows.csv')
assert np.allclose(rr.RR,[5.06398407994,23.1726972822])
assert .31<check['d4_improvement']<.32
all_tests=pd.read_csv(p/'horizon_comparison.csv').set_index(['experiment','grid'])
band=pd.read_csv(p/'cmb_bands.csv')
modes=pd.read_csv(p/'curvature_check.csv')
for grid in [1,2]:
    assert abs(all_tests.at[('pivot',grid),'raw_transfer_zeta_delta_at_pivot'])<1e-8
    assert all_tests.at[('field',grid),'max_relative_field_delta_seven_modes']<1e-6
    for label in ['ref','mix']:
        tf=pd.read_csv(OUT/f'{label}_L{grid}_Cl_transfer.csv')
        assert tf.a_first.max()<.20*1.65e-5
    for kind in ['pivot','field']:
        assert all_tests.at[(kind,grid),'P_contrast_percent']>0
for kind in ['pivot','field']:
    cc=all_tests.loc[kind].P_contrast_percent
    assert abs(cc[2]-cc[1])<.05*abs(cc[2])
early=pd.read_csv(p/'early_emission.csv')
assert np.max(np.abs(early.P_contrast_percent))<3e-7
bg=pd.read_csv(p/'balance.csv')
assert max(bg.max_parent_error.max(),bg.max_emission_error.max())<2e-10
print('Original archive, zero controls, independent sign, R130, matched fields and late matter contrast verified.')
