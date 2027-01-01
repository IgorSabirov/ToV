"""Check saved outputs, source conventions and agreement across numerical grids."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
part=pd.read_csv(OUT/'partition.csv').set_index('history')
def get_csv(name):
    return pd.read_csv(OUT/name)

spectra=get_csv('class_spectra.csv.gz')
effects=get_csv('class_effects.csv')
bg=get_csv('class_background.csv')
dual=get_csv('dual_integrals.csv')
windows=get_csv('risk_windows.csv')
counts=get_csv('history_counts.csv.gz')
cv=get_csv('predictors.csv')
census=get_csv('census.csv')
assert list(windows.exposures)==[3219418,3153882]
assert list(windows.failures)==[2265,2257]
assert np.allclose(windows.RR,[5.06398407994,23.1726972822],rtol=1e-11)
assert np.max(abs(dual.proper_integral-4/15))<3e-14
assert np.max(abs(dual.comoving_integral-.2))<3e-14
assert np.max(abs(part.ode_error))<1e-10
assert np.max(abs(part.nu_fraction+part.photon_fraction-1))<2e-15
assert part.at['dual_broad','photon_fraction']-part.at['dual_near','photon_fraction']>.02
assert abs(part.at['near','photon_fraction']-part.at['matched','photon_fraction'])<2e-15
native=bg[bg.history=='native'].set_index(['r','grid','z']).H_inv_Mpc.rename('native_H')
bp=bg.join(native,on=['r','grid','z'])
H_error=(bp.H_inv_Mpc/bp.native_H-1).abs().max()
assert H_error<2e-7
diffs=[]
for r in ['r01','r05','r10']:
    def get_spectrum(history):
        return spectra.query('r==@r and grid=="fine" and helium=="table" and history==@history')[['k_h_Mpc','P_Mpc_h3']].to_numpy()
    a=get_spectrum('near')
    b=get_spectrum('matched')
    assert np.array_equal(a[:,0],b[:,0])
    diffs.append(np.max(abs(a[:,1]/b[:,1]-1)))
assert max(diffs)<1e-12
sel=effects.query('helium=="table" and history in ["near","late","dual_near","dual_broad"] and k_h_Mpc==.2')
grids=sel.pivot(index=['r','history'],columns='grid',values='delta_pct')
grid_change=(grids.fine-grids.refined).abs().max()
assert grid_change<.001
def pair_change(r):
    values=sel.query('grid=="refined" and r==@r').set_index('history').P_Mpc_h3
    return 100*(values.dual_broad/values.dual_near-1)
frac_diff={r:pair_change(r) for r in ['r01','r05','r10']}
for r in ['r01','r05','r10']:
    cfgs=sorted((OUT/'class_inputs_logs').glob(f'{r}_*.ini'))
    keys=('r_all_twin','Delta_N_twin','ratio_vev_twin','omega_cdm','omega_b','N_ur','H0','A_s','n_s')
    vals=set()
    for f in cfgs:
        cfg=dict(tuple(x.strip() for x in line.split('=',1)) for line in f.read_text().splitlines() if '=' in line)
        vals.add(tuple(cfg[k] for k in keys))
    assert len(vals)==1
schemes={}
for folder in [OUT,OUT/'cyclic']:
    scores=pd.read_csv(folder/'predictors.csv')
    pivot=scores.pivot(index=['start','shrink'],columns='feature',values='bits_per_exposure')
    assert ((pivot.full_coarse < pivot.one_lag)&(pivot.one_lag < pivot.geometry)).all()
    row=pivot.loc[(0,16)]
    schemes[folder.name]=dict(geometry=row.geometry,history=row.full_coarse,improvement=1-row.full_coarse/row.geometry)
    # A held-out prediction is also defined for novel histories through its parent.
mixed=census.query('start==0 and feature=="full_coarse"').iloc[0]
assert int(mixed.mixed_cells)==135
result=dict(class_runs=len(list((OUT/'class_inputs_logs').glob('*.log'))),
            max_background_relative=H_error,max_equal_endpoint_relative=max(diffs),
            max_grid_change_percentage_points_at_k02=grid_change,
            percent_dual_broad_relative_to_dual_near_refined=frac_diff,
            out_of_fold=schemes)
print(json.dumps(result,indent=2))
(OUT/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
