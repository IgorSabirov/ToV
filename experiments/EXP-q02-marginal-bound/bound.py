"""All causal matchings of entrance and exit marginals of the massive free packet."""
import argparse
import json
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
import scipy
from scipy import sparse
from scipy.optimize import linprog
from certificate import boxes, dual
from marginals import CDF_PAD, SCALE, tails
from operators import corners

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"EXP-q02-free-arrival"))
from compare import PACKET, preparation
from schedule import Hamiltonians, gates

RATES={"fast":256,"deep":384}


def candidate(c,rate,values,coarse_padding):
    # Optimization proposes an exit potential on a much smaller problem.
    # Every fine-cell constraint is reconstructed and verified independently.
    stride=8
    use=values[::stride]
    masses=np.diff(np.vstack([np.zeros(2),use,np.ones(2)]),axis=0)
    # A trial potential can be obtained using either padding. Its fine-grid
    # feasibility is established afterwards, with the actual full error budget.
    allow,cost=boxes(c[::stride,::stride],rate//stride if coarse_padding else rate)
    i,j=np.where(allow)
    n=len(cost)
    idx=np.arange(len(i))
    a=sparse.coo_matrix((-np.ones(2*len(i)),(np.r_[idx,idx],np.r_[i,n+j])),shape=(len(i),2*n)).tocsr()
    sol=linprog(masses.T.ravel(),A_ub=a,b_ub=-cost[i,j]/SCALE,bounds=[(-2.,2.)]*(2*n-1)+[(0,0)],method="highs")
    if not sol.success:
        raise ValueError(sol.message)
    coarse=sol.x[n:]
    midpoints=(np.arange(n-2)+.5)*stride
    fine=np.interp(np.arange(len(c)-1)+.5,midpoints,coarse[1:-1])
    return np.rint(SCALE*np.r_[coarse[0],fine,coarse[-1]]).astype(np.int64)


def run(profile):
    rate=RATES[profile]
    times=np.arange(rate//4,2*rate+1)/rate
    values,lower,upper=tails(times)
    cost=corners(rate)
    allowed,cell_cost=boxes(cost,rate)
    alpha_only=dual(allowed,cell_cost,np.zeros(len(cell_cost),dtype=np.int64),lower,upper)
    trial_duals=[dual(allowed,cell_cost,candidate(cost,rate,values,use_coarse),lower,upper)
                 for use_coarse in (True,False)]
    joint=min(trial_duals+[alpha_only],key=lambda d:d["upper_numerator"])
    # Witness for the relaxed time-cell probability constraints.
    witness=np.maximum.accumulate(np.rint(values*SCALE).astype(np.int64),axis=0)
    witness[:,0]=np.maximum(witness[:,0],witness[:,1])
    witness_ok=np.all((lower<=witness)&(witness<=upper))
    # Independent reconstructions from archived numerical machinery and free FFT.
    fft_time,obs,_,_=gates((24,192,rate,48),PACKET)
    idx=np.rint(times*rate).astype(int)
    fft_error=float(np.max(abs(values-obs[idx])))
    h0,h1,contact,start=preparation()
    exact_ref=Hamiltonians([h0,h1+contact,h1],start[:,:2])
    corner_error=0.
    for i,j in [(0,0),(0,len(times)//2),(3,1),(len(times)//2,len(times)-1),(len(times)-1,len(times)-1)]:
        a,b=times[[i,j]]
        s=start[None,:,:2]
        for k,d in enumerate((a,b-a,2-b)):
            s=exact_ref.advance(s,[d],k)
        p=.5*(abs(s[0,10:12])**2).sum(axis=0)
        corner_error=max(corner_error,abs(cost[i,j]-(p[1]-p[0])))
    parent=json.loads((HERE.parents[1]/"closure/inputs/q02_free_arrival.json").read_text())
    rank=parent["readings_control"][-1]["contrast"][1]
    best=min(alpha_only["upper_numerator"],joint["upper_numerator"])
    checks=dict(marginal_crosscheck=fft_error<CDF_PAD,cost_crosscheck=bool(corner_error<1e-5),
                nonempty_cell_relaxation=bool(witness_ok),rank_below_bounds=rank<best/SCALE**2,
                named_censoring=bool(cell_cost[-1,-1]==0 and np.sum(allowed[-1])==1))
    cert=dict(rate=rate,scale=SCALE,edges="0, 1/4, 1/4+1/rate, ..., 2; then censored",
              marginal_lower=lower.tolist(),marginal_upper=upper.tolist(),
              entrance_only=alpha_only,both_marginals=joint)
    packet=dict(producer="Q-02",recipient="Q10",interface="IF-Q02-Q10-TRANSPORT",time=2,port="right daughter",
                observable="unconditional energy B minus A",cells_per_time_unit=rate,
                upper=best/SCALE**2,entrance_only_upper=alpha_only["upper"],two_marginal_upper=joint["upper"],
                upper_numerator=best,upper_denominator=SCALE**2,strictly_negative=best<0,
                entrance_alone_suffices=alpha_only["upper_numerator"]<0,rank_example_contrast=rank,
                marginal_absolute_allowance=CDF_PAD,corner_absolute_allowance=1e-5,
                regular_cell_interpolation=244/(8*rate**2),early_entrance_upper_mass=float(upper[0,0]/SCALE),
                scope="One common one-entry/one-exit causal probability measure, fixed ring operators and A/B, t=2. No rank pairing required.")
    return dict(assertions=checks,dependencies=dict(numpy=np.__version__,scipy=scipy.__version__),
                free_fft_max_diff=fft_error,independent_corner_max_diff=corner_error,
                trial_upper_numerators=[d["upper_numerator"] for d in trial_duals],certificate=cert,
                outputs={"q02_marginal_bound":packet} if all(checks.values()) else {})


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--profile",choices=tuple(RATES),required=True)
    report=run(p.parse_args().profile)
    print(json.dumps(report,ensure_ascii=False,allow_nan=False))
    raise SystemExit(0 if all(report["assertions"].values()) else 1)
