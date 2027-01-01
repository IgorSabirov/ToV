"""Independent controls for rate, clock reparameterization and spectral information."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.integrate import quad, solve_ivp
from scipy.special import expit

OUT=Path(__file__).resolve().parent/'results'
rates=[]
for epsilon in [0,1e-5,1e-4,1e-3]:
    rate=(epsilon/1e-4)**2
    end=1/rate if rate else 1.
    times=np.linspace(0,end,21)
    sol=solve_ivp(lambda u,v:-rate*v,(0,end),[1.],t_eval=times,method='DOP853',rtol=1e-12,atol=1e-14)
    assert sol.success
    fitted=-np.polyfit(times,np.log(sol.y[0]),1)[0]
    rates.append((epsilon,rate,fitted))
pd.DataFrame(rates,columns=['epsilon','input_Gamma_td','fit_Gamma_td']).to_csv(OUT/'leak.csv',index=False)

# An independent two-reservoir ODE. Use an internal phase counter of rate 1+0.4 V.
def drift(y):
    latent,ready=y
    activate=.25*latent
    return np.array([-activate,activate-ready])

def in_t(t,y):
    return [*drift(y[:2]),1+.4*y[1]]
ref=solve_ivp(in_t,(0,5),[1.,0.,0.],method='DOP853',rtol=1e-12,atol=1e-14)
tau=ref.y[2,-1]
def in_tau(tau,y):
    rate=1+.4*y[1]
    return [*(drift(y[:2])/rate),1/rate]
trans=solve_ivp(in_tau,(0,tau),[1.,0.,0.],method='DOP853',rtol=1e-12,atol=1e-14)
assert ref.success and trans.success
clock_error=np.max(abs(trans.y[:2,-1]-ref.y[:2,-1]))
assert clock_error<1e-10 and abs(trans.y[2,-1]-5)<1e-10

# Construct two positive neutrino occupations with exactly equal energy moment and different shapes.
def moment(f,j):
    return quad(lambda x:x**j*f(x),0,np.inf,epsabs=2e-12,epsrel=2e-12)[0]
def fd(x):
    return expit(-x)
def variance(x):
    return fd(x)*(1-fd(x))
c=moment(lambda x: variance(x)*np.tanh(x-3),3)/moment(variance,3)
def distorted(x):
    return fd(x)+.35*variance(x)*(np.tanh(x-3)-c)
xx=np.linspace(0,22,300)
assert np.all((distorted(xx)>=0)&(distorted(xx)<1))
pd.DataFrame(dict(x=xx,FD=fd(xx),witness=distorted(xx))).to_csv(OUT/'spectral_witness.csv',index=False)
ms={str(j):[moment(fd,j),moment(distorted,j)] for j in [2,3,4]}
assert abs(ms['3'][1]/ms['3'][0]-1)<1e-12
with (OUT/'controls.json').open('w') as f:
    json.dump(dict(clock_t=5.,clock_tau=tau,clock_recovered_t=trans.y[2,-1],
                   clock_error=clock_error,spectral_moments=ms,spectral_c=c,
                   energy_damping_M1=-2*np.log(.963607901420406)/.560521963758181,
                   portal_log_slope=np.polyfit(np.log([a for a,b,d in rates[1:]]),
                                               np.log([d for a,b,d in rates[1:]]),1)[0]), f,indent=2)
