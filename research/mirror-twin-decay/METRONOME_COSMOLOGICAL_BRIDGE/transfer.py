"""Radiation-moment experiment in dimensionless radiation-era proper time u."""
from math import gamma
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import quad, simpson, solve_ivp
from scipy.special import expit
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
D = .2
RATIO = 3 * 7/8 * (4/11)**(4/3)
B = RATIO/(1+RATIO)
U = np.geomspace(1e-8, 1e5, 1001)
DELTA = .19991342499351084


def source(rate, ready=True, kappa=.25):
    if ready:
        norm = gamma(1.5)/np.sqrt(rate)
        return lambda u: np.sqrt(u)*rate*np.exp(-rate*u)/norm
    if rate == kappa:
        return lambda u: rate**2.5 * u**1.5 * np.exp(-rate*u) / gamma(2.5)
    assert rate > kappa
    norm = kappa*rate/(rate-kappa)*gamma(1.5)*(kappa**-1.5-rate**-1.5)
    def profile(u):
        return np.sqrt(u)*rate*kappa/(rate-kappa)*np.exp(-kappa*u)*(-np.expm1(-(rate-kappa)*u))/norm
    return profile


def integrate(profile, weight):
    return quad(lambda x: np.exp(x)*profile(np.exp(x))*weight(np.exp(x)), -26, 14,
                epsabs=2e-13, epsrel=2e-12, limit=180)[0]


def lag(profile):
    return integrate(profile, lambda u: np.exp(-u**-1.5))


def net_neutrino_flux(profile, dose):
    # Positive convolution in optical depth. Multiplying an ODE residual by g(u)
    # would amplify round-off in the tight-coupling regime by up to 1e20.
    logy=np.linspace(-45,4.2,2401)
    y=np.exp(logy)
    flux=np.zeros_like(U)
    for i,u in enumerate(U):
        ratio=(1+y*u**1.5)**(-2/3)
        integrand=y*np.exp(-y)*profile(u*ratio)*ratio**2.5
        flux[i]=B*dose*simpson(integrand,x=logy)
    return flux


def main():
    profiles = dict(early=source(100), near=source(1), late=source(.01),
                    broad=source(100, False))
    weight = (lag(profiles["broad"])-lag(profiles["near"]))/(lag(profiles["broad"])-lag(profiles["early"]))
    assert 0 < weight < 1
    profiles["matched"] = lambda u: weight*profiles["early"](u)+(1-weight)*profiles["broad"](u)
    # For a latent start both the proper and the comoving transfer integrals exist.
    def proper_area(rate, kappa):
        return 4*(kappa*rate)**1.5/(kappa+np.sqrt(rate*kappa)+rate)
    slow=brentq(lambda k:proper_area(100,k)-proper_area(1,1),.001,1.,xtol=5e-15)
    profiles["dual_near"]=source(1,False,1)
    profiles["dual_broad"]=source(100,False,slow)
    checks=[]
    for key,rate,k in [("dual_near",1.,1.),("dual_broad",100.,slow)]:
        fn=profiles[key]
        area=quad(lambda x: 2*fn(x*x)/x**3,0,np.inf,epsabs=1e-11)[0]
        assert abs(area-4/3)<1e-11
        checks.append([key,rate,k,D*area,D*proper_area(rate,k),D*integrate(fn,lambda u:1)])
    pd.DataFrame(checks,columns=["history","Gamma_td","kappa_td","proper_integral","proper_analytic","comoving_integral"]).to_csv(OUT/"dual_integrals.csv",index=False)
    rows, tracks, spectra = [], [], []
    for name, fn in dict(protected=lambda u:0.*u, **profiles).items():
        dose = 0. if name == "protected" else D
        residue = lag(fn)
        fg = 1-B+dose*B*residue
        def rhs(x,y):
            u=np.exp(x)
            add=dose*fn(u)
            loss=1.5*u**-2.5*y[1]
            return [u*add,u*(B*add-loss)]
        sol=solve_ivp(rhs, np.log(U[[0,-1]]), [0.,0.],method="Radau", t_eval=np.log(U),
                      rtol=3e-10, atol=1e-13,max_step=.08,
                      jac=lambda x,y: np.array([[0.,0.],[0.,-1.5*np.exp(-1.5*x)]]))
        assert sol.success
        added, gap=sol.y
        total=1-dose+added
        nu=B*total-gap
        photon=total-nu
        q_nu=net_neutrino_flux(fn,dose)
        assert min(q_nu)>=0.
        assert np.max(abs(gap-q_nu*U**2.5/1.5))<1e-9
        assert abs(simpson(U*q_nu,x=np.log(U))-(nu[-1]-nu[0]))<1e-8
        # analytic late-time tail of relaxation; remaining injection is negligible
        fg_ode=1-B+gap[-1]*np.exp(-U[-1]**-1.5)
        assert abs(fg-fg_ode)<1e-9 and abs(added[-1]-dose)<2e-9
        xi=(DELTA/7.4)**.25
        tg=xi*(fg/(1-B))**.25
        tn=xi*(4/11)**(1/3)*((1-fg)/B)**.25
        rows.append(dict(history=name,dose=dose,integral=dose*integrate(fn,lambda u:1),
                         photon_fraction=fg,nu_fraction=1-fg,ode_error=fg_ode-fg,
                         tgamma_over_T=tg,tnu_over_T=tn,early_dose_weight=weight if name=="matched" else np.nan))
        tracks.extend(zip([name]*len(U),U,total,photon,nu,dose*fn(U),q_nu,dose*fn(U)-q_nu))
        for p in np.linspace(.001,4,200):
            spectra.append((name,p,expit(-p/tn)))
    pd.DataFrame(rows).to_csv(OUT/'partition.csv',index=False)
    pd.DataFrame(tracks,columns=['history','u','R','Rgamma','Rnu','direct_gamma','net_nu','net_gamma']).to_csv(OUT/'transfer.csv.gz',index=False)
    pd.DataFrame(spectra,columns=['history','p_over_Tvisible','FD_moment_matched']).to_csv(OUT/'thermal_templates.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__=="__main__":
    main()
