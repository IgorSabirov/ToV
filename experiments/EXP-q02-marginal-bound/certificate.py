"""Integer dual feasibility and objective for a continuous-time outer relaxation."""
from fractions import Fraction
import numpy as np
from marginals import SCALE

CORNER_PAD=1e-5


def boxes(c,rate):
    # Index 0: early [0,1/4). Last index: censored, never entered or not exited.
    n=len(c)+1
    allowed=np.triu(np.ones((n,n),bool))
    # Include even the touching neighbor; this relaxes causality at boundaries.
    allowed[1:n-1,:n-2]|=np.eye(n-2,dtype=bool)
    costs=np.zeros((n,n),dtype=np.int64)
    costs[0,:]=SCALE//2
    costs[1:-1,0]=SCALE//2  # Only first regular row can touch the early column.
    # At b=a=T the finite-entry row has its own reading; the censored row has zero.
    cap=np.maximum.reduce([c[:-1,:-1],c[1:,:-1],c[:-1,1:],c[1:,1:]])
    rounding=int(np.ceil(CORNER_PAD*SCALE))+2
    def curvature(numerator):
        return (SCALE*numerator+8*rate**2-1)//(8*rate**2)
    costs[1:-1,1:-1]=np.ceil(cap*SCALE).astype(np.int64)+rounding+curvature(244)
    costs[1:-1,-1]=np.ceil(np.maximum(c[:-1,-1],c[1:,-1])*SCALE).astype(np.int64)+rounding+curvature(210)
    return allowed,costs


def expectation(potential,lower,upper):
    # Summation by parts, exactly in integers. Any correlations in the errors
    # may be dropped for an upper bound. Potentials/CDF use the same scale.
    diffs=[int(a)-int(b) for a,b in zip(potential,potential[1:])]
    return int(potential[-1])*SCALE+sum(d*(int(hi) if d>=0 else int(lo))
                                        for d,lo,hi in zip(diffs,lower,upper,strict=True))


def checked_objective(allowed,cost,alpha,beta,lower,upper):
    residual=cost-(alpha[:,None]+beta[None,:])
    if np.any(residual[allowed]>0):
        raise ValueError("Infeasible cell majorant")
    num=expectation(alpha,lower[:,0],upper[:,0])+expectation(beta,lower[:,1],upper[:,1])
    return num


def dual(allowed,cost,beta,lower,upper):
    alpha=np.where(allowed,cost-beta[None,:],-10**15).max(axis=1)
    num=checked_objective(allowed,cost,alpha,beta,lower,upper)
    return dict(alpha=alpha.tolist(),beta=beta.tolist(),upper_numerator=num,upper_denominator=SCALE**2,
                upper=float(Fraction(num,SCALE**2)))
