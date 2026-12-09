"""Controlled approximation: weak-pole deletion and balanced truncation."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from scipy.linalg import cholesky,eigvals,solve_continuous_lyapunov


class ApproximationError(ValueError):
    """The approximation is outside the assumptions of its error bound."""


@dataclass(frozen=True)
class BalancedTruncationResult:
    A:np.ndarray
    B:np.ndarray
    C:np.ndarray
    D:np.ndarray
    hankel_singular_values:np.ndarray
    retained_order:int
    discarded_hsv_bound:float
    controllability_gramian_residual:float
    observability_gramian_residual:float


def weak_residue_imaginary_axis_bound(poles,residues,discard):
    """For stable deleted poles: sup_w ||sum R_i/(iw-lambda_i)|| <= sum ||R_i||/|Re lambda_i|."""
    poles=np.asarray(poles,complex); residues=np.asarray(residues,complex); discard=np.asarray(discard,bool)
    if poles.ndim!=1 or residues.ndim!=3 or residues.shape[0]!=len(poles): raise ValueError("residues shape mismatch")
    if discard.shape!=poles.shape: raise ValueError("discard mask shape mismatch")
    if not np.all(np.isfinite(poles)) or not np.all(np.isfinite(residues)): raise ValueError("Inputs must be finite")
    if np.any(poles[discard].real>=0): raise ApproximationError("Deleted poles must be strictly stable")
    return float(sum(np.linalg.norm(residues[i],2)/abs(poles[i].real) for i in range(len(poles)) if discard[i]))


def balanced_truncate(A,B,C,D,retained_order:int,*,gramian_rtol=1e-13):
    """Square-root continuous-time balanced truncation; ||G-G_r||_Hinf <= 2 sum discarded HSV."""
    A,B,C,D=map(lambda x:np.asarray(x,complex),(A,B,C,D))
    if A.ndim!=2 or A.shape[0]!=A.shape[1] or A.shape[0]==0: raise ValueError("A must be nonempty square")
    n=A.shape[0]
    if B.ndim!=2 or B.shape[0]!=n: raise ValueError("B shape mismatch")
    if C.ndim!=2 or C.shape[1]!=n: raise ValueError("C shape mismatch")
    if D.shape!=(C.shape[0],B.shape[1]): raise ValueError("D shape mismatch")
    if not all(np.all(np.isfinite(x)) for x in (A,B,C,D)): raise ValueError("Matrices must be finite")
    if not 0<=retained_order<n: raise ValueError("retained_order must be in [0,n)")
    if gramian_rtol<=0: raise ValueError("gramian_rtol must be positive")
    if np.max(eigvals(A).real)>=-1e-12: raise ApproximationError("A must be Hurwitz")
    P=solve_continuous_lyapunov(A,-B@B.conj().T); Q=solve_continuous_lyapunov(A.conj().T,-C.conj().T@C)
    P=(P+P.conj().T)/2; Q=(Q+Q.conj().T)/2
    try: R=cholesky(P,lower=True); S=cholesky(Q,lower=True)
    except Exception as exc: raise ApproximationError("Gramians are not positive definite; realization is not numerically minimal") from exc
    U,hsv,Vh=np.linalg.svd(S.conj().T@R,full_matrices=False)
    if not len(hsv) or hsv[0]<=0 or hsv[-1]<=gramian_rtol*hsv[0]:
        raise ApproximationError("Full-rank balancing is unresolved or realization is nonminimal")
    V=Vh.conj().T; inv_sqrt=np.diag(1/np.sqrt(hsv))
    T=R@V@inv_sqrt; Tinv=inv_sqrt@U.conj().T@S.conj().T
    Ab=Tinv@A@T; Bb=Tinv@B; Cb=C@T; r=int(retained_order)
    Ar=Ab[:r,:r].copy(); Br=Bb[:r,:].copy(); Cr=Cb[:,:r].copy()
    Pbal=Tinv@P@Tinv.conj().T; Qbal=T.conj().T@Q@T
    bal=max(np.linalg.norm(Pbal-np.diag(hsv),2),np.linalg.norm(Qbal-np.diag(hsv),2))/max(hsv[0],1e-300)
    resP=np.linalg.norm(A@P+P@A.conj().T+B@B.conj().T,2)/max(np.linalg.norm(B@B.conj().T,2),1e-300)
    resQ=np.linalg.norm(A.conj().T@Q+Q@A+C.conj().T@C,2)/max(np.linalg.norm(C.conj().T@C,2),1e-300)
    if r and np.max(eigvals(Ar).real)>=1e-10: raise ApproximationError("Reduced A lost stability")
    return BalancedTruncationResult(Ar,Br,Cr,D.copy(),hsv.real,r,float(2*np.sum(hsv[r:])),
                                    float(max(resP,bal)),float(max(resQ,bal)))


def transfer(A,B,C,D,s):
    A,B,C,D=map(lambda x:np.asarray(x,complex),(A,B,C,D))
    return D+C@np.linalg.solve(complex(s)*np.eye(A.shape[0])-A,B)


def run_endpoint_approximation_audit():
    poles=np.array([-.4,-1.5,-6.],complex); residues=np.array([[[1.]],[[.05]],[[1e-4]]],complex)
    discard=np.array([False,False,True]); bound=weak_residue_imaginary_axis_bound(poles,residues,discard)
    errors=[]
    for w in (0.,.1,1.,10.,100.):
        full=sum(residues[i]/(1j*w-poles[i]) for i in range(3))
        reduced=sum(residues[i]/(1j*w-poles[i]) for i in range(3) if not discard[i])
        errors.append(float(np.linalg.norm(full-reduced,2)))
    eps=1e-3; A=np.diag([-1.,-1.-eps]).astype(complex); B=np.ones((2,1),complex)
    C=np.array([[1/eps,-1/eps]],complex); D=np.zeros((1,1),complex)
    bt=balanced_truncate(A,B,C,D,1)
    ws=np.concatenate(([0.],np.logspace(-4,4,4000))); bt_errors=[]
    for w in ws:
        bt_errors.append(float(np.linalg.norm(transfer(A,B,C,D,1j*w)-transfer(bt.A,bt.B,bt.C,bt.D,1j*w),2)))
    sampled=max(bt_errors)
    pair_bound=weak_residue_imaginary_axis_bound(
        np.array([-1.,-1.-eps],complex),np.array([[[1/eps]],[[-1/eps]]],complex),np.array([True,False]))
    one_mode_error=1/eps; hsv=bt.hankel_singular_values
    assertions={
      "weak_residue_bound_is_valid_on_sampled_imaginary_axis":max(errors)<=bound*(1+1e-8),
      "weak_residue_bound_is_saturated_at_zero_frequency":abs(errors[0]-bound)<=1e-14 and abs(bound-1e-4/6)<1e-15,
      "balanced_hsv_match_near_cancelling_pair":bool(len(hsv)==2 and abs(hsv[0]-.60295042)<2e-7 and abs(hsv[1]-.10344992)<2e-7),
      "balanced_truncation_bound_controls_sampled_error":sampled<=bt.discarded_hsv_bound*(1+1e-8),
      "balanced_pair_is_reduced_as_a_whole":bt.retained_order==1 and abs(sampled-bt.discarded_hsv_bound)<2e-8,
      "deleting_one_large_residue_is_not_a_small_approximation":pair_bound>999 and one_mode_error>999 and bt.discarded_hsv_bound<.21,
      "gramian_equations_and_balance_transform_close":bt.controllability_gramian_residual<5e-10 and bt.observability_gramian_residual<5e-10}
    return {
      "record":"MFPT_ENDPOINT_APPROXIMATION_ERROR_AUDIT",
      "weak_residue_truncation":{"poles":[[float(p.real),float(p.imag)] for p in poles],"residue_norms":[1.,.05,1e-4],
        "discarded_index":2,"imaginary_axis_bound":bound,"sampled_maximum_error":max(errors),"sampled_errors":errors},
      "near_cancelling_pair":{"epsilon":eps,"poles":[-1.,-1.-eps],"residues":[1/eps,-1/eps],
        "single_mode_deletion_bound":pair_bound,"single_mode_deletion_error_at_zero_frequency":one_mode_error,
        "hankel_singular_values":hsv.tolist(),"balanced_retained_order":bt.retained_order,
        "balanced_discarded_hsv_bound":bt.discarded_hsv_bound,"balanced_sampled_imaginary_axis_error":sampled,
        "balanced_gramian_residuals":{"controllability_and_balance":bt.controllability_gramian_residual,
                                      "observability_and_balance":bt.observability_gramian_residual}},
      "assertions":assertions}
