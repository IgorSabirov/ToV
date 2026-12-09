"""Contour-derived generalized Laurent/Jordan representation; no V^{-1}."""
from __future__ import annotations
from dataclasses import dataclass
from math import comb, factorial
from typing import Sequence
import numpy as np
from scipy.linalg import expm


class GeneralizedLaurentError(ValueError):
    """A contour or a generalized spectral coefficient failed validation."""


@dataclass(frozen=True)
class LaurentPole:
    pole: complex
    contour_radius: float
    algebraic_multiplicity: int
    order: int
    coefficients: tuple[np.ndarray, ...]
    transfer_coefficients: tuple[np.ndarray, ...] | None
    projector_residual: float
    commutator_residual: float
    recurrence_residual: float
    termination_residual: float
    maximum_contour_resolvent_condition: float


@dataclass(frozen=True)
class GeneralizedLaurentRepresentation:
    A: np.ndarray
    poles: tuple[LaurentPole, ...]
    B: np.ndarray | None
    C: np.ndarray | None
    D: np.ndarray | None
    quadrature_order: int


def _nrm(x):
    return float(np.linalg.norm(x, 2))


def _rel(x, y):
    return _nrm(x-y)/max(_nrm(x),_nrm(y),1e-14)


def _contour_coefficient(A,pole,radius,order,nodes):
    n=A.shape[0]; eye=np.eye(n,dtype=complex)
    total=np.zeros((n,n),complex); max_cond=0.0
    for j in range(nodes):
        theta=2*np.pi*j/nodes; u=np.exp(1j*theta); z=pole+radius*u
        M=z*eye-A
        max_cond=max(max_cond,float(np.linalg.cond(M)))
        total+=(radius*u/nodes)*(z-pole)**(order-1)*np.linalg.solve(M,eye)
    return total,max_cond


def build_generalized_laurent_representation(
    A:np.ndarray, contours:Sequence[tuple[complex,float]], *,
    B:np.ndarray|None=None,C:np.ndarray|None=None,D:np.ndarray|None=None,
    quadrature_order:int=1024,pole_location_rtol:float=1e-9,
    nilpotent_rtol:float=1e-11,nilpotent_atol:float=1e-12,
    identity_tolerance:float=2e-8,
)->GeneralizedLaurentRepresentation:
    """Each disjoint contour encloses one distinct eigenvalue and full multiplicity.

    The contours must exhaust the spectrum. Close distinct poles require
    separate contours; they are never silently replaced by one Jordan pole.
    The Laurent order is the resolved nilpotent index, not algebraic
    multiplicity.
    """
    A=np.asarray(A,complex)
    if A.ndim!=2 or A.shape[0]!=A.shape[1] or A.shape[0]==0: raise ValueError("A must be nonempty and square")
    if not np.all(np.isfinite(A)): raise ValueError("A must be finite")
    if quadrature_order<64 or quadrature_order%2: raise ValueError("quadrature_order must be even and >=64")
    if not contours: raise ValueError("At least one contour is required")
    if (B is None)!=(C is None): raise ValueError("B and C must be supplied together")
    n=A.shape[0]
    if B is not None:
        B,C=np.asarray(B,complex),np.asarray(C,complex)
        if B.ndim!=2 or B.shape[0]!=n: raise ValueError("B shape must be (nQ,nP)")
        if C.ndim!=2 or C.shape[1]!=n: raise ValueError("C shape must be (nP,nQ)")
        D=np.zeros((C.shape[0],B.shape[1]),complex) if D is None else np.asarray(D,complex)
        if D.shape!=(C.shape[0],B.shape[1]): raise ValueError("D shape mismatch")
        if not all(np.all(np.isfinite(x)) for x in (B,C,D)): raise ValueError("B,C,D must be finite")
    elif D is not None: raise ValueError("D requires B and C")

    eigvals=np.linalg.eigvals(A)
    scale=max(1.0,_nrm(A),float(np.max(np.abs(eigvals))))
    specs=[(complex(c),float(r)) for c,r in contours]
    if any(not np.isfinite(r) or r<=0 for _,r in specs): raise ValueError("Invalid contour radius")
    for i,(ci,ri) in enumerate(specs):
        for cj,rj in specs[i+1:]:
            if abs(ci-cj)<=ri+rj: raise GeneralizedLaurentError("Contours must be disjoint")

    covered=np.zeros(n,dtype=int); records=[]
    for center,radius in specs:
        distances=np.abs(eigvals-center)
        if np.min(np.abs(distances-radius))<=100*np.finfo(float).eps*scale:
            raise GeneralizedLaurentError("Contour passes through a numerical eigenvalue")
        inside=distances<radius; alg=int(np.count_nonzero(inside))
        if alg==0: raise GeneralizedLaurentError(f"Contour {center!r} encloses no eigenvalue")
        covered+=inside.astype(int)
        if np.max(distances[inside])>pole_location_rtol*max(scale,abs(center),1.0):
            raise GeneralizedLaurentError("Contour contains multiple distinct spectral values; split close poles")

        raw=[]; max_cond=0.0
        for k in range(1,alg+2):
            pk,ck=_contour_coefficient(A,center,radius,k,quadrature_order)
            raw.append(pk); max_cond=max(max_cond,ck)
        P1=raw[0]; pscale=max(1.0,_nrm(P1)); order=None
        for k in range(2,alg+2):
            tol=nilpotent_atol+nilpotent_rtol*pscale*max(1.0,_nrm(A))**(k-1)
            if _nrm(raw[k-1])<=tol:
                order=k-1; break
        if order is None: raise GeneralizedLaurentError("Nilpotent chain did not terminate")
        coeffs=tuple(raw[:order])
        idem=_rel(P1@P1,P1)
        comm=_nrm(A@P1-P1@A)/max(_nrm(A)*_nrm(P1),1.0)
        chain=0.0
        for k in range(1,order):
            predicted=(A-center*np.eye(n))@coeffs[k-1]
            chain=max(chain,_rel(coeffs[k],predicted))
        tail=_nrm(raw[order])/pscale
        if max(idem,comm,chain,tail)>identity_tolerance:
            raise GeneralizedLaurentError(
                f"Contour identities fail: idempotence={idem:.3g}, commutator={comm:.3g}, "
                f"chain={chain:.3g}, termination={tail:.3g}")
        transfers=None if B is None else tuple(C@pk@B for pk in coeffs)
        records.append(LaurentPole(center,radius,alg,order,coeffs,transfers,
                                    idem,comm,chain,tail,max_cond))
    if not np.all(covered==1): raise GeneralizedLaurentError("Contours must exhaust the spectrum exactly once")
    projectors=[p.coefficients[0] for p in records]
    cross=max((max(_nrm(x@y),_nrm(y@x)) for i,x in enumerate(projectors) for y in projectors[i+1:]),default=0.0)
    if cross>identity_tolerance: raise GeneralizedLaurentError("Distinct spectral projectors do not annihilate")
    if _nrm(sum(projectors,np.zeros_like(A))-np.eye(n))>identity_tolerance:
        raise GeneralizedLaurentError("Spectral projectors do not sum to identity")
    records.sort(key=lambda p:(p.pole.real,p.pole.imag))
    return GeneralizedLaurentRepresentation(A.copy(),tuple(records),
        None if B is None else B.copy(),None if C is None else C.copy(),
        None if D is None else D.copy(),int(quadrature_order))


def resolvent_from_laurent(model,s):
    out=np.zeros_like(model.A)
    for p in model.poles:
        den=complex(s)-p.pole
        if den==0: raise ZeroDivisionError("s is a pole")
        for k,pk in enumerate(p.coefficients,1): out+=pk/den**k
    return out


def effective_operator_from_laurent(model,s):
    if model.B is None or model.C is None or model.D is None: raise ValueError("B/C/D unavailable")
    out=model.D.copy()
    for p in model.poles:
        den=complex(s)-p.pole
        if den==0: raise ZeroDivisionError("s is a pole")
        for k,rk in enumerate(p.transfer_coefficients,1): out+=rk/den**k
    return out


def exponential_from_laurent(model,t):
    t=float(t)
    if t<0 or not np.isfinite(t): raise ValueError("t must be finite and >=0")
    out=np.zeros_like(model.A)
    for p in model.poles:
        inner=np.zeros_like(model.A)
        for k,pk in enumerate(p.coefficients,1): inner+=t**(k-1)/factorial(k-1)*pk
        out+=np.exp(p.pole*t)*inner
    return out


def memory_kernel_from_laurent(model,t):
    if model.B is None or model.C is None: raise ValueError("B/C unavailable")
    return model.C@exponential_from_laurent(model,t)@model.B


def matrix_moment_from_laurent(model,power):
    if power<0: raise ValueError("power must be >=0")
    out=np.zeros_like(model.A)
    for p in model.poles:
        for j,pk in enumerate(p.coefficients):
            if j<=power: out+=comb(power,j)*p.pole**(power-j)*pk
    return out


def _jordan_example_audit():
    A=np.zeros((4,4),complex); A[:3,:3]=[[-1,1,0],[0,-1,1],[0,0,-1]]; A[3,3]=-4
    B=np.array([[1,.2],[.3,-.4],[.5,.7],[-.2,.6]],complex)
    C=np.array([[.6,-.3,.4,.2],[.1,.8,-.5,.3]],complex); D=np.diag([.1,-.2]).astype(complex)
    model=build_generalized_laurent_representation(A,[(-1,.4),(-4,.4)],B=B,C=C,D=D,quadrature_order=1024)
    I=np.eye(4,dtype=complex); re=[]; ee=[]; ke=[]; xe=[]; me=[]
    for s in (8.,-3.2,.4+.7j,-.3+1.7j):
        re.append(_rel(np.linalg.solve(s*I-A,I),resolvent_from_laurent(model,s)))
        ee.append(_rel(D+C@np.linalg.solve(s*I-A,B),effective_operator_from_laurent(model,s)))
    for t in (0.,.4,1.5):
        xe.append(_rel(expm(A*t),exponential_from_laurent(model,t)))
        ke.append(_rel(C@expm(A*t)@B,memory_kernel_from_laurent(model,t)))
    for m in range(6):
        me.append(_rel(C@np.linalg.matrix_power(A,m)@B,C@matrix_moment_from_laurent(model,m)@B))
    Ps=[p.coefficients[0] for p in model.poles]
    cross=max(_nrm(x@y) for i,x in enumerate(Ps) for y in Ps[i+1:])
    # The original 2x2 defective control from the protocol:
    # A=-I+N, P_1=I, P_2=N, Laurent order 2.
    J2=np.array([[-1.,1.],[0.,-1.]],complex)
    jordan2=build_generalized_laurent_representation(
        J2,[(-1.,.4)],quadrature_order=1024
    )
    j2=jordan2.poles[0]
    j2_P1_error=_rel(j2.coefficients[0],np.eye(2))
    j2_P2_error=_rel(j2.coefficients[1],np.array([[0.,1.],[0.,0.]],complex))
    j2_resolvent_error=max(
        _rel(np.linalg.solve(s*np.eye(2)-J2,np.eye(2)),resolvent_from_laurent(jordan2,s))
        for s in (8.,-3.2,.4+.7j)
    )
    S=np.diag([-1.,-1.]).astype(complex)
    sem=build_generalized_laurent_representation(S,[(-1,.4)],quadrature_order=1024)
    return {
      "jordan_block":{"pole":-1.,"algebraic_multiplicity":3,"laurent_order":next(p.order for p in model.poles if p.pole==-1),"contour_radius":.4,"quadrature_order":1024},
      "simple_control":{"pole":-4.,"algebraic_multiplicity":1,"laurent_order":next(p.order for p in model.poles if p.pole==-4)},
      "maximum_projector_idempotence_error":max(p.projector_residual for p in model.poles),
      "maximum_chain_recurrence_error":max(p.recurrence_residual for p in model.poles),
      "maximum_nilpotent_termination_error":max(p.termination_residual for p in model.poles),
      "projector_sum_relative_error":_rel(sum(Ps,np.zeros_like(A)),I),"cross_projector_error":cross,
      "maximum_resolvent_relative_error":max(re),"maximum_effective_operator_relative_error":max(ee),
      "maximum_exponential_relative_error":max(xe),"maximum_kernel_relative_error":max(ke),
      "maximum_six_moment_relative_error":max(me),
      "jordan2_control":{"algebraic_multiplicity":j2.algebraic_multiplicity,
        "laurent_order":j2.order,"P1_identity_relative_error":j2_P1_error,
        "P2_nilpotent_relative_error":j2_P2_error,
        "maximum_resolvent_relative_error":j2_resolvent_error},
      "semisimple_double_eigenvalue":{"algebraic_multiplicity":sem.poles[0].algebraic_multiplicity,
        "laurent_order":sem.poles[0].order,"P2_norm":_nrm((S+np.eye(2))@sem.poles[0].coefficients[0])}}


def _conditioning_surface_audit():
    from scipy.linalg import eig
    from endpoint_pole_residue import PoleResidueError,build_pole_residue_realization
    rows=[]
    for eps in (1e-4,1e-6,1e-8,1e-12,0.):
        A=np.array([[-1.,1.],[0.,-1.+eps]],complex); vals,V=eig(A)
        cond=float(np.linalg.cond(V)); gap=float(abs(vals[0]-vals[1]))
        gap_tol=1e-11*max(1.,_nrm(A)); rejected=False; reason=None
        try: build_pole_residue_realization(A,np.eye(2),np.eye(2),np.zeros((2,2)))
        except PoleResidueError as exc: rejected=True; reason=str(exc)
        rows.append({"epsilon":float(eps),"eigenvector_condition":cond,"eigenvalue_gap":gap,
          "gap_threshold":gap_tol,"condition_predicate_fires":bool(cond>1e8),
          "gap_predicate_fires":bool(gap<=gap_tol),"simple_pole_builder_rejects":rejected,
          "rejection_reason":reason})
    q={r["epsilon"]:r for r in rows}
    return {"rows":rows,"assertions":{
      "well_separated_pair_accepted":not q[1e-4]["simple_pole_builder_rejects"],
      "epsilon_1e_minus6_pair_accepted":not q[1e-6]["simple_pole_builder_rejects"],
      "epsilon_1e_minus8_rejected_by_condition":q[1e-8]["condition_predicate_fires"] and q[1e-8]["simple_pole_builder_rejects"] and not q[1e-8]["gap_predicate_fires"],
      "epsilon_1e_minus12_condition_and_gap_fire":q[1e-12]["condition_predicate_fires"] and q[1e-12]["gap_predicate_fires"] and q[1e-12]["simple_pole_builder_rejects"],
      "exact_jordan_collision_has_zero_gap_and_is_rejected":q[0.]["condition_predicate_fires"] and q[0.]["gap_predicate_fires"] and q[0.]["simple_pole_builder_rejects"]}}


def run_generalized_laurent_audit():
    j=_jordan_example_audit(); c=_conditioning_surface_audit(); s=j["semisimple_double_eigenvalue"]
    assertions={
      "Jordan3_has_laurent_order_3":j["jordan_block"]["laurent_order"]==3,
      "separate_simple_pole_has_order_1":j["simple_control"]["laurent_order"]==1,
      "jordan2_exact_protocol_control_has_order_2":j["jordan2_control"]["algebraic_multiplicity"]==2 and j["jordan2_control"]["laurent_order"]==2,
      "jordan2_P1_identity_P2_equals_N_and_resolvent_match":j["jordan2_control"]["P1_identity_relative_error"]<1e-12 and j["jordan2_control"]["P2_nilpotent_relative_error"]<1e-12 and j["jordan2_control"]["maximum_resolvent_relative_error"]<1e-12,
      "semisimple_double_eigenvalue_has_order_1":s["algebraic_multiplicity"]==2 and s["laurent_order"]==1 and s["P2_norm"]<1e-12,
      "projector_idempotence_sum_and_orthogonality_hold":j["maximum_projector_idempotence_error"]<1e-12 and j["projector_sum_relative_error"]<1e-12 and j["cross_projector_error"]<1e-12,
      "jordan_chain_and_nilpotent_termination_hold":j["maximum_chain_recurrence_error"]<1e-12 and j["maximum_nilpotent_termination_error"]<1e-12,
      "resolvent_matches_direct_solve":j["maximum_resolvent_relative_error"]<1e-12,
      "effective_operator_matches_direct_schur":j["maximum_effective_operator_relative_error"]<1e-12,
      "exponential_and_kernel_match_direct_expm":j["maximum_exponential_relative_error"]<1e-12 and j["maximum_kernel_relative_error"]<1e-12,
      "six_matrix_moments_match":j["maximum_six_moment_relative_error"]<1e-12}
    assertions.update(c["assertions"])
    return {"record":"MFPT_ENDPOINT_GENERALIZED_LAURENT_JORDAN_AUDIT",
      "method":"resolvent contour quadrature; no eigenvector inverse or explicit Jordan basis",
      "definition":{"coefficient":"P_(lambda,k)=(2*pi*i)^(-1) integral (z-lambda)^(k-1) (zI-A)^(-1) dz",
        "chain":"P_(lambda,k+1)=(A-lambda*I)P_(lambda,k)",
        "kernel":"K(t)=C sum_lambda exp(lambda*t) sum_k t^(k-1)/(k-1)! P_(lambda,k) B",
        "effective_operator":"L_eff(s)=D+sum_lambda,k C P_(lambda,k) B/(s-lambda)^k",
        "moment":"A^m=sum_lambda sum_(j=0)^m binom(m,j) lambda^(m-j) P_(lambda,j+1)"},
      "jordan_audit":j,"conditioning_surface_audit":c,"assertions":assertions}
