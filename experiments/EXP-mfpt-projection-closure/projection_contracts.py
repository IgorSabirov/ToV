"""Executable bounded review controls A-D for the projection-closure experiment."""
from __future__ import annotations
import csv, json, math
from collections import Counter
from itertools import product
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve as scipy_solve

J, KAPPA = 0.25, 1.0

def build_liouvillian(dets, gamma):
    H=np.zeros((4,4),complex)
    H[1,1],H[2,2]=map(float,dets)
    for i in range(3): H[i,i+1]=H[i+1,i]=J
    I=np.eye(4)
    L=-1j*(np.kron(I,H)-np.kron(H.T,I))
    for i in range(4):
        P=np.zeros((4,4)); P[i,i]=1.0
        L+=gamma*(np.kron(P.T,P)-.5*np.kron(I,P)-.5*np.kron(P.T,I))
    P=np.zeros((4,4)); P[3,3]=1.0
    return L-.5*KAPPA*(np.kron(I,P)+np.kron(P.T,I))

def full_mfpt(dets,gamma):
    L=build_liouvillian(dets,gamma)
    b=np.zeros(16,complex); b[0]=1.0
    X=np.linalg.solve(-L,b).reshape((4,4),order="F")
    return float(np.trace(X).real),X,L

def check_hidden_middle_and_solver():
    middle={}
    for dets,key in [((3,6),"36"),((6,3),"63")]:
        t,X,_=full_mfpt(dets,.01)
        middle[key]={"T_full":t,"integrated_middle_population":float((X[1,1]+X[2,2]).real),
          "integrated_endpoint_population":float((X[0,0]+X[3,3]).real),
          "integrated_population_sum":float(np.trace(X).real),
          "sink_probability":float(KAPPA*X[3,3].real)}
    L=build_liouvillian((3,6),1.0)
    pop=np.array([0,5,10,15]); coh=np.array([i for i in range(16) if i not in set(pop)])
    Lpp=L[np.ix_(pop,pop)]; Lpc=L[np.ix_(pop,coh)]
    Lcp=L[np.ix_(coh,pop)]; Lcc=L[np.ix_(coh,coh)]
    p0=np.array([1,0,0,0],complex)
    xa=scipy_solve(-Lcc,Lcp)
    ma=Lpp+Lpc@xa
    ta=float(np.real(np.ones(4)@np.linalg.solve(-ma,p0)))
    ra=float(np.linalg.norm((-Lcc)@xa-Lcp))
    xg=scipy_solve(-Lcc,Lcp,assume_a="gen")
    mg=Lpp+Lpc@xg
    tg=float(np.real(np.ones(4)@np.linalg.solve(-mg,p0)))
    rg=float(np.linalg.norm((-Lcc)@xg-Lcp))
    tf=full_mfpt((3,6),1.0)[0]
    solver={"scipy_default_auto_mfpt":ta,"scipy_default_auto_block_residual":ra,
      "scipy_assume_gen_mfpt":tg,"scipy_assume_gen_block_residual":rg,
      "full_liouvillian_mfpt":tf,"default_relative_mfpt_error":ta/tf-1.0}
    return middle,solver

def clock_control():
    def zp(s): return math.pi*math.sin(2*math.pi*(s-1))
    def xi(r):
        return quad(lambda s:.25*s*zp(s)**2,1,r,epsabs=2e-13,epsrel=2e-13)[0]
    pulse,err=quad(lambda r:math.exp(xi(r)),1,2,epsabs=2e-12,epsrel=2e-12)
    return {"flat_profile_D":1.0,"sin_squared_profile_D":pulse,
      "quadrature_error_estimate":err,"difference":pulse-1.0}

def samples(w,offs):
    out=Counter(); n=len(w)
    for i in range(n): out[tuple(w[(i+d)%n] for d in offs)]+=1
    return out

def count(w,p):
    n=len(w); k=len(p)
    return sum(tuple(w[(i+j)%n] for j in range(k))==tuple(p) for i in range(n))

def r135_control(path):
    ref=json.loads(path.read_text(encoding="utf-8"))
    words=[tuple(map(int,row["word"])) for row in ref["R131_24"]["rows"]]
    n=len(words[0])
    triple_equal=all(samples(words[0],(0,d,e))==samples(words[1],(0,d,e))
      for d,e in product(range(n),repeat=2))
    contiguous_equal=all(samples(words[0],tuple(range(k)))==samples(words[1],tuple(range(k)))
      for k in (1,2,3))
    rows=[]; traces=[]
    for w in words:
        n12=count(w,(1,2)); n21=count(w,(2,1))
        n212=count(w,(2,1,2)); n121=count(w,(1,2,1))
        n2121=count(w,(2,1,2,1)); n1212=count(w,(1,2,1,2))
        fw=sum(count(w,(a,(a+1)%3,a,(a+1)%3)) for a in range(3))
        bw=sum(count(w,((a+1)%3,a,(a+1)%3,a)) for a in range(3))
        rows.append({"word":"".join(map(str,w)),"N12":n12,"N21":n21,
          "N212":n212,"N121":n121,"N2121":n2121,"N1212":n1212,
          "M_plus":fw+bw,"M_minus":fw-bw,
          "L2":n-2*n12+n21+n212+n121-n2121,
          "N011_offsets_013":samples(w,(0,1,3))[(0,1,1)]})
        S=np.roll(np.eye(n),1,axis=0)
        P=[np.diag(np.asarray(w)==j).astype(complex) for j in range(3)]
        tr=np.trace(P[1]@S@P[2]@S@P[1]@S@P[2]@np.linalg.matrix_power(S.T,3))
        traces.append(float(tr.real))
    lengths=[x["lengths"] for x in ref["R131_24"]["rows"]]
    return {"all_three_point_displacements_equal":triple_equal,
      "contiguous_1_2_3_gram_marginals_equal":contiguous_equal,
      "three_point_displacement_comparisons":n*n,"rows":rows,
      "operator_trace_N2121":traces,"upstream_ADD_event_lengths":lengths,
      "upstream_ADD_event_lengths_status":"PINNED_UPSTREAM_REFERENCE_NOT_RERUN_BY_THIS_TOV_SCRIPT",
      "upstream_reference_record_valid":lengths==[[24,19,23],[24,19,24]]}

def g9_control(path):
    with path.open(newline="",encoding="utf-8") as f: rows=list(csv.DictReader(f))
    ratios=[]; dj=0.0; ident=0.0
    for r in rows:
        ja,jb=float(r["J_eff_A"]),float(r["J_eff_B"])
        ta,tb=float(r["delta_T_A"]),float(r["delta_T_B"])
        q=float(r["delta_T_ratio_A_over_B"])
        dj=max(dj,abs(ja-jb)); ident=max(ident,abs(q-ta/tb)); ratios.append(q)
    return {"rows":len(rows),"all_reversed_pairs_have_same_J_eff":dj==0.0,
      "max_abs_J_eff_difference":dj,"max_ratio_field_identity_error":ident,
      "ratio_min":min(ratios),"ratio_max":max(ratios),
      "gamma_values":sorted({float(r["gamma"]) for r in rows}),
      "mediator_counts":sorted({int(r["mediators_m"]) for r in rows})}

def cycle_control():
    v=[.25,-3.,2.5,9.,1.,7.25]
    inc=[v[(i+1)%len(v)]-v[i] for i in range(len(v))]
    return {"period":len(v),"telescoping_increment_sum":sum(inc),
      "strictly_positive_all_increments_possible":all(x>0 for x in inc),
      "proof_status":"GENERAL_TELESCOPING_PROOF_IN_PROJECTION_CLOSURE_MD"}

def run_projection_contracts(experiment_dir):
    root=Path(experiment_dir)
    middle,solver=check_hidden_middle_and_solver()
    clock=clock_control(); cycle=cycle_control()
    g9=g9_control(root/"prior"/"G9"/"g9_heterogeneous_reversal_pairs.csv")
    r135=r135_control(root/"prior"/"R135_REFERENCE.json")
    assertions={
      "review_A_mfpt_hidden_middle_reproduced":(
        abs(middle["36"]["T_full"]-18600.737107126028)<2e-7
        and abs(middle["36"]["integrated_middle_population"]-6054.872182154543)<2e-7
        and abs(middle["63"]["T_full"]-38182.481426080536)<3e-7
        and abs(middle["63"]["integrated_middle_population"]-6321.278336903203)<3e-7),
      "review_A_scipy_default_solver_failure_frozen":(
        abs(solver["scipy_default_auto_mfpt"]-57.19402985074625)<2e-8
        and solver["scipy_default_auto_block_residual"]>3.0
        and abs(solver["full_liouvillian_mfpt"]-846.6973501318529)<2e-8),
      "review_A_scipy_general_solver_control_pass":(
        abs(solver["scipy_assume_gen_mfpt"]-solver["full_liouvillian_mfpt"])<2e-9
        and solver["scipy_assume_gen_block_residual"]<1e-12),
      "review_B_g9_eight_same_Jeff_different_MFPT_pairs":(
        g9["rows"]==8 and g9["all_reversed_pairs_have_same_J_eff"]
        and g9["ratio_min"]>1.5 and g9["ratio_max"]>2.8
        and g9["max_ratio_field_identity_error"]<1e-12),
      "review_C_clock_same_endpoints_different_duration":(
        abs(clock["flat_profile_D"]-1.0)<1e-14
        and abs(clock["sin_squared_profile_D"]-2.756959032756226)<2e-11
        and clock["difference"]>1.7),
      "review_D_R135_all_three_point_displacements_equal":(
        r135["all_three_point_displacements_equal"]
        and r135["contiguous_1_2_3_gram_marginals_equal"]),
      "review_D_R135_four_point_Mplus_distinguishes":(
        [r["M_plus"] for r in r135["rows"]]==[4,2]
        and [r["M_minus"] for r in r135["rows"]]==[0,0]
        and [r["L2"] for r in r135["rows"]]==[23,24]
        and r135["operator_trace_N2121"]==[2.0,1.0]),
      "review_D_exact_cycle_state_only_clock_no_go":(
        abs(cycle["telescoping_increment_sum"])<1e-14
        and not cycle["strictly_positive_all_increments_possible"]),
      "review_R135_upstream_dynamic_reference_pinned":r135["upstream_reference_record_valid"]}
    return {"contract":"PROJECTION_CLOSURE_REVIEW_A_TO_D",
      "status":"EXECUTABLE_BOUNDED_MATHEMATICAL_CONTROLS","assertions":assertions,
      "MFPT_middle_population_and_solver":{"profiles_gamma_0p01":middle,"solver_gamma_1_profile_36":solver},
      "G9_same_Jeff_reversal_pairs":g9,"clock_endpoint_vs_path":clock,
      "R135_low_vs_four_point":r135,"exact_cycle":cycle,
      "non_conclusions":[
        "No shared physical mechanism among MFPT, ADD/Connes and geometric clock systems is inferred.",
        "R135 ADD event-length values are imported as pinned upstream references, not rerun by this ToV script.",
        "No Q10 residual or physical hypothesis status is changed."]}

