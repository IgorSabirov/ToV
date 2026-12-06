"""Executable bounded review controls A-D for the projection-closure experiment."""
from __future__ import annotations
import csv, json, math
from collections import Counter
from itertools import product
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve as scipy_solve
from r135_add_engine import run_lengths as r135_engine_run_lengths
from r135_extended_audit import run_audit as run_r135_extended_audit
from r135_counting_scope_audit import run_audit as run_r135_counting_scope_audit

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

def cyclic_window_counts(word, width):
    """Count every directed width-word window on a ring, including overlaps."""
    w = tuple(int(x) for x in word)
    if not w:
        raise ValueError("R135 cyclic words must be non-empty")
    if width < 1:
        raise ValueError("Window width must be positive")
    n = len(w)
    return Counter(tuple(w[(i + j) % n] for j in range(width))
                   for i in range(n))


def r135_cyclic_word_observables(word):
    """Implement the exact cyclic definitions printed in R135 §4.

    Each of the L possible starting sites contributes one directed window.
    Windows may overlap and wrap across the final/initial boundary.
    """
    w = tuple(int(x) for x in word)
    if not w or any(x not in (0, 1, 2) for x in w):
        raise ValueError("R135 word must be a non-empty word over {0,1,2}")
    L0 = len(w)
    pairs = cyclic_window_counts(w, 2)
    triples = cyclic_window_counts(w, 3)
    four = cyclic_window_counts(w, 4)

    N12 = pairs[(1, 2)]
    N21 = pairs[(2, 1)]
    N212 = triples[(2, 1, 2)]
    N121 = triples[(1, 2, 1)]
    N2121 = four[(2, 1, 2, 1)]
    N1212 = four[(1, 2, 1, 2)]

    # R135: n_→ = sum_a N_(a,a+1,a,a+1), indices modulo 3.
    n_right = sum(
        four[(a, (a + 1) % 3, a, (a + 1) % 3)]
        for a in range(3)
    )
    # R135: n_← = sum_a N_(a+1,a,a+1,a), indices modulo 3.
    n_left = sum(
        four[((a + 1) % 3, a, (a + 1) % 3, a)]
        for a in range(3)
    )
    M_plus = n_right + n_left
    M_minus = n_right - n_left

    # Project's R135 length identity; all N's above use the same cyclic rule.
    L2 = L0 - 2*N12 + N21 + N212 + N121 - N2121
    return {
        "L0": L0, "N12": N12, "N21": N21,
        "N212": N212, "N121": N121,
        "N2121": N2121, "N1212": N1212,
        "n_right": n_right, "n_left": n_left,
        "M_plus": M_plus, "M_minus": M_minus, "L2": L2,
        "counting_rule": "cyclic; every start index once; overlaps retained",
    }


def r135_operator_trace_N2121(word):
    """Independent projector/shift trace for the directed cyclic motif 2121."""
    w = tuple(int(x) for x in word)
    n = len(w)
    S = np.roll(np.eye(n), 1, axis=0)
    P = [np.diag(np.asarray(w) == j).astype(complex) for j in range(3)]
    return np.trace(
        P[1] @ S @ P[2] @ S @ P[1] @ S @ P[2]
        @ np.linalg.matrix_power(S.T, 3)
    )


def r135_control(path):
    ref=json.loads(path.read_text(encoding="utf-8"))
    words=[tuple(map(int,row["word"])) for row in ref["R131_24"]["rows"]]
    n=len(words[0])
    triple_equal=all(samples(words[0],(0,d,e))==samples(words[1],(0,d,e))
      for d,e in product(range(n),repeat=2))
    contiguous_equal=all(samples(words[0],tuple(range(k)))==samples(words[1],tuple(range(k)))
      for k in (1,2,3))
    rows=[]; traces=[]; trace_residuals=[]
    for w in words:
        obs = r135_cyclic_word_observables(w)
        tr = r135_operator_trace_N2121(w)
        traces.append(float(tr.real))
        trace_residuals.append(float(abs(tr-obs["N2121"])))
        rows.append({"word":"".join(map(str,w)),**obs,
          "N011_offsets_013":samples(w,(0,1,3))[(0,1,1)]})
    lengths=[x["lengths"] for x in ref["R131_24"]["rows"]]
    engine_lengths = [
        r135_engine_run_lengths(w, eps=(1,-1), steps=2) for w in words
    ]
    # R135's short mirror witness is an explicit sign control for n_→/n_←.
    short_ref = ref.get("short_directional_control", {})
    short_words = [tuple(map(int,row["word"])) for row in short_ref.get("rows",[])]
    short_rows = []
    for w in short_words:
        obs = r135_cyclic_word_observables(w)
        engine_path = r135_engine_run_lengths(w, eps=(1,), steps=4)
        short_rows.append({"word":"".join(map(str,w)),**obs,
                           "engine_lengths":engine_path})
    return {"all_three_point_displacements_equal":triple_equal,
      "contiguous_1_2_3_gram_marginals_equal":contiguous_equal,
      "three_point_displacement_comparisons":n*n,"rows":rows,
      "operator_trace_N2121":traces,
      "operator_trace_N2121_max_abs_residual":max(trace_residuals,default=0.0),
      "short_directional_control":short_rows,
      "upstream_ADD_event_lengths":lengths,
      "rerun_ADD_event_lengths":engine_lengths,
      "ADD_event_lengths_rerun_matches_pinned_reference":engine_lengths==lengths,
      "ADD_engine_source":{
        "repository":"IgorSabirov/vm-lab",
        "commit":"008436d070a4fa31e43dc7e67975af12e8ad91b8",
        "path":"analysis/ADD_NEIGHBOR_SYNTHESIS_20261117/verify.py",
        "git_blob_sha1":"f60f2f07bdedaac5ecd8557bb4b85b08d9d7b951",
        "sha256":"d46a47443e610ffe42a0160aaae0487e6c0a9be9e6b96bf72ce39962cf7cf9a1"
      },
      "upstream_ADD_event_lengths_status":"RERUN_FROM_PINNED_UPSTREAM_TRANSITION_PRIMITIVES",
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
    r135_extended=run_r135_extended_audit()
    r135_extended_reference=json.loads((root/"R135_EXTENDED_AUDIT.json").read_text(encoding="utf-8"))
    r135_scope=run_r135_counting_scope_audit(root/"prior"/"R135_REFERENCE.json")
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
        and [r["N12"] for r in r135["rows"]]==[5,5]
        and [r["N21"] for r in r135["rows"]]==[5,5]
        and [r["N212"] for r in r135["rows"]]==[3,3]
        and [r["N121"] for r in r135["rows"]]==[3,3]
        and [r["N2121"] for r in r135["rows"]]==[2,1]),
      "review_D_R135_n_right_left_definitions_reproduce_directional_pair":(
        [r["n_right"] for r in r135["short_directional_control"]]==[1,0]
        and [r["n_left"] for r in r135["short_directional_control"]]==[0,1]
        and [r["M_plus"] for r in r135["short_directional_control"]]==[1,1]
        and [r["M_minus"] for r in r135["short_directional_control"]]==[1,-1]),
      "review_D_R135_add_engine_reproduces_L2_event_lengths":(
        r135["rerun_ADD_event_lengths"]==[[24,19,23],[24,19,24]]
        and r135["rerun_ADD_event_lengths"]==r135["upstream_ADD_event_lengths"]
        and [r["engine_lengths"] for r in r135["short_directional_control"]]
            ==[[8,6,8,9,10],[8,6,7,9,9]]),
      "review_D_R135_projector_trace_equals_cyclic_N2121":(
        r135["operator_trace_N2121"]==[2.0,1.0]
        and r135["operator_trace_N2121_max_abs_residual"]<1e-12),
      "review_D_exact_cycle_state_only_clock_no_go":(
        abs(cycle["telescoping_increment_sum"])<1e-14
        and not cycle["strictly_positive_all_increments_possible"]),
      "review_R135_upstream_dynamic_reference_pinned":r135["upstream_reference_record_valid"],
      "review_R135_extended_receipt_matches_recomputation":r135_extended==r135_extended_reference,
      "review_R135_second_step_event_identity_exhaustive":(
        r135_extended["exhaustive"]["words_tested"]==3279
        and r135_extended["exhaustive"]["event_count_mismatches"]==0
        and r135_extended["exhaustive"]["second_interaction_length_mismatches"]==0),
      "review_R135_two_channel_call_reduces_on_raw_ternary_domain":(
        r135_extended["exhaustive"]["single_vs_two_channel_full_state_mismatches"]==0
        and r135_extended["exhaustive"]["mask_support_violations"]==0
        and r135_extended["exhaustive"]["maximum_mask_value_seen"]==3
        and r135_extended["seeded_random"]["single_vs_two_channel_full_state_mismatches"]==0),
      "review_R135_second_channel_positive_control_activates":(
        r135_extended["channel2_activation_positive_control"]["distinguishes_second_channel"]
        and r135_extended["channel2_activation_positive_control"]["two_channel_interaction_masks"]==[12]),
      "review_R135_random_long_words_match_F2":(
        r135_extended["seeded_random"]["words_tested"]==800
        and r135_extended["seeded_random"]["formula_vs_F2_length_mismatches"]==0),
      "review_R135_later_orbit_is_not_raw_word_recurrence":(
        r135_extended["later_step_observation"]["A_B_equal_length_after_F3"]
        and r135_extended["later_step_observation"]["A_B_different_length_after_F4"]),
      "review_R135_21_21_bounded_search_is_nonidentifying":(
        r135_extended["small_integer_21_21_search"]["cyclic"]["vectors_returning_21_21"]==406
        and r135_extended["small_integer_21_21_search"]["linear_nonoverlap"]["vectors_returning_21_21"]==198
        and r135_extended["small_integer_21_21_search"]["linear_overlap"]["vectors_returning_21_21"]==208),
      "review_R135_scope_long_displaced_counts":(
        r135_scope["long_pair"]["displaced_three_point"]=={"equal":576,"total":576,"all_equal":True}
        and r135_scope["long_pair"]["displaced_four_point"]=={"equal":10272,"total":13824,"all_equal":False}
        and r135_scope["long_pair"]["contiguous_kgram_equality"]=={"1":True,"2":True,"3":True,"4":False}),
      "review_R135_scope_short_pair_is_not_full_displaced_triple_match":(
        r135_scope["short_pair"]["displaced_three_point"]=={"equal":22,"total":64,"all_equal":False}
        and r135_scope["short_pair"]["N011_offsets_013"]==[1,0]),
      "review_R135_scope_binary_Mminus_counterexample":(
        r135_scope["binary_Mminus_counterexample"]["observables"]["N1212"]==2
        and r135_scope["binary_Mminus_counterexample"]["observables"]["N2121"]==1
        and r135_scope["binary_Mminus_counterexample"]["observables"]["M_minus"]==1),
      "review_R135_scope_Mplus_period_two_not_generic_alternation":(
        r135_scope["Mplus_period_two_scope_control"]["observables"]["M_plus"]==0
        and abs(r135_scope["Mplus_period_two_scope_control"]["graph_invariants"]["J_w"]-math.sqrt(3)/2)<1e-12),
      "review_R135_scope_J_and_I_structural_blindness":(
        all(abs(x["J_w"])<1e-12 and abs(x["I_w"])<1e-12
            for x in r135_scope["long_pair"]["graph_invariants"])
        and all(abs(x["mean_trace"][0]+0.5)<1e-12
                for x in r135_scope["long_pair"]["graph_invariants"])),
      "review_R135_scope_cyclic_relabel_M_invariance":(
        r135_scope["cyclic_relabel_M_controls"]["all_three_relabels_equal"]
        and r135_scope["cyclic_relabel_M_controls"]["relabelled_Mplus_Mminus"]==[[4,0],[4,0],[4,0]]),
      "review_R135_scope_four_positive_shift_length_control":(
        r135_scope["four_forward_shift_trace_without_closure"]==
        {"L4_word_2121":2.0,"L8_word_21210000":0.0,"L24_first_witness":0.0})}
    return {"contract":"PROJECTION_CLOSURE_REVIEW_A_TO_D",
      "status":"EXECUTABLE_BOUNDED_MATHEMATICAL_CONTROLS","assertions":assertions,
      "MFPT_middle_population_and_solver":{"profiles_gamma_0p01":middle,"solver_gamma_1_profile_36":solver},
      "G9_same_Jeff_reversal_pairs":g9,"clock_endpoint_vs_path":clock,
      "R135_low_vs_four_point":r135,"exact_cycle":cycle,
      "R135_extended_dynamics":r135_extended,
      "R135_counting_scope_audit":r135_scope,
      "R135_counting_contract":{
        "source":"vm-lab@008436d070a4fa31e43dc7e67975af12e8ad91b8:analysis/R135_PHYSICAL_SECTOR_X_20261120/REPORT.md §4",
        "N_abab":"cyclic directed consecutive four-word count; each of L start sites contributes once",
        "n_right":"sum_{a=0}^2 N_(a,a+1,a,a+1), labels modulo 3",
        "n_left":"sum_{a=0}^2 N_(a+1,a,a+1,a), labels modulo 3",
        "M_plus":"n_right+n_left",
        "M_minus":"n_right-n_left",
        "L2":"L0-2*N12+N21+N212+N121-N2121",
        "overlap_and_wrap":"included"
      },
      "non_conclusions":[
        "No shared physical mechanism among MFPT, ADD/Connes and geometric clock systems is inferred.",
        "R135 ADD event-length values are rerun locally from the pinned upstream transition primitives; the full upstream verification suite is not executed.",
        "No Q10 residual or physical hypothesis status is changed."]}

