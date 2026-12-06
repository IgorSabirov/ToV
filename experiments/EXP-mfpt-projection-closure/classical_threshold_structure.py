#!/usr/bin/env python3
"""Controlled-profile and singular-limit audit for the four-site MFPT experiment.

The quantum and classical solvers are injected by check.py.  This module does
not duplicate the Lindblad generator.  It tests positional detuning effects,
the validity of pairwise sink broadening, and weak-/strong-sink limits.
"""
from __future__ import annotations

import csv
import io
import json
import math
from pathlib import Path
from typing import Any, Callable

import numpy as np
from scipy.optimize import brentq

J0 = 0.25
KAPPA0 = 1.0
GAMMA_MIN = 1e-10
GAMMA_MAX = 1e5
GRID_POINTS = 1001
TOL = 0.10


def detuning_vector(dets: tuple[float, float]) -> tuple[float, float, float]:
    d1, d2 = map(float, dets)
    return (d1, d2 - d1, -d2)


def weighted_detuning(dets: tuple[float, float]) -> float:
    return float(sum((i + 1) * d * d for i, d in enumerate(detuning_vector(dets))))


def _roots(grid: np.ndarray, values: np.ndarray, level: float,
           value_at_log: Callable[[float], float]) -> list[float]:
    ix = np.flatnonzero((values[:-1] - level) * (values[1:] - level) < 0)
    out = []
    for i in ix:
        lo, hi = math.log10(float(grid[i])), math.log10(float(grid[i + 1]))
        z = brentq(lambda x: value_at_log(x) - level, lo, hi,
                   xtol=1e-13, rtol=1e-14)
        out.append(float(10.0 ** z))
    return out


def _threshold(value: Callable[[float], float], points: int = GRID_POINTS) -> dict[str, Any]:
    grid = np.logspace(math.log10(GAMMA_MIN), math.log10(GAMMA_MAX), points)
    values = np.asarray([value(float(g)) for g in grid], dtype=float)
    good = np.abs(values - 1.0) < TOL
    tail = np.logical_and.accumulate(good[::-1])[::-1]
    candidates = np.flatnonzero(tail)
    if not len(candidates):
        raise ArithmeticError("No persistent 10% tail on the declared gamma interval")
    i = int(candidates[0])
    r09 = _roots(grid, values, 0.9, lambda z: value(10.0 ** z))
    r11 = _roots(grid, values, 1.1, lambda z: value(10.0 ** z))
    if i == 0:
        root, boundary = float(grid[0]), "lower_scan_boundary"
    elif values[i - 1] < 0.9 <= values[i]:
        root = min(r09, key=lambda x: abs(math.log(x / grid[i])))
        boundary = "ratio_equals_0.9"
    elif values[i - 1] > 1.1 >= values[i]:
        root = min(r11, key=lambda x: abs(math.log(x / grid[i])))
        boundary = "ratio_equals_1.1"
    else:
        raise ArithmeticError("Persistent-tail entry is not bracketed by a 0.9/1.1 root")
    return {
        "threshold": float(root), "boundary": boundary,
        "ratio_at_threshold": float(value(root)),
        "grid_tail_pass": bool(np.all(good[i:])),
        "max_error_after_tail": float(np.max(np.abs(values[i:] - 1.0))),
        "crossings_0p9": r09, "crossings_1p1": r11,
    }


def _first_root(value: Callable[[float], float], level: float,
                points: int = GRID_POINTS) -> float:
    grid = np.logspace(math.log10(GAMMA_MIN), math.log10(GAMMA_MAX), points)
    vals = np.asarray([value(float(g)) for g in grid])
    roots = _roots(grid, vals, level, lambda z: value(10.0 ** z))
    if not roots:
        raise ArithmeticError(f"No crossing at level {level}")
    return roots[0]


def terminal_rate_gamma0(d3: float, kappa: float) -> dict[str, float]:
    """Unique positive root of k3_sink/k3_bare=1.1.

    For a=kappa/2, the equation is
    .1*g^3 + 1.2*a*g^2 + (1.1*a^2 + .1*d3^2)*g - a*d3^2 = 0.
    """
    d3, a = abs(float(d3)), float(kappa) / 2.0
    if d3 <= 0 or kappa <= 0:
        raise ValueError("Require |d3|>0 and kappa>0")
    coef = [0.1, 1.2*a, 1.1*a*a + 0.1*d3*d3, -a*d3*d3]
    roots = np.roots(coef)
    pos = [float(x.real) for x in roots if abs(float(x.imag)) < 1e-9 and x.real > 0]
    if len(pos) != 1:
        raise ArithmeticError(f"Expected one positive cubic root, got {roots}")
    return {"gamma0": pos[0], "cubic_residual": abs(float(np.polyval(coef, pos[0]))),
            "gamma0_over_kappa": pos[0] / kappa}


def _secular_data(dets: tuple[float, float], n: int, J: float,
                  source: int, sink: int) -> dict[str, Any]:
    onsite = [0.0, *map(float, dets)]
    if len(onsite) == n - 1:
        onsite.append(0.0)
    if len(onsite) != n:
        raise ValueError("Expected n-2 internal onsite energies")
    H = np.diag(onsite)
    for i in range(n - 1):
        H[i, i + 1] = H[i + 1, i] = J
    evals, U = np.linalg.eigh(H)
    prob = np.abs(U) ** 2
    C = prob.T @ prob
    return {"evals": evals, "D": C - np.eye(n),
            "p": prob[source, :], "q": prob[sink, :]}


def _secular_mfpt(data: dict[str, Any], c: float, sink_factor: float = 1.0) -> float:
    G = c * data["D"] - np.diag(sink_factor * data["q"])
    return float(np.sum(np.linalg.solve(-G, data["p"])))


def _small_kappa_limit(dets: tuple[float, float], J: float,
                       qsolve: Callable[..., float],
                       bare: Callable[..., float]) -> dict[str, Any]:
    data = _secular_data(dets, 4, J, 0, 3)
    W = weighted_detuning(dets)
    classical = lambda c: W / (2 * J * J * c) + 4.0
    ratio = lambda c: _secular_mfpt(data, c) / classical(c)
    grid = np.logspace(-4, 9, 1400)
    vals = np.asarray([ratio(float(c)) - 0.9 for c in grid])
    ix = np.flatnonzero(vals[:-1] * vals[1:] < 0)
    if not len(ix):
        raise ArithmeticError("No small-kappa secular threshold")
    cstar = float(brentq(lambda z: ratio(10.0**z) - 0.9,
                         math.log10(grid[ix[-1]]), math.log10(grid[ix[-1]+1]),
                         xtol=1e-13, rtol=1e-14))
    cstar = 10.0**cstar
    delta = detuning_vector(dets)
    Wsrc = delta[0]**2 + 2*delta[1]**2
    sink_limit = lambda c: (Wsrc/(2*J*J*c) +
                            3*delta[2]**2/(2*J*J*(c+0.5)) + 4.0)
    bare_limit = lambda c: W/(2*J*J*c) + 4.0
    cpred = _first_scalar_root(lambda c: sink_limit(c)/bare_limit(c), 0.9)
    kval = 1e-8
    gfull = brentq(lambda g: qsolve(dets, g, J, kval)/bare(dets, g, J, kval)-0.9,
                   0.5*cstar*kval, 2*cstar*kval, xtol=1e-14, rtol=1e-14)
    persistent = _threshold(lambda g: qsolve(dets, g, J, kval)/bare(dets, g, J, kval))
    gamma0 = terminal_rate_gamma0(abs(delta[2]), kval)["gamma0"]
    return {"dets": list(map(float,dets)), "weighted_W": W,
            "secular_c_star_quantum": cstar,
            "secular_c_pred_sink_vs_bare": cpred,
            "small_kappa_gamma0_over_kappa_limit": 5.0,
            "small_kappa_finite_check": {
                "kappa": kval, "gamma_over_kappa_full": gfull/kval,
                "relative_difference_from_secular_c_star": gfull/(kval*cstar)-1,
                "persistent_tail_threshold": persistent["threshold"],
                "persistent_tail_boundary": persistent["boundary"],
                "persistent_tail_relative_difference_from_secular_c_star":
                    persistent["threshold"]/(kval*cstar)-1,
                "gamma0_over_kappa": gamma0/kval}}


def _first_scalar_root(fn: Callable[[float], float], level: float) -> float:
    grid = np.logspace(-5, 9, 1400)
    vals = np.asarray([fn(float(c))-level for c in grid])
    ix = np.flatnonzero(vals[:-1]*vals[1:] < 0)
    if not len(ix):
        raise ArithmeticError("No positive scalar root")
    i = int(ix[-1])
    return float(brentq(lambda z: fn(z)-level, grid[i], grid[i+1],
                         xtol=1e-13, rtol=1e-14))


def _large_kappa_limit(dets: tuple[float, float], J: float,
                       qsolve: Callable[..., float],
                       bare: Callable[..., float]) -> dict[str, Any]:
    data = _secular_data(dets, 3, J, 0, 2)
    W = weighted_detuning(dets)
    cq = lambda c: _secular_mfpt(data, c, sink_factor=4*J*J)
    cstar = _first_scalar_root(lambda c: cq(c)/(W/(2*J*J*c)), 0.9)
    kval = 1024.0
    gfull = brentq(lambda g: qsolve(dets, g, J, kval)/bare(dets, g, J, kval)-0.9,
                   0.5*cstar/kval, 2*cstar/kval, xtol=1e-14, rtol=1e-14)
    delta = detuning_vector(dets)
    wsrc = delta[0]**2 + 2*delta[1]**2
    cpred = 1.8*delta[2]**2 - wsrc/15.0
    return {"dets": list(map(float,dets)), "weighted_W": W,
            "secular_c_inf_quantum": cstar,
            "classical_sink_broadening_c_inf_prediction": cpred,
            "terminal_rate_gamma0_kappa_gamma0_coefficient": 20*delta[2]**2/11,
            "large_kappa_finite_check": {
                "kappa": kval, "kappa_gamma_full": kval*gfull,
                "relative_difference_from_secular_c_inf": kval*gfull/cstar-1}}


def run_classical_threshold_structure_audit(
    qsolve: Callable[..., float],
    bare: Callable[..., float],
    sink: Callable[..., float],
) -> dict[str, Any]:
    """Run controlled profiles, kappa sweep and two secular-limit derivations."""
    cache: dict[tuple, float] = {}
    def ratio(kind: str, dets: tuple[float,float], gamma: float, J: float, k: float) -> float:
        key=(kind, tuple(map(float,dets)), float(gamma), float(J), float(k))
        if key not in cache:
            if kind=="q": cache[key]=float(qsolve(dets,gamma,J,k))
            elif kind=="bare": cache[key]=float(bare(dets,gamma,J,k))
            else: cache[key]=float(sink(dets,gamma,J,k))
        return cache[key]

    def threshold_ratio(kind_num, kind_den, dets, J, k):
        return _threshold(lambda g: ratio(kind_num,dets,g,J,k)/ratio(kind_den,dets,g,J,k))

    fixed = []
    for d2, values in ((6.0,(1,2,3,4,5,5.5)),(3.0,(1,2,3,4,6))):
        for d1 in values:
            ds=(float(d1),float(d2)); th=threshold_ratio("q","bare",ds,J0,KAPPA0)
            delta=detuning_vector(ds)
            fixed.append({"d1":float(d1),"d2":float(d2),"bond_detunings":list(delta),
                          "abs_delta3":abs(delta[2]),"weighted_W":weighted_detuning(ds),
                          "gamma_thr":th["threshold"],"threshold_boundary":th["boundary"],
                          "grid_tail_pass":th["grid_tail_pass"]})

    perm=[]
    for label,ds0 in (("6_on_bond_0",(6,3)),("6_on_bond_1",(3,-3)),("6_on_bond_2",(3,6))):
        ds=tuple(map(float,ds0))
        delta=detuning_vector(ds); th=threshold_ratio("q","bare",ds,J0,KAPPA0)
        perm.append({"label":label,"d1":ds[0],"d2":ds[1],"bond_detunings":list(delta),
                     "sorted_abs_bond_detunings":sorted(abs(x) for x in delta),
                     "weighted_W":weighted_detuning(ds),"gamma_thr":th["threshold"],
                     "grid_tail_pass":th["grid_tail_pass"]})

    symmetric=[]
    for D in (2,3,4,5,6,8):
        ds=(D/2,D); th=threshold_ratio("q","bare",ds,J0,KAPPA0)
        symmetric.append({"abs_delta3":float(D),"d1":D/2,"d2":float(D),
                          "bond_detunings":list(detuning_vector(ds)),
                          "weighted_W":weighted_detuning(ds),"gamma_thr":th["threshold"]})

    kappas=(1e-4,1e-3,1e-2,.05,.25,.5,1,2,4,8,16,32,64,128,256,512,1024)
    krows=[]
    ds=(3.0,6.0)
    for k0 in kappas:
        k=float(k0)
        q_bare=threshold_ratio("q","bare",ds,J0,k)
        sink_bare=threshold_ratio("sink","bare",ds,J0,k)
        gamma_pred=_first_root(lambda g: ratio("sink",ds,g,J0,k)/ratio("bare",ds,g,J0,k),.9)
        gthr=q_bare["threshold"]
        q_over_sink=ratio("q",ds,gthr,J0,k)/ratio("sink",ds,gthr,J0,k)
        sink_over_bare=ratio("sink",ds,gthr,J0,k)/ratio("bare",ds,gthr,J0,k)
        krows.append({"kappa":k,
          "gamma0_terminal_rate_1p1":terminal_rate_gamma0(6,k)["gamma0"],
          "gamma_pred_sink_over_bare_0p9":gamma_pred,
          "gamma_sink_model_persistent_10pct":sink_bare["threshold"],
          "sink_persistent_boundary":sink_bare["boundary"],
          "gamma_thr_full_quantum_vs_bare":gthr,
          "gamma_thr_over_gamma_pred_0p9":gthr/gamma_pred,
          "Tq_over_Tsink_at_gamma_thr":q_over_sink,
          "Tsink_over_Tbare_at_gamma_thr":sink_over_bare,
          "factorization_residual_at_gamma_thr":q_over_sink*sink_over_bare-
            ratio("q",ds,gthr,J0,k)/ratio("bare",ds,gthr,J0,k),
          "full_quantum_grid_tail_pass":q_bare["grid_tail_pass"],
          "sink_grid_tail_pass":sink_bare["grid_tail_pass"]})

    profiles=((3.0,6.0),(6.0,3.0),(3.0,-3.0))
    small=[_small_kappa_limit(x,J0,
             lambda d,g,j,k:ratio("q",d,g,j,k),
             lambda d,g,j,k:ratio("bare",d,g,j,k)) for x in profiles]
    large=[_large_kappa_limit(x,J0,
             lambda d,g,j,k:ratio("q",d,g,j,k),
             lambda d,g,j,k:ratio("bare",d,g,j,k)) for x in profiles]

    high=[]
    offset=3*KAPPA0/(4*J0*J0)
    for g in (1e3,1e4,1e5):
        tq=ratio("q",ds,g,J0,KAPPA0)
        high.append({"gamma":g,
          "Tq_minus_Tbare":tq-ratio("bare",ds,g,J0,KAPPA0),
          "Tq_minus_Tsink":tq-ratio("sink",ds,g,J0,KAPPA0),
          "predicted_Tq_minus_Tbare_limit":offset})

    small_gap=small[0]["secular_c_star_quantum"]/small[0]["secular_c_pred_sink_vs_bare"]
    assertions={
      "fixed_terminal_bond_controls_keep_abs_delta3_exact":all(abs(x["abs_delta3"]-abs(x["d2"]))<1e-12 for x in fixed),
      "fixed_terminal_bond_source_side_scan_has_nonzero_threshold_spread":
        max(x["gamma_thr"] for x in fixed[:6])/min(x["gamma_thr"] for x in fixed[:6])>1.03 and
        max(x["gamma_thr"] for x in fixed[6:])/min(x["gamma_thr"] for x in fixed[6:])>1.1,
      "three_permutations_share_same_absolute_detuning_multiset":all(
        np.allclose(x["sorted_abs_bond_detunings"],[3,3,6],rtol=0,atol=1e-12) for x in perm),
      "threshold_changes_under_position_permutation":max(x["gamma_thr"] for x in perm)/min(x["gamma_thr"] for x in perm)>2.7,
      "symmetric_detuning_scale_threshold_is_monotone":all(symmetric[i+1]["gamma_thr"]>symmetric[i]["gamma_thr"] for i in range(len(symmetric)-1)),
      "terminal_rate_cubic_has_small_residual":max(terminal_rate_gamma0(6,k)["cubic_residual"] for k in kappas)<1e-8,
      "quantum_sink_bare_factorization_closes":max(x["factorization_residual_at_gamma_thr"] for x in krows)<1e-9,
      "moderate_kappa_predicted_crossing_tracks_full_quantum_threshold":max(abs(next(x for x in krows if x["kappa"]==k)["gamma_thr_over_gamma_pred_0p9"]-1) for k in (.25,.5,1,2,4))<.15,
      "small_kappa_quantum_threshold_not_predicted_by_terminal_broadening":small_gap>500 and max(abs(x["small_kappa_finite_check"]["relative_difference_from_secular_c_star"]) for x in small)<2e-6,
      "small_kappa_persistent_tail_matches_four_site_secular_limit":max(abs(x["small_kappa_finite_check"]["persistent_tail_relative_difference_from_secular_c_star"]) for x in small)<2e-5 and all(x["small_kappa_finite_check"]["persistent_tail_boundary"]=="ratio_equals_0.9" for x in small),
      "large_kappa_three_site_secular_limit_reproduces_full_lindblad_lower_0p9_crossing":max(abs(x["large_kappa_finite_check"]["relative_difference_from_secular_c_inf"]) for x in large)<2e-4,
      "large_kappa_persistent_full_quantum_tail_scales_as_2p5_kappa":(
        abs(next(x for x in krows if x["kappa"]==1024)["gamma_thr_full_quantum_vs_bare"]/1024.0-2.5)<3e-5
        and abs(next(x for x in krows if x["kappa"]==1024)["gamma_sink_model_persistent_10pct"]/1024.0-2.5)<3e-5
      ),
      "large_kappa_persistent_tail_is_upper_1p1_reentry":(
        next(x for x in krows if x["kappa"]==1024)["sink_persistent_boundary"]=="ratio_equals_1.1"
        and abs(next(x for x in krows if x["kappa"]==1024)["Tq_over_Tsink_at_gamma_thr"]-1.0)<1e-9
        and abs(next(x for x in krows if x["kappa"]==1024)["Tsink_over_Tbare_at_gamma_thr"]-1.1)<1e-9
      ),
      "small_kappa_four_site_secular_limit_reproduces_full_lindblad":max(abs(x["small_kappa_finite_check"]["relative_difference_from_secular_c_star"]) for x in small)<2e-6,
      "high_gamma_sink_broadening_asymptote_reproduced":abs(high[-1]["Tq_minus_Tbare"]-offset)<1e-5 and abs(high[-1]["Tq_minus_Tsink"])<1e-8,
      "sink_broadened_classical_tail_reentry_detected_for_large_kappa":
        next(x for x in krows if x["kappa"]==8)["sink_persistent_boundary"]=="ratio_equals_1.1" and
        next(x for x in krows if x["kappa"]==1)["sink_persistent_boundary"]=="ratio_equals_0.9"
    }
    return {"audit":"classical-threshold-deconfounding-and-singular-limits-v1",
      "fixed_terminal_bond_source_side_scan":{"J":J0,"kappa":KAPPA0,"rows":fixed},
      "same_absolute_detuning_multiset_permutations":{"multiset":[3.,3.,6.],"rows":perm},
      "symmetric_terminal_detuning_scale_scan":{"J":J0,"kappa":KAPPA0,"shape":"delta=(D3/2,D3/2,-D3)","rows":symmetric},
      "kappa_dependence_profile_36":{"profile":[3.,6.],"rows":krows},
      "small_kappa_secular_limit":{"scaling":"gamma=c*kappa; kappa*Tq -> 1^T[-(c(C-I)-diag(|U_sink,n|^2))]^-1 p_source","profiles":small},
      "large_kappa_zeno_secular_limit":{"scaling":"gamma=c/kappa; eliminate sink site, effective loss 4*J^2/kappa on site 2","profiles":large,
        "observable_scope":"The c_infinity coefficient describes the lower Tq/Tcl_bare=0.9 crossing, not the persistent-tail threshold when a later 1.1 crossing exists."},
      "large_kappa_persistent_tail_asymptote":{
        "scaling":"gamma_thr_persistent/kappa -> 2.5",
        "derivation":"For gamma=c*kappa with kappa->infinity and fixed detunings, T_cl_sink/T_cl_bare -> 1+1/(4*c); the upper 1.1 crossing is c=2.5. At this scale Tq/T_cl_sink -> 1.",
        "finite_check":next(x for x in krows if x["kappa"]==1024)
      },
      "high_gamma_asymptote":{"profile":[3.,6.],"rows":high,"limit":"Tq-Tcl_bare -> 3*kappa/(4*J^2); Tq-Tcl_sink_broadened -> 0"},
      "assertions":assertions}


def reference_payload(r: dict[str, Any]) -> dict[str, Any]:
    return {
      "audit":r["audit"],
      "fixed_terminal_bond_source_side_scan":[[x["d1"],x["d2"],x["weighted_W"],x["gamma_thr"]] for x in r["fixed_terminal_bond_source_side_scan"]["rows"]],
      "same_absolute_detuning_multiset_permutations":[[x["d1"],x["d2"],*x["bond_detunings"],x["weighted_W"],x["gamma_thr"]] for x in r["same_absolute_detuning_multiset_permutations"]["rows"]],
      "symmetric_terminal_detuning_scale_scan":[[x["abs_delta3"],x["weighted_W"],x["gamma_thr"]] for x in r["symmetric_terminal_detuning_scale_scan"]["rows"]],
      "kappa_dependence_profile_36":[[x["kappa"],x["gamma0_terminal_rate_1p1"],x["gamma_pred_sink_over_bare_0p9"],x["gamma_sink_model_persistent_10pct"],x["gamma_thr_full_quantum_vs_bare"],x["sink_persistent_boundary"]] for x in r["kappa_dependence_profile_36"]["rows"]],
      "small_kappa_limits":[[*x["dets"],x["secular_c_star_quantum"],x["secular_c_pred_sink_vs_bare"],x["small_kappa_finite_check"]["gamma_over_kappa_full"]] for x in r["small_kappa_secular_limit"]["profiles"]],
      "large_kappa_limits":[[*x["dets"],x["secular_c_inf_quantum"],x["classical_sink_broadening_c_inf_prediction"],x["large_kappa_finite_check"]["kappa_gamma_full"]] for x in r["large_kappa_zeno_secular_limit"]["profiles"]],
      "high_gamma_asymptote":[[x["gamma"],x["Tq_minus_Tbare"],x["Tq_minus_Tsink"]] for x in r["high_gamma_asymptote"]["rows"]]}


def csv_content(r: dict[str, Any]) -> str:
    f=io.StringIO(); w=csv.writer(f,lineterminator="\n")
    w.writerow(["kind","label","d1","d2","delta1","delta2","delta3","weighted_W","kappa","gamma0_terminal","gamma_pred_0p9","gamma_sink_persistent","gamma_thr_full","tail_boundary"])
    for x in r["fixed_terminal_bond_source_side_scan"]["rows"]:
        w.writerow(["fixed_terminal",f'd2={x["d2"]}:d1={x["d1"]}',x["d1"],x["d2"],*x["bond_detunings"],x["weighted_W"],1.0,"","","",x["gamma_thr"],x["threshold_boundary"]])
    for x in r["same_absolute_detuning_multiset_permutations"]["rows"]:
        w.writerow(["permutation",x["label"],x["d1"],x["d2"],*x["bond_detunings"],x["weighted_W"],1.0,"","","",x["gamma_thr"],"ratio_equals_0.9"])
    for x in r["symmetric_terminal_detuning_scale_scan"]["rows"]:
        w.writerow(["symmetric_scale",f'D3={x["abs_delta3"]}',x["d1"],x["d2"],*x["bond_detunings"],x["weighted_W"],1.0,"","","",x["gamma_thr"],"ratio_equals_0.9"])
    for x in r["kappa_dependence_profile_36"]["rows"]:
        w.writerow(["kappa_sweep","profile=(3,6)",3,6,3,3,-6,135,x["kappa"],x["gamma0_terminal_rate_1p1"],x["gamma_pred_sink_over_bare_0p9"],x["gamma_sink_model_persistent_10pct"],x["gamma_thr_full_quantum_vs_bare"],x["sink_persistent_boundary"]])
    for x in r["small_kappa_secular_limit"]["profiles"]:
        ds=tuple(x["dets"]); delta=detuning_vector(ds)
        w.writerow(["small_kappa_secular",str(ds),*ds,*delta,x["weighted_W"],1e-8,"",x["secular_c_pred_sink_vs_bare"],"",x["secular_c_star_quantum"],f'c_star={x["small_kappa_finite_check"]["gamma_over_kappa_full"]}'])
    for x in r["large_kappa_zeno_secular_limit"]["profiles"]:
        ds=tuple(x["dets"]); delta=detuning_vector(ds)
        w.writerow(["large_kappa_Zeno",str(ds),*ds,*delta,x["weighted_W"],1024.0,"",x["classical_sink_broadening_c_inf_prediction"],"",x["secular_c_inf_quantum"],f'kappa_gamma={x["large_kappa_finite_check"]["kappa_gamma_full"]}'])
    for x in r["high_gamma_asymptote"]["rows"]:
        w.writerow(["high_gamma_asymptote","profile=(3,6)",3,6,3,3,-6,135,x["gamma"],"","","",x["Tq_minus_Tbare"],f'Tq_minus_Tsink={x["Tq_minus_Tsink"]}'])
    return f.getvalue()


def validate_reference_files(r: dict[str, Any], json_path: Path, csv_path: Path) -> bool:
    try:
        expected=json.loads(json_path.read_text(encoding="utf-8"))
        actual=reference_payload(r)
        def same(a,b):
            if isinstance(a,dict) and isinstance(b,dict):
                return a.keys()==b.keys() and all(same(a[k],b[k]) for k in a)
            if isinstance(a,list) and isinstance(b,list):
                return len(a)==len(b) and all(same(x,y) for x,y in zip(a,b))
            if isinstance(a,(int,float)) and isinstance(b,(int,float)):
                return bool(np.isclose(a,b,rtol=2e-8,atol=1e-10))
            return a==b
        if not same(expected,actual):
            return False
        with csv_path.open(encoding="utf-8", newline="") as stream:
            expected_rows = list(csv.reader(stream))
        actual_rows = list(csv.reader(io.StringIO(csv_content(r))))
        if len(expected_rows) != len(actual_rows):
            return False
        for expected_row, actual_row in zip(expected_rows, actual_rows):
            if len(expected_row) != len(actual_row):
                return False
            for expected_cell, actual_cell in zip(expected_row, actual_row):
                if expected_cell == actual_cell:
                    continue
                try:
                    if not np.isclose(float(expected_cell), float(actual_cell),
                                      rtol=2e-8, atol=1e-10):
                        return False
                except ValueError:
                    if "=" not in expected_cell or "=" not in actual_cell:
                        return False
                    expected_label, expected_number = expected_cell.split("=", 1)
                    actual_label, actual_number = actual_cell.split("=", 1)
                    if expected_label != actual_label:
                        return False
                    try:
                        if not np.isclose(float(expected_number), float(actual_number),
                                          rtol=2e-8, atol=1e-10):
                            return False
                    except ValueError:
                        return False
        return True
    except (OSError,ValueError,KeyError,TypeError):
        return False
