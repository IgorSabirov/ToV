"""Spectral channel responsibility and phase-independent memory-envelope audit."""
from __future__ import annotations
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment

POP = np.array([0, 5, 10, 15], dtype=int)
COH = np.array([i for i in range(16) if i not in set(POP)], dtype=int)
COHERENCE_PAIRS = tuple((i, j) for i in range(4) for j in range(i + 1, 4))
PAIR_LABELS = tuple(f"{i}{j}" for i, j in COHERENCE_PAIRS)

def split_blocks(liouvillian: np.ndarray):
    L = np.asarray(liouvillian, dtype=complex)
    if L.shape != (16, 16):
        raise ValueError("Expected a 16x16 four-site transient Liouvillian.")
    return (L[np.ix_(POP, POP)], L[np.ix_(POP, COH)],
            L[np.ix_(COH, POP)], L[np.ix_(COH, COH)])

def _pair_positions():
    positions = {int(v): k for k, v in enumerate(COH)}
    return [[positions[i + 4*j], positions[j + 4*i]] for i, j in COHERENCE_PAIRS]

def spectral_channel_decomposition(liouvillian: np.ndarray) -> dict:
    """Exact Sigma(0) sum; labels use one-to-one dominant eigenvector overlap."""
    _, Lpq, Lqp, Lqq = split_blocks(liouvillian)
    values, vectors = np.linalg.eig(Lqq)
    cond = float(np.linalg.cond(vectors))
    if not np.isfinite(cond) or cond > 1e8:
        raise np.linalg.LinAlgError(f"Ill-conditioned Q eigenbasis: {cond:.6g}")
    inverse = np.linalg.inv(vectors)
    positive = [i for i, z in enumerate(values) if z.imag > 1e-8]
    if len(positive) != 6:
        raise ValueError(f"Expected six positive-imaginary Q modes, found {len(positive)}")
    pairs = _pair_positions()
    weights = np.empty((6, 6), dtype=float)
    for row, i in enumerate(positive):
        norm2 = float(np.vdot(vectors[:, i], vectors[:, i]).real)
        for col, ix in enumerate(pairs):
            weights[row, col] = float(np.sum(np.abs(vectors[ix, i])**2) / norm2)
    rows, cols = linear_sum_assignment(-weights)
    if len(rows) != 6 or set(rows) != set(range(6)) or set(cols) != set(range(6)):
        raise RuntimeError("Could not assign the six Q modes bijectively.")
    channels, records, used = {}, {}, set()
    for row, col in zip(rows, cols):
        i = positive[int(row)]
        lam = values[i]
        dist = np.abs(values - lam.conjugate())
        dist[i] = np.inf
        j = int(np.argmin(dist))
        pair_error = float(abs(values[j] - lam.conjugate()) / max(1.0, abs(lam)))
        if j in used or values[j].imag >= 0 or pair_error > 1e-9:
            raise RuntimeError(f"Conjugate pairing failed for lambda={lam!r}")
        used.add(j)
        R = Lpq @ vectors[:, i, None] @ (inverse[i, None, :] @ Lqp)
        Rbar = Lpq @ vectors[:, j, None] @ (inverse[j, None, :] @ Lqp)
        conjugacy = float(np.linalg.norm(Rbar-R.conj(),2)/max(np.linalg.norm(R,2),1e-300))
        single = R/(-lam)
        pair = single + Rbar/(-values[j])
        imag_ratio = float(np.linalg.norm(pair.imag,2)/max(np.linalg.norm(pair.real,2),1e-300))
        if imag_ratio > 1e-8:
            raise RuntimeError(f"Conjugate pair is not real: {imag_ratio:.3e}")
        label = PAIR_LABELS[int(col)]
        channels[label] = pair.real
        records[label] = {
            "lambda_real": float(lam.real),
            "lambda_imag_abs": float(abs(lam.imag)),
            "dominant_coherence_weight": float(weights[row,col]),
            "all_coherence_weights": {PAIR_LABELS[k]:float(weights[row,k]) for k in range(6)},
            "single_mode_sigma_term_norm2": float(np.linalg.norm(single,2)),
            "conjugate_pair_sigma_norm2": float(np.linalg.norm(pair.real,2)),
            "pair_to_single_sigma_norm_ratio": float(np.linalg.norm(pair.real,2)/max(np.linalg.norm(single,2),1e-300)),
            "eigenvalue_pair_relative_error": pair_error,
            "residue_conjugacy_relative_error": conjugacy,
        }
    exact = Lpq @ np.linalg.solve(-Lqq,Lqp)
    summed = sum(channels.values())
    error = float(np.linalg.norm(summed-exact,2))
    return {
        "channels":channels, "mode_records":records, "sigma_exact":exact,
        "sigma_sum_absolute_error":error,
        "sigma_sum_relative_error":error/max(float(np.linalg.norm(exact,2)),1e-300),
        "eigenbasis_condition_number":cond,
    }

def channel_responsibility(L36: np.ndarray, L63: np.ndarray, gamma: float, *, compute_ablations: bool=False) -> dict:
    """Exact additive d_c identity; nonlinear ablations are kept separate."""
    P36,_,_,_ = split_blocks(L36)
    P63,_,_,_ = split_blocks(L63)
    if np.linalg.norm(P36-P63,2)>1e-12:
        raise ValueError("The d_c identity assumes a common L_PP block.")
    d36, d63 = spectral_channel_decomposition(L36), spectral_channel_decomposition(L63)
    s36,s63=d36["sigma_exact"],d63["sigma_exact"]
    M36,M63=-(P36+s36),-(P63+s63)
    p0=np.array([1.,0.,0.,0.],complex); ell=np.ones(4,complex)
    x36=np.linalg.solve(M36,p0)
    T36=float(np.real(ell@x36)); T63=float(np.real(ell@np.linalg.solve(M63,p0)))
    delta=T63-T36
    linear,ablations={},{}
    for label in PAIR_LABELS:
        A36,A63=d36["channels"][label],d63["channels"][label]
        dc=ell@np.linalg.solve(M63,(A63-A36)@x36)
        linear[label]={
            "d_c":float(np.real(dc)),
            "delta_A_norm2":float(np.linalg.norm(A63-A36,2)),
            "A36_norm2":float(np.linalg.norm(A36,2)),
            "A63_norm2":float(np.linalg.norm(A63,2)),
        }
        if compute_ablations:
            # Removing A_c is an algebraic counterfactual: M becomes M + A_c.
            T36a=float(np.real(ell@np.linalg.solve(M36+A36,p0)))
            T63a=float(np.real(ell@np.linalg.solve(M63+A63,p0)))
            delta_a=T63a-T36a
            ablations[label]={
                "T36_without_channel":T36a,"T63_without_channel":T63a,
                "delta_T_without_channel":delta_a,
                "sign_flip":bool(np.sign(delta_a)!=np.sign(delta)),
            }
    dsum=float(sum(v["d_c"] for v in linear.values()))
    error=abs(dsum-delta)
    scale=max(sum(abs(v["d_c"]) for v in linear.values()),1.0)
    return {
        "gamma":float(gamma),"T36_from_Sigma0":T36,"T63_from_Sigma0":T63,
        "delta_T_63_minus_36":delta,
        "linear_channel_contributions":linear,"linear_channel_sum":dsum,
        "linear_channel_sum_absolute_error":error,
        "linear_channel_sum_relative_to_total_variation":error/scale,
        "profiles":{
            "36":{"eigenbasis_condition_number":d36["eigenbasis_condition_number"],
                  "sigma_sum_relative_error":d36["sigma_sum_relative_error"],
                  "modes":d36["mode_records"]},
            "63":{"eigenbasis_condition_number":d63["eigenbasis_condition_number"],
                  "sigma_sum_relative_error":d63["sigma_sum_relative_error"],
                  "modes":d63["mode_records"]},
        },
        "ablations":ablations,
        "sign_flip_channels":[k for k,v in ablations.items() if v["sign_flip"]],
        "interpretation_limits":[
            "The six matrix contributions sum exactly to Sigma(0); labels use dominant eigenvector overlap with physical coherence pairs.",
            "The additive d_c terms can be very large and cancel.",
            "Ablation is nonlinear because the inverse is recomputed; it is not d_c or a physical Lindblad channel deletion.",
            "No unique coherence is identified as the sole cause of the MFPT reversal.",
        ],
    }

def prepare_memory_kernel_spectrum(L0: np.ndarray) -> dict:
    """Prepare the gamma-independent spectral representation of K_0(t)."""
    L0=np.asarray(L0,dtype=complex)
    if L0.shape!=(16,16): raise ValueError("Expected a 16x16 gamma=0 Liouvillian.")
    _,Lpq,Lqp,Lqq=split_blocks(L0)
    values,vectors=np.linalg.eig(Lqq)
    cond=float(np.linalg.cond(vectors))
    if not np.isfinite(cond) or cond>1e8: raise np.linalg.LinAlgError("Ill-conditioned Q eigenbasis.")
    inverse=np.linalg.inv(vectors)
    positive=[i for i,z in enumerate(values) if z.imag>1e-8]
    if len(positive)!=6: raise ValueError("Expected six positive-imaginary Q eigenvalues.")
    modes=[]; used=set()
    for i in positive:
        lam=values[i]; dist=np.abs(values-lam.conjugate()); dist[i]=np.inf
        j=int(np.argmin(dist))
        if j in used or abs(values[j]-lam.conjugate())>1e-9:
            raise RuntimeError("Could not pair conjugate memory-kernel eigenvalues.")
        used.add(j)
        R=Lpq@vectors[:,i,None]@(inverse[i,None,:]@Lqp)
        Rbar=Lpq@vectors[:,j,None]@(inverse[j,None,:]@Lqp)
        modes.append((lam,R,values[j],Rbar))
    qmask=np.zeros((16,16),complex); qmask[np.ix_(COH,COH)]=np.eye(12)
    k0=float(np.linalg.norm(Lpq@Lqp,2))
    if k0<=0: raise ZeroDivisionError("K(0) has zero norm.")
    return {"L0":L0,"Q_mask":qmask,"modes":modes,
            "K0_norm2":k0,"eigenbasis_condition_number":cond}

def reconstruct_memory_kernel(spectrum: dict, gamma: float, t: float) -> np.ndarray:
    if gamma<0 or t<0: raise ValueError("gamma and t must be nonnegative.")
    K=np.zeros((4,4),complex)
    for lam,R,lambar,Rbar in spectrum["modes"]:
        K += R*np.exp((lam-gamma)*t) + Rbar*np.exp((lambar-gamma)*t)
    return K

def evaluate_memory_tail_envelope(spectrum: dict, gamma: float) -> dict:
    """Exact spectral tail and its phase-independent triangle envelope."""
    if gamma<0: raise ValueError("gamma must be nonnegative.")
    Lg=spectrum["L0"]-float(gamma)*spectrum["Q_mask"]
    rate=-float(np.max(np.linalg.eigvals(Lg).real))
    if rate<=0: raise ValueError("Full transient generator must be strictly stable.")
    tau=1.0/rate
    K=reconstruct_memory_kernel(spectrum,gamma,tau)
    upper=0.0
    for lam,R,lambar,Rbar in spectrum["modes"]:
        upper += np.linalg.norm(R,2)*np.exp((lam.real-gamma)*tau)
        upper += np.linalg.norm(Rbar,2)*np.exp((lambar.real-gamma)*tau)
    tail=float(np.linalg.norm(K,2)/spectrum["K0_norm2"])
    envelope=float(upper/spectrum["K0_norm2"])
    return {"lambda_full":rate,"tau_full":tau,"tail_ratio":tail,
            "phase_independent_envelope":envelope,
            "envelope_upper_bound_holds":bool(tail<=envelope*(1+1e-9)+1e-14)}

def memory_envelope_scan(L36_zero: np.ndarray, L63_zero: np.ndarray, profile: str) -> dict:
    """Dense phase-resolved tail scan and a phase-free envelope."""
    n=4000 if profile=="deep" else 301
    spectra={"36":prepare_memory_kernel_spectrum(L36_zero),
             "63":prepare_memory_kernel_spectrum(L63_zero)}
    def evaluate(g):
        rows={k:evaluate_memory_tail_envelope(v,float(g)) for k,v in spectra.items()}
        kt=max(rows,key=lambda k:rows[k]["tail_ratio"])
        ke=max(rows,key=lambda k:rows[k]["phase_independent_envelope"])
        return {"gamma":float(g),"tail_ratio_max":rows[kt]["tail_ratio"],
                "tail_ratio_profile":kt,"envelope_max":rows[ke]["phase_independent_envelope"],
                "envelope_profile":ke,"by_profile":rows}
    grid=np.logspace(-6,-4,n); rows=[evaluate(g) for g in grid]
    tails=np.array([x["tail_ratio_max"] for x in rows])
    crossings=np.where((tails[:-1]-1e-2)*(tails[1:]-1e-2)<0)[0]
    boundary=6.309573444801943e-6
    post=[x for x in rows if x["gamma"]>=boundary]
    shifted={}
    for shift in (0.,.0085,.017,.0255):
        ggrid=10.**(np.linspace(-12.,5.,501)+shift)
        vals=[evaluate(g)["tail_ratio_max"] for g in ggrid]
        above=[i for i,x in enumerate(vals) if x>=1e-2]
        shifted[f"{shift:.4f}"]=float(ggrid[above[-1]]) if above else None
    return {
        "dense_grid_range":[float(grid[0]),float(grid[-1])],
        "dense_grid_points":int(n),
        "strict_adjacent_sample_crossing_count":int(len(crossings)),
        "crossing_count_is_grid_dependent":True,
        "all_dense_grid_tails_below_phase_independent_envelope":bool(
            all(x["tail_ratio_max"]<=x["envelope_max"]*(1+1e-9)+1e-14 for x in rows)),
        "max_tail_at_gamma_1e-6":evaluate(1e-6)["tail_ratio_max"],
        "max_tail_at_gamma_1e-4":evaluate(1e-4)["tail_ratio_max"],
        "max_tail_after_gamma_6p30957e-6":max(x["tail_ratio_max"] for x in post),
        "gamma_of_max_tail_after_boundary":max(post,key=lambda x:x["tail_ratio_max"])["gamma"],
        "grid_shift_last_exceedance":shifted,
        "K0_norm2_profiles":{k:float(v["K0_norm2"]) for k,v in spectra.items()},
        "eigenbasis_condition_numbers":{k:float(v["eigenbasis_condition_number"]) for k,v in spectra.items()},
    }

def generator_structure_audit(build_function, gammas: list[float], kappa: float=1.0) -> dict:
    """Verify exact gamma/profile identities for the committed four-site generator."""
    base={}; conds={}; k0s={}
    residuals={k:0.0 for k in (
        "Lpp_expected_diagonal","Lpq_gamma_independence","Lqp_gamma_independence",
        "Lqq_uniform_gamma_shift","Lpp_profile_invariance","Lpq_profile_invariance",
        "Lqp_profile_invariance","sigma_shift_identity","kernel_shift_identity",
        "eigenbasis_condition_gamma_variation")}
    for label,dets in {"36":(3,6),"63":(6,3)}.items():
        _,L0=build_function(dets,0.)
        P0,PQ0,QP0,QQ0=split_blocks(L0)
        base[label]=(P0,PQ0,QP0,QQ0)
        residuals["Lpp_expected_diagonal"]=max(
            residuals["Lpp_expected_diagonal"],
            float(np.linalg.norm(P0-np.diag([0.,0.,0.,-kappa]),2)))
        k0s[label]=float(np.linalg.norm(PQ0@QP0,2))
        conds[label]=float(np.linalg.cond(np.linalg.eig(QQ0)[1]))
        for g in gammas:
            _,Lg=build_function(dets,float(g))
            P,PQ,QP,QQ=split_blocks(Lg)
            residuals["Lpq_gamma_independence"]=max(residuals["Lpq_gamma_independence"],float(np.linalg.norm(PQ-PQ0,2)))
            residuals["Lqp_gamma_independence"]=max(residuals["Lqp_gamma_independence"],float(np.linalg.norm(QP-QP0,2)))
            residuals["Lqq_uniform_gamma_shift"]=max(residuals["Lqq_uniform_gamma_shift"],float(np.linalg.norm(QQ-(QQ0-g*np.eye(12)),2)))
            residuals["Lpp_profile_invariance"]=max(residuals["Lpp_profile_invariance"],float(np.linalg.norm(P-P0,2)))
            c=float(np.linalg.cond(np.linalg.eig(QQ)[1]))
            residuals["eigenbasis_condition_gamma_variation"]=max(residuals["eigenbasis_condition_gamma_variation"],abs(c-conds[label]))
            for s in (0.,.17+.31j):
                a=PQ@np.linalg.solve(complex(s)*np.eye(12)-QQ,QP)
                b=PQ0@np.linalg.solve((complex(s)+g)*np.eye(12)-QQ0,QP0)
                residuals["sigma_shift_identity"]=max(residuals["sigma_shift_identity"],float(np.linalg.norm(a-b,2)))
            for t in (.01,.2):
                Kg=PQ@expm(QQ*t)@QP; K0=PQ0@expm(QQ0*t)@QP0
                residuals["kernel_shift_identity"]=max(residuals["kernel_shift_identity"],float(np.linalg.norm(Kg-np.exp(-g*t)*K0,2)))
    residuals["Lpp_profile_invariance"]=max(residuals["Lpp_profile_invariance"],float(np.linalg.norm(base["36"][0]-base["63"][0],2)))
    residuals["Lpq_profile_invariance"]=float(np.linalg.norm(base["36"][1]-base["63"][1],2))
    residuals["Lqp_profile_invariance"]=float(np.linalg.norm(base["36"][2]-base["63"][2],2))
    return {
        "identities":{
            "L_PP":"diag(0,0,0,-kappa)",
            "L_PQ_and_L_QP":"profile- and gamma-independent",
            "L_QQ":"L_QQ(0)-gamma*I",
            "Sigma":"Sigma(s;gamma)=Sigma_0(s+gamma)",
            "K":"K(t;gamma)=exp(-gamma*t)K_0(t)",
        },
        "max_residuals":residuals,"eigenbasis_condition_numbers":conds,"K0_norm2":k0s,
    }
