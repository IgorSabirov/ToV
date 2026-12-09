"""Exact endpoint-population Schur scan versus a static two-level Feshbach surrogate.

Single-excitation N-site chain, onsite [0, Delta, ..., Delta, 0], uniform J,
site-projector pure dephasing gamma and terminal sink kappa=gamma/2. P retains
only endpoint populations; Q contains all other Liouville components.
"""
from __future__ import annotations
import argparse, csv, json
from pathlib import Path
import numpy as np
from scipy.linalg import eig, eigvals, expm, solve

N_DEFAULT = tuple(range(2, 9))
DELTAS = (2., 3., 4., 5., 6., 8., 10.)
GAMMAS = (1e-4, 1e-2, .05, .2, 1.)
U_GRID = np.r_[0., np.logspace(-6, 3, 37)]
T_EARLY = np.arange(0., 20.0001, .05)
T_CLOCK = np.logspace(-6, 2, 101)
T_ANCHORS = np.array([.1, 1., 3.])


def build_chain_liouvillian(n, delta, gamma, kappa=None, J=1.):
    if not isinstance(n, int) or n < 2 or not np.isfinite(delta) or gamma <= 0 or J <= 0:
        raise ValueError('Require integer N>=2, finite Delta, gamma>0 and J>0')
    kappa = gamma/2 if kappa is None else float(kappa)
    if not np.isfinite(kappa) or kappa <= 0: raise ValueError('kappa must be positive')
    e = np.zeros(n); e[1:-1] = delta
    H = np.diag(e.astype(complex))
    for i in range(n-1): H[i,i+1] = H[i+1,i] = J
    I = np.eye(n, dtype=complex)
    L = -1j*(np.kron(I,H)-np.kron(H.T,I))
    for i in range(n):
        P = np.zeros((n,n), complex); P[i,i] = 1
        L += gamma*(np.kron(P.T,P)-.5*np.kron(I,P)-.5*np.kron(P.T,I))
    Ps = np.zeros((n,n), complex); Ps[-1,-1] = 1
    L -= .5*kappa*(np.kron(I,Ps)+np.kron(Ps.T,I))
    return H, L


def endpoint_and_complement_indices(n):
    p = np.array([0,n*n-1], int); ps = set(p.tolist())
    return p, np.array([i for i in range(n*n) if i not in ps], int)


def split_endpoint_blocks(L,n):
    L = np.asarray(L, complex)
    if L.shape != (n*n,n*n): raise ValueError('Liouvillian dimension mismatch')
    p,q = endpoint_and_complement_indices(n)
    return L[np.ix_(p,p)], L[np.ix_(p,q)], L[np.ix_(q,p)], L[np.ix_(q,q)]


def endpoint_effective_operator(L,n,s):
    lpp,lpq,lqp,lqq = split_endpoint_blocks(L,n)
    matrix = complex(s) * np.eye(len(lqq), dtype=complex) - lqq
    return lpp + lpq @ np.linalg.solve(matrix, lqp)


def endpoint_memory_kernel(L,n,t):
    if t < 0: raise ValueError('t must be nonnegative')
    _,lpq,lqp,lqq = split_endpoint_blocks(L,n)
    return lpq @ expm(lqq*float(t)) @ lqp


def feshbach_endpoint_hamiltonian(H):
    n = len(H); p = np.array([0,n-1]); q = np.arange(1,n-1)
    Hpp = H[np.ix_(p,p)]
    if not len(q): return Hpp.copy()
    return Hpp + H[np.ix_(p,q)] @ solve(-H[np.ix_(q,q)],H[np.ix_(q,p)])


def _two_level_generator(H2,gamma,kappa):
    I = np.eye(2, dtype=complex)
    L = -1j*(np.kron(I,H2)-np.kron(H2.T,I))
    for i in range(2):
        P = np.zeros((2,2),complex); P[i,i]=1
        L += gamma*(np.kron(P.T,P)-.5*np.kron(I,P)-.5*np.kron(P.T,I))
    Ps = np.diag([0.,1.]).astype(complex)
    L -= .5*kappa*(np.kron(I,Ps)+np.kron(Ps.T,I))
    return L


def _kernel_spectrum(L,n):
    _,lpq,lqp,lqq = split_endpoint_blocks(L,n)
    vals,V = eig(lqq); cond = float(np.linalg.cond(V))
    if not np.isfinite(cond) or cond > 1e9: raise np.linalg.LinAlgError(f'Q eigenbasis ill-conditioned: {cond}')
    left = lpq @ V; right = solve(V,lqp)
    k0 = float(np.linalg.norm(lpq@lqp,2))
    if not np.isfinite(k0) or k0 <= 0: raise ValueError('K(0) norm must be positive')
    residues = [np.linalg.norm(left[:,j:j+1]@right[j:j+1,:],2) for j in range(len(vals))]
    return vals,left,right,k0,cond,np.asarray(residues,float)


def _kernel_from_spectrum(spc,t):
    v,l,r = spc[:3]
    return (l*np.exp(v*float(t))[None,:])@r


def _effective_from_spectrum(L,n,spc,s):
    lpp = split_endpoint_blocks(L,n)[0]
    v,l,r = spc[:3]
    return lpp + (l/(complex(s)-v)[None,:])@r


def _time_grid(gap):
    tau=1/gap; t=np.unique(np.r_[T_EARLY,tau*np.r_[T_CLOCK,T_ANCHORS],0.])
    return t,t/tau


def _case_scan(n,delta,gamma,J):
    kappa=gamma/2; H,L=build_chain_liouvillian(n,delta,gamma,kappa,J)
    H2=feshbach_endpoint_hamiltonian(H); L2=_two_level_generator(H2,gamma,kappa)
    gap=-float(np.max(eigvals(L).real)); gap2=-float(np.max(eigvals(L2).real))
    if gap<=0 or gap2<=0: raise ValueError('Generator must be stable')
    spc=_kernel_spectrum(L,n); spc2=_kernel_spectrum(L2,2)
    freq=[]; fe=[]; ae=[]; fanchors=[]
    for axis in ('positive_real','positive_imaginary'):
        for u in U_GRID:
            s=complex(J*u,0) if axis=='positive_real' else complex(0,J*u)
            an=_effective_from_spectrum(L,n,spc,s); a2=_effective_from_spectrum(L2,2,spc2,s)
            err=float(np.linalg.norm(an-a2,2)); den=max(np.linalg.norm(an,2),np.linalg.norm(a2,2),1e-300)
            rel=err/den; fe.append(rel); ae.append(err/J)
            row={'N':n,'Delta':delta,'gamma':gamma,'kappa':kappa,'axis':axis,'s_over_J':float(u),'s_re':s.real,'s_im':s.imag,'L_eff_relative_error':rel,'L_eff_abs_difference_over_J':err/J}
            for i in range(2):
                for j in range(2):
                    row[f'L_N_{i}{j}_re']=float(an[i,j].real); row[f'L_N_{i}{j}_im']=float(an[i,j].imag)
                    row[f'L_2_{i}{j}_re']=float(a2[i,j].real); row[f'L_2_{i}{j}_im']=float(a2[i,j].imag)
            freq.append(row)
            if u in (0.,1.): fanchors.append(row.copy())
    ts,xs=_time_grid(gap); kr=[]; shapes=[]; diffs=[]; envvio=0.; kan=[]
    for t,x in zip(ts,xs):
        kn=_kernel_from_spectrum(spc,t); k2=_kernel_from_spectrum(spc2,t)
        nn=float(np.linalg.norm(kn,2)); n2=float(np.linalg.norm(k2,2))
        rn=nn/spc[3]; r2=n2/spc2[3]
        en=float(np.dot(spc[5],np.exp(spc[0].real*t))/spc[3]); e2=float(np.dot(spc2[5],np.exp(spc2[0].real*t))/spc2[3])
        shape=float(np.linalg.norm(kn/spc[3]-k2/spc2[3],2)); diff=float(np.linalg.norm(kn-k2,2)/max(spc[3],spc2[3],1e-300))
        shapes.append(shape); diffs.append(diff); envvio=max(envvio,rn-en,r2-e2)
        row={'N':n,'Delta':delta,'gamma':gamma,'kappa':kappa,'t':float(t),'Jt':float(J*t),'t_over_tau_full':float(x),'K_N_norm2':nn,'K_N_norm_ratio_to_KN0':rn,'K_N_envelope_ratio_to_KN0':en,'K_2_norm2':n2,'K_2_norm_ratio_to_K20':r2,'K_2_envelope_ratio_to_K20':e2,'normalized_kernel_matrix_distance':shape,'kernel_difference_over_max_K0':diff}
        kr.append(row)
        if any(abs(t-a)<1e-12 for a in (0.,.1,1.,5.,20.)) or any(abs(x-a)<1e-10 for a in (.1,1.,3.)): kan.append(row.copy())
    directerr=0.
    _,lpq,lqp,lqq=split_endpoint_blocks(L,n); _,lpq2,lqp2,lqq2=split_endpoint_blocks(L2,2)
    for t in (0.,.1,1.,5.):
        directerr=max(directerr,float(np.linalg.norm(lpq@expm(lqq*t)@lqp-_kernel_from_spectrum(spc,t),2)/spc[3]),float(np.linalg.norm(lpq2@expm(lqq2*t)@lqp2-_kernel_from_spectrum(spc2,t),2)/spc2[3]))
    sm={'N':n,'mediators':n-2,'Delta':delta,'J':J,'gamma':gamma,'kappa':kappa,'H_eff_two_level_real':H2.real.tolist(),'J_eff_abs':float(abs(H2[0,1])),'lambda_full':gap,'lambda_two_level':gap2,'tau_full':1/gap,'tau_two_level':1/gap2,'K_N0_norm2':spc[3],'K_20_norm2':spc2[3],'K_N0_over_K_20':spc[3]/spc2[3],'L_eff_s0_relative_error':freq[0]['L_eff_relative_error'],'L_eff_max_relative_error_on_frequency_grid':max(fe),'L_eff_max_abs_difference_over_J':max(ae),'K_normalized_shape_max_distance_on_time_grid':max(shapes),'K_difference_max_over_max_K0':max(diffs),'max_spectral_vs_direct_expm_error_over_K0':directerr,'Q_eigenbasis_condition_number':spc[4],'two_level_Q_eigenbasis_condition_number':spc2[4],'time_scan_points':len(ts),'frequency_scan_points_per_axis':len(U_GRID),'kernel_envelope_max_violation':max(0.,envvio),'frequency_anchors':fanchors,'kernel_anchors':kan}
    return sm,freq,kr


def run_two_level_limit_scan(profile='deep',*,n_values=None,deltas=None,gammas=None,J=1.,include_raw=True):
    if profile not in ('fast','deep'): raise ValueError("profile must be 'fast' or 'deep'")
    ns=tuple(range(2,9)) if n_values is None and profile=='deep' else ((2,3,4) if n_values is None else tuple(int(x) for x in n_values))
    ds=DELTAS if deltas is None and profile=='deep' else ((2.,6.) if deltas is None else tuple(float(x) for x in deltas))
    gs=GAMMAS if gammas is None and profile=='deep' else ((.01,.2) if gammas is None else tuple(float(x) for x in gammas))
    if not ns or min(ns)<2 or max(ns)>8 or not ds or not gs: raise ValueError('Invalid scan grid')
    if any(g<=0 or not np.isfinite(g) for g in gs): raise ValueError('gamma values must be positive and finite')
    summaries=[]; fr=[]; kr=[]; e2=0.; env=0.; direct=0.; cond=0.; finite=True; nf=0; nk=0
    for n in ns:
        for d in ((ds[0],) if n==2 else ds):
            for g in gs:
                sm,f,k=_case_scan(n,d,g,J); summaries.append(sm); nf+=len(f); nk+=len(k)
                finite=finite and all(np.isfinite(x['L_eff_relative_error']) for x in f) and all(np.isfinite(x['K_N_norm2']) and np.isfinite(x['K_2_norm2']) for x in k)
                env=max(env,sm['kernel_envelope_max_violation']); direct=max(direct,sm['max_spectral_vs_direct_expm_error_over_K0']); cond=max(cond,sm['Q_eigenbasis_condition_number'])
                if n==2: e2=max(e2,sm['L_eff_s0_relative_error'],sm['L_eff_max_relative_error_on_frequency_grid'],sm['K_normalized_shape_max_distance_on_time_grid'],sm['K_difference_max_over_max_K0'],abs(sm['K_N0_over_K_20']-1))
                if include_raw: fr.extend(f); kr.extend(k)
    assertions={'covers_declared_N_values_within_2_to_8':set(ns).issubset(set(range(2,9))),'includes_exact_two_level_N2_control':2 in ns,'N2_matches_two_level_Feshbach_surrogate':2 in ns and e2<1e-10,'all_full_and_two_level_generators_are_stable':all(x['lambda_full']>0 and x['lambda_two_level']>0 for x in summaries),'Q_eigenbases_are_numerically_resolved':cond<1e9,'spectral_K_matches_direct_expm':direct<1e-8,'modal_envelope_bounds_sampled_K':env<1e-9,'all_frequency_and_kernel_samples_are_finite':finite}
    return {'record':'MFPT_ENDPOINT_TWO_LEVEL_LIMIT_N2_TO_N8','profile':profile,'model':{'chain':'single-excitation nearest-neighbour chain','onsite':'[0, Delta, ..., Delta, 0]','links':'uniform J','local_dephasing':'gamma on every site; off-diagonal rho_ij decays at gamma','terminal_sink':'kappa=gamma/2 at site N-1','initial_source':'site 0','vectorization':'column-major / Fortran order','projection_P':'two endpoint populations |0><0| and |N-1><N-1|','projection_Q':'all remaining N^2-2 Liouville components, including internal populations and coherences'},'two_level_reference':{'method':'static Hilbert-space Feshbach/Schur complement at E=0 on endpoint states','H_eff':'H_PP + H_PQ (0-H_QQ)^(-1) H_QP','open_system_caveat':'dephasing and sink are applied after Hamiltonian reduction; this is not exact elimination of dissipative mediators'},'scan_grid':{'N_values':list(ns),'Delta_values':list(ds),'gamma_values':list(gs),'J':J,'kappa_rule':'gamma/2','frequency_s_over_J':[float(x) for x in U_GRID],'frequency_axes':['positive_real','positive_imaginary'],'time_grid':{'absolute_Jt':'uniform 0..20 step 0.05','full_population_clock':'t/tau_full=1e-6..1e2, 101 log points plus 0.1,1,3 anchors','normalization':'each kernel norm divided by its own ||K(0)||_2'},'case_count':len(summaries),'frequency_row_count':nf,'kernel_row_count':nk,'raw_rows_retained_in_memory':bool(include_raw)},'case_summaries':summaries,'max_errors':{'N2_exact_control':e2,'max_modal_envelope_violation':env,'max_spectral_vs_direct_expm_over_K0':direct,'max_Q_eigenbasis_condition_number':cond},'assertions':assertions,**({'_frequency_rows':fr,'_kernel_rows':kr} if include_raw else {})}


def write_two_level_limit_scan(outdir,result):
    out=Path(outdir); out.mkdir(parents=True,exist_ok=True); rows=result['case_summaries']
    fields=['N','mediators','Delta','J','gamma','kappa','J_eff_abs','lambda_full','lambda_two_level','tau_full','tau_two_level','K_N0_norm2','K_20_norm2','K_N0_over_K_20','L_eff_s0_relative_error','L_eff_max_relative_error_on_frequency_grid','L_eff_max_abs_difference_over_J','K_normalized_shape_max_distance_on_time_grid','K_difference_max_over_max_K0','max_spectral_vs_direct_expm_error_over_K0','Q_eigenbasis_condition_number','time_scan_points','frequency_scan_points_per_axis']
    with (out/'TWO_LEVEL_LIMIT_SUMMARY.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows({k:r[k] for k in fields} for r in rows)
    pub={k:v for k,v in result.items() if not k.startswith('_')}
    (out/'TWO_LEVEL_LIMIT_SCAN_RESULTS.json').write_text(json.dumps(pub,ensure_ascii=False,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    for key,filename in (('_frequency_rows','TWO_LEVEL_LIMIT_L_EFF.csv'),('_kernel_rows','TWO_LEVEL_LIMIT_KERNEL.csv')):
        rr=result.get(key,[])
        if rr:
            with (out/filename).open('w',newline='',encoding='utf-8') as f:
                w=csv.DictWriter(f,fieldnames=list(rr[0])); w.writeheader(); w.writerows(rr)


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--profile',choices=('fast','deep'),default='deep'); p.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parent); p.add_argument('--retain-raw',action='store_true'); p.add_argument('--n-values',type=str,default=None); a=p.parse_args()
    ns=None if a.n_values is None else tuple(int(x) for x in a.n_values.split(',') if x.strip())
    result=run_two_level_limit_scan(a.profile,n_values=ns,include_raw=a.retain_raw); print(json.dumps({k:v for k,v in result.items() if not k.startswith('_')},ensure_ascii=False,indent=2,sort_keys=True)); write_two_level_limit_scan(a.output_dir,result)
    required={k:v for k,v in result['assertions'].items() if k not in ('includes_exact_two_level_N2_control','N2_matches_two_level_Feshbach_surrogate') or 2 in result['scan_grid']['N_values']}
    raise SystemExit(0 if all(required.values()) else 1)

if __name__=='__main__': main()
