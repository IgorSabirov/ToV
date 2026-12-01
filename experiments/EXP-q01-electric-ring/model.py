"""Standalone Q-01 fixed-ring calculation. Energy units h; k_B = 1."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
from itertools import product
from pathlib import Path

import numpy as np


J = 1.0
KAPPA = 0.25
H = 1.0
WORDS = ("111111221212222222112121", "111112111121222221222212")
COUPLINGS = (-0.5, 0.0, 0.5)


def irreps(cutoff):
    return [(p, n - p) for n in range(cutoff + 1) for p in range(n + 1)]


def casimir(rep):
    p, q = rep
    return (p*p + p*q + q*q + 3*p + 3*q) / 3


def fusion(rep):
    p, q = rep
    return [(i,j) for i,j in ((p+1,q), (p-1,q+1), (p,q-1)) if min(i,j) >= 0]


def motifs(bits):
    return np.prod([np.roll(bits, -offset, axis=-1) for offset in range(4)], axis=0)


def transfer(length, coupling, beta):
    # States are the last three bits. Appending 1 to 111 completes one motif.
    matrix = np.zeros((8,8))
    for old, bit in product(range(8), range(2)):
        new = ((2*old) + bit) % 8
        matrix[old,new] = math.exp(-beta*coupling) if (old,bit)==(7,1) else 1.0
    return np.trace(np.linalg.matrix_power(matrix, length))


def binary_entropy(prob):
    return -prob*math.log(prob) - (1-prob)*math.log1p(-prob)


def neutral(length, beta, lam, cutoff, local_bias=0.0):
    words = np.array(list(product(range(2), repeat=length)))
    m = motifs(words)
    n4 = m.sum(axis=1)[:, None]
    cas = np.array([casimir(rep) for rep in irreps(cutoff)])[None, :]
    energy_flux = KAPPA * (length + lam*n4)*cas
    energy = J*n4 + energy_flux + local_bias*m[:, [0]]
    w = np.exp(-beta*energy)
    z = w.sum()
    prob = w / z
    mean = lambda observable: float((prob * observable).sum())
    c_mean = mean(cas)
    m_mean = mean(m[:, [0]])
    prob_a = mean(words[:, [0]])
    gamma = 1/(1+math.exp(beta*H))
    log_z = math.log(z) + length*(-beta*H + math.log(2) + 2*math.log1p(math.exp(-beta*H)))
    u = length*(H + 2*H*gamma) + mean(energy)
    local_energies = []
    for i in range(length):
        # Assign the start of a four-site term and the outgoing link to site i.
        mi = m[:, [i]]
        local_energies.append(H + 2*H*gamma + J*mean(mi) + KAPPA*mean((1+lam*mi)*cas)
                              + (local_bias*mean(mi) if i==0 else 0.0))
    return dict(log_Z=log_z, U=u, F=-log_z/beta, S=log_z+beta*u, U_site=local_energies[0],
                max_site_sum_error=abs(sum(local_energies)-u), prob_a=prob_a, prob_m=m_mean,
                prob_nontrivial_flux=mean(cas>0), mean_C2=c_mean,
                node_four_bit_entropy=binary_entropy(prob_a)+math.log(2)+2*binary_entropy(gamma),
                response=-beta*(mean(cas*m[:,[0]])-c_mean*m_mean))


def transfer_log_z(length, beta, lam, cutoff):
    z = sum(math.exp(-beta*KAPPA*length*casimir(r)) *
            transfer(length, J+KAPPA*lam*casimir(r), beta) for r in irreps(cutoff))
    return math.log(z) + length*(-beta*H + math.log(2) + 2*math.log1p(math.exp(-beta*H)))


def tail_bound(length, beta, lam, cutoff):
    n = cutoff+1
    a = beta*KAPPA*length*(1+min(lam, 0))
    first = (n+1)*math.exp(-a*(n*n/4+n))
    ratio = (n+2)/(n+1) * math.exp(-a*((2*n+1)/4+1))
    return first/(1-ratio)


def bit_balance_error(length, beta, lam, cutoff):
    # The two rows are unnormalised joint equilibrium weights. A Gibbs redraw
    # of this bit has probabilities p0,p1 conditional on all the others and R.
    words = np.array(list(product(range(2), repeat=length)))
    n4 = motifs(words).sum(axis=1)
    other = 2**(length-1)
    worst = 0.0
    for rep in irreps(cutoff):
        c = casimir(rep)
        log_w = -beta*(J+KAPPA*lam*c)*n4
        # Shift each pair separately to keep tiny states numerically visible.
        x0,x1=log_w[:other],log_w[other:]
        z=np.maximum(x0,x1)
        w0,w1=np.exp(x0-z),np.exp(x1-z)
        p1=1/(1+np.exp(x0-x1))
        p0=1/(1+np.exp(x1-x0))
        worst=max(worst, float(np.max(np.abs(w0*p1-w1*p0)/(w0*p1+w1*p0))))
    return worst


def alternant(group, rep):
    p,q=rep
    return np.linalg.det(group[:, :, None]**np.array([p+q+2, q+1, 0]))


def character_test():
    # Weyl integration: both Weyl denominators cancel against the Haar weight.
    grid=31
    a,b=np.meshgrid(np.arange(grid),np.arange(grid))
    group=np.exp(2j*np.pi*np.stack((a,b,-a-b),axis=-1).reshape(-1,3)/grid)
    rs,ss=irreps(4),irreps(5)
    left=np.array([alternant(group,r) for r in rs])
    right=np.array([alternant(group,s) for s in ss])
    haar=1/(6*grid*grid)
    plain=(left @ right.conj().T)*haar
    with_probe=((left*group.sum(axis=1)) @ right.conj().T)*haar
    identity=np.array([[int(r==s) for s in ss] for r in rs])
    coeff=np.array([[int(s in fusion(r)) for s in ss] for r in rs])
    return dict(grid=grid, pairs=len(rs)*len(ss),
                orthogonality_error=float(np.max(np.abs(plain-identity))),
                fusion_error=float(np.max(np.abs(with_probe-coeff))))


def probe_test():
    light=casimir((1,0))
    flux_pairs=np.array([(casimir(r),casimir(s)) for r in irreps(4) for s in fusion(r)])
    rows=[]
    cases=0
    worst=0.0
    for word in WORDS:
        bits=np.array([int(int(label)&1) for label in word])
        m=motifs(bits)
        for lam in COUPLINGS:
            costs=KAPPA*(1+lam*m)
            total=costs.sum()
            for start in range(len(word)):
                arcs=np.cumsum(np.roll(costs,-start))[:-1]
                for d,arc in enumerate(arcs,1):
                    estimate=float(np.min(flux_pairs[:,0]*(total-arc) + flux_pairs[:,1]*arc))
                    back=np.roll(costs,-(start+d))[:len(word)-d].sum()
                    formula=light*min(arc,total-arc)
                    worst=max(worst, abs(estimate-formula), abs(formula-light*min(back,total-back)))
                    if start==0 and d==4:
                        rows.append(dict(word=word, lam=lam, N4=int(m.sum()), arc_N4=int(m[:4].sum()),
                                         energy_with_pair_minus_neutral=estimate))
                    cases+=1
    return dict(rows=rows, comparisons=cases, maximum_error=worst)


def calculate():
    checks={}
    length,beta,cutoff=8,1.0,12
    rows=[]
    for lam in COUPLINGS:
        row=neutral(length,beta,lam,cutoff)
        plus=neutral(length,beta,lam,cutoff,0.0001)['mean_C2']
        minus=neutral(length,beta,lam,cutoff,-0.0001)['mean_C2']
        row['response_difference']=(plus-minus)/0.0002
        step=1e-5
        u_check=-(transfer_log_z(length,beta+step,lam,cutoff)-
                  transfer_log_z(length,beta-step,lam,cutoff))/(2*step)
        extended=neutral(length,beta,lam,16)
        diff=max(abs(row[k]-extended[k]) for k in extended)
        row.update(lam=lam, abs_U_derivative_error=abs(row['U']-u_check),
                   relative_Z_transfer_error=abs(math.expm1(row['log_Z']-transfer_log_z(length,beta,lam,cutoff))),
                   cutoff_max_difference=diff, omitted_Z_fraction_upper=tail_bound(length,beta,lam,cutoff),
                   bit_balance_error=bit_balance_error(length,beta,lam,cutoff))
        rows.append(row)
    cg=character_test()
    probes=probe_test()
    checks['two_routes_to_partition']=all(r['relative_Z_transfer_error']<1e-11 for r in rows)
    checks['local_and_total_energy']=all(r['max_site_sum_error']<1e-11 and r['abs_U_derivative_error']<1e-7 for r in rows)
    checks['response_derivative']=all(abs(r['response']-r['response_difference'])<1e-7 for r in rows)
    checks['response_sign']=rows[0]['response']<0 and abs(rows[1]['response'])<1e-12 and rows[2]['response']>0
    checks['gibbs_balance']=max(r['bit_balance_error'] for r in rows)<1e-11
    checks['cutoff']=all(r['cutoff_max_difference']<1e-11 and r['omitted_Z_fraction_upper']<1e-11 for r in rows)
    checks['haar_and_fusion']=max(cg['orthogonality_error'],cg['fusion_error'])<1e-11
    checks['static_pair']=probes['maximum_error']<1e-11 and probes['comparisons']==2*3*24*23
    protocol=Path(__file__).with_name('PROTOCOL.md')
    return dict(parameters=dict(L=length,beta=beta,J=J,h=H,kappa=KAPPA,cutoff=cutoff,
                                couplings=COUPLINGS), protocol_sha256=hashlib.sha256(protocol.read_bytes()).hexdigest(),
                runtime=dict(python=platform.python_version(),numpy=np.__version__),
                neutral=rows, probes=probes, character_test=cg, checks=checks)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,help='write reproducible JSON to this path')
    args=parser.parse_args()
    data=calculate()
    report=json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n'
    if args.output:
        args.output.write_text(report,encoding='utf-8')
    else:
        print(report,end='')
    raise SystemExit(0 if all(data['checks'].values()) else 1)
