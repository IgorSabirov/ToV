#!/usr/bin/env python3
"""Exact-rational coherent-limit (gamma=0) audit for the MFPT experiment.

The primary solver works over Q(i) on the full n^2 transient Liouvillian.
A second independent solver uses Hermiticity and a real Q-valued n^2 system.
Only the Python standard library is required.
"""
from __future__ import annotations
import argparse
import csv
import json
from fractions import Fraction as F
from pathlib import Path

Z = (F(0), F(0))


def q(x):
    return x if isinstance(x, F) else F(str(x))


def ca(x, y):
    return (x[0] + y[0], x[1] + y[1])


def cm(x, y):
    return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])


def cd(x, y):
    d = y[0]*y[0] + y[1]*y[1]
    if d == 0:
        raise ZeroDivisionError("exact complex division by zero")
    return ((x[0]*y[0] + x[1]*y[1])/d,
            (x[1]*y[0] - x[0]*y[1])/d)


def solve_q(A, b):
    n = len(A)
    if n == 0 or len(b) != n or any(len(r) != n for r in A):
        raise ValueError("expected square rational system")
    M = [A[i][:] + [b[i]] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            raise ValueError(f"singular rational matrix at column {c}")
        M[c], M[p] = M[p], M[c]
        d = M[c][c]
        M[c] = [x/d for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [x-f*y for x,y in zip(M[r],M[c])]
    return [M[i][n] for i in range(n)]


def solve_qi(A, b):
    n = len(A)
    if n == 0 or len(b) != n or any(len(r) != n for r in A):
        raise ValueError("expected square Q(i) system")
    M = [A[i][:] + [b[i]] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c,n) if M[r][c] != Z),None)
        if p is None:
            raise ValueError(f"singular Q(i) matrix at column {c}")
        M[c],M[p] = M[p],M[c]
        d = M[c][c]
        M[c] = [cd(x,d) for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != Z:
                f = M[r][c]
                nf = (-f[0],-f[1])
                M[r] = [ca(x,cm(nf,y)) for x,y in zip(M[r],M[c])]
    return [M[i][n] for i in range(n)]


def exact_gamma0_complex(energies, J, kappa):
    """Solve [kappa/2 {P,X} + i[H,X]]=|0><0| over Q(i)."""
    e = [q(x) for x in energies]
    n, hop, loss = len(e), q(J), q(kappa)
    if n < 2 or hop <= 0 or loss <= 0:
        raise ValueError("require N>=2, J>0 and kappa>0")
    H = [[F(0) for _ in range(n)] for _ in range(n)]
    for i,v in enumerate(e):
        H[i][i] = v
    for i in range(n-1):
        H[i][i+1] = H[i+1][i] = hop
    sink, dim = n-1, n*n
    A = [[Z for _ in range(dim)] for _ in range(dim)]
    for row in range(dim):
        i,j = row % n,row // n
        for col in range(dim):
            k,l = col % n,col // n
            comm = (H[i][k] if l == j else F(0)) - (H[l][j] if i == k else F(0))
            damp = F(int(i == sink and k == sink and l == j)
                     + int(i == k and j == sink and l == sink))
            A[row][col] = (loss*damp/2,comm)
    rhs = [((F(int(i==0)),F(0))) for i in range(dim)]
    x = solve_qi(A,rhs)
    out = [x[i*(n+1)][0] for i in range(n)]
    if any(x[i*(n+1)][1] for i in range(n)):
        raise ArithmeticError("non-real diagonal in Hermitian integrated state")
    return out


def exact_gamma0_hermitian(energies, J, kappa):
    """Independent real solve with separate R/I index maps (no key collision)."""
    e=[q(x) for x in energies]
    n,hop,loss=len(e),q(J),q(kappa)
    if n<2 or hop<=0 or loss<=0:
        raise ValueError("require N>=2, J>0 and kappa>0")
    H=[[F(0) for _ in range(n)] for _ in range(n)]
    for i,v in enumerate(e): H[i][i]=v
    for i in range(n-1): H[i][i+1]=H[i+1][i]=hop
    rkeys=[(i,j) for i in range(n) for j in range(i,n)]
    ikeys=[(i,j) for i in range(n) for j in range(i+1,n)]
    ri={v:i for i,v in enumerate(rkeys)}
    ii={v:len(rkeys)+i for i,v in enumerate(ikeys)}
    dim=n*n
    def R(i,j): return (ri[(min(i,j),max(i,j))],F(1))
    def I(i,j):
        if i==j: return None
        return (ii[(min(i,j),max(i,j))],F(1 if i<j else -1))
    rows,rhs=[],[]
    def add(terms,value):
        row=[F(0)]*dim
        for k,v in terms: row[k]+=v
        rows.append(row); rhs.append(value)
    sink=n-1
    # Real equations: k/2{P,R} - [H,I] = |0><0|, i<=j.
    for i in range(n):
        for j in range(i,n):
            terms=[]
            sm=int(i==sink)+int(j==sink)
            if sm:
                k,sg=R(i,j); terms.append((k,loss*sm*sg/2))
            for k in range(n):
                if H[i][k]:
                    v=I(k,j)
                    if v is not None: terms.append((v[0],-H[i][k]*v[1]))
                if H[k][j]:
                    v=I(i,k)
                    if v is not None: terms.append((v[0],H[k][j]*v[1]))
            add(terms,F(int(i==0 and j==0)))
    # Imaginary equations: k/2{P,I} + [H,R] = 0, i<j.
    for i in range(n):
        for j in range(i+1,n):
            terms=[]
            sm=int(i==sink)+int(j==sink)
            if sm:
                v=I(i,j); terms.append((v[0],loss*sm*v[1]/2))
            for k in range(n):
                if H[i][k]:
                    v=R(k,j); terms.append((v[0],H[i][k]*v[1]))
                if H[k][j]:
                    v=R(i,k); terms.append((v[0],-H[k][j]*v[1]))
            add(terms,F(0))
    x=solve_q(rows,rhs)
    return [x[ri[(i,i)]] for i in range(n)]


def n3_formula(D,J,kappa):
    D,J,kappa=map(q,(D,J,kappa))
    return 1/kappa+kappa/(4*J**2)+D**2*kappa/(4*J**4)


def n4_formula(a,b,J,kappa):
    a,b,J,kappa=map(q,(a,b,J,kappa))
    c=1/kappa+(a-b)**2/(J**2*kappa)+kappa/(4*J**2)
    return [c+b**2*kappa/(4*J**4)+a**2*b**2*kappa/(4*J**6),
            c+b**2*kappa/(4*J**4),
            1/kappa+kappa/(4*J**2),1/kappa]


def run_audit():
    profiles=[
        ([0,3,6,0],[0,6,3,0],"N4_3_6_reversal"),
        ([0,2,5,0],[0,5,2,0],"N4_2_5_reversal"),
        ([0,1,4,0],[0,4,1,0],"N4_1_4_reversal"),
        ([0,3,0],[0,6,0],"N3_3_6"),
    ]
    cases=[]
    for A,B,name in profiles:
        x,y=exact_gamma0_complex(A,F(1,4),1),exact_gamma0_complex(B,F(1,4),1)
        if x!=exact_gamma0_hermitian(A,F(1,4),1) or y!=exact_gamma0_hermitian(B,F(1,4),1):
            raise AssertionError("independent rational solvers disagree: "+name)
        d=[v-u for u,v in zip(x,y)]
        dt=sum(d,F(0))
        cases.append({"name":name,"energies_A":A,"energies_B":B,
          "tau_A":[str(v) for v in x],"tau_B":[str(v) for v in y],
          "delta_tau_B_minus_A":[str(v) for v in d],"delta_MFPT":str(dt),
          "source_share":str(d[0]/dt) if dt else None,
          "site1_share":str(d[1]/dt) if len(d)>1 and dt else None})
    n4checks=[]
    probes=[(3,6,F(1,4),1),(2,5,F(1,4),1),(1,4,F(1,4),1),
            (3,6,F(1,8),1),(3,6,F(1,4),2),(F(3,2),F(7,3),F(2,5),F(3,2))]
    for a,b,J,k in probes:
        x=exact_gamma0_complex([0,a,b,0],J,k)
        y=exact_gamma0_hermitian([0,a,b,0],J,k)
        f=n4_formula(a,b,J,k)
        if x!=y or x!=f: raise AssertionError("N=4 closed form mismatch")
        n4checks.append({"a":str(q(a)),"b":str(q(b)),"J":str(q(J)),"kappa":str(q(k)),
                         "tau":[str(v) for v in x],"formula_matches_both_solvers":True})
    n3checks=[]
    for D,J,k in [(3,F(1,4),1),(6,F(1,4),1),(3,F(1,8),1),(6,F(1,8),1),(F(5,2),F(2,5),F(3,2))]:
        x=exact_gamma0_complex([0,D,0],J,k)
        f=[n3_formula(D,J,k),1/q(k)+q(k)/(4*q(J)**2),1/q(k)]
        if x!=exact_gamma0_hermitian([0,D,0],J,k) or x!=f:
            raise AssertionError("N=3 closed form mismatch")
        n3checks.append({"D":str(q(D)),"J":str(q(J)),"kappa":str(q(k)),
                         "tau":[str(v) for v in x],"formula_matches_both_solvers":True})
    scaling=[]
    for J in [F(1,4),F(1,8),F(1,16),F(1,32),F(1,64)]:
        x=exact_gamma0_complex([0,3,6,0],J,1)
        y=exact_gamma0_complex([0,6,3,0],J,1)
        d=[v-u for u,v in zip(x,y)]
        if d!=[-F(27,4)/J**4,-F(27,4)/J**4,F(0),F(0)]:
            raise AssertionError("exact J-scaling identity mismatch")
        scaling.append({"J":str(J),"tau_source_36":str(x[0]),"tau_source_63":str(y[0]),
          "delta_source":str(d[0]),"delta_site1":str(d[1]),"delta_MFPT":str(sum(d,F(0)))})
    controls=[]
    for J,k in [(F(1,4),2),(F(1,8),1)]:
        x=exact_gamma0_complex([0,3,6,0],J,k); y=exact_gamma0_complex([0,6,3,0],J,k)
        d=[v-u for u,v in zip(x,y)]
        controls.append({"J":str(J),"kappa":str(k),"delta_tau":[str(v) for v in d],
                         "delta_MFPT":str(sum(d,F(0))),"source_share":str(d[0]/sum(d,F(0)))})
    reversal=[]
    for a,b,J,k in probes[:3]+[probes[-1]]:
        x=exact_gamma0_complex([0,a,b,0],J,k); y=exact_gamma0_complex([0,b,a,0],J,k)
        d=[v-u for u,v in zip(x,y)]
        rhs=k*(q(a)**2-q(b)**2)/(4*q(J)**4)
        if d!=[rhs,rhs,F(0),F(0)]: raise AssertionError("reversal identity mismatch")
        reversal.append({"a":str(q(a)),"b":str(q(b)),"J":str(q(J)),"kappa":str(q(k)),
                         "delta_tau":[str(v) for v in d],"identity_rhs":str(rhs)})
    assertions={
      "two_independent_exact_solvers_agree":True,
      "N4_closed_form_matches_6_rational_probes":len(n4checks)==6,
      "N3_closed_form_matches_5_rational_probes":len(n3checks)==5,
      "N4_profile_reversal_identity_matches_4_rational_probes":len(reversal)==4,
      "all_5_J_scaling_points_match_exact_identity":len(scaling)==5,
      "N4_gamma0_source_share_equals_one_half":cases[0]["source_share"]=="1/2",
      "N4_gamma0_site1_share_equals_one_half":cases[0]["site1_share"]=="1/2",
      "N3_gamma0_difference_is_source_only":cases[3]["delta_tau_B_minus_A"][1:]==["0","0"],
    }
    return {"experiment":"EXP-mfpt-input-residence-scaling","audit":"gamma0-exact-rational-v1",
      "arithmetic":"exact fractions over Q and Q(i); no floating-point arithmetic in either solver",
      "equation":"(kappa/2){P_sink,X}+i[H,X]=|0><0|",
      "N4_closed_form":{
        "tau0":"1/kappa+(a-b)^2/(J^2*kappa)+kappa/(4*J^2)+b^2*kappa/(4*J^4)+a^2*b^2*kappa/(4*J^6)",
        "tau1":"1/kappa+(a-b)^2/(J^2*kappa)+kappa/(4*J^2)+b^2*kappa/(4*J^4)",
        "tau2":"1/kappa+kappa/(4*J^2)","tau3":"1/kappa",
        "reversal_delta_tau0_tau1":"kappa*(a^2-b^2)/(4*J^4)",
        "reversal_delta_tau2_tau3":"0",
        "reversal_delta_MFPT":"kappa*(a^2-b^2)/(2*J^4)",
        "small_J_ratio":"1-tau0(b,a)/tau0(a,b) ~ ((b^2-a^2)/(a^2*b^2))*J^2"},
      "N3_closed_form":{"tau0":"1/kappa+kappa/(4*J^2)+D^2*kappa/(4*J^4)",
        "tau1":"1/kappa+kappa/(4*J^2)","tau2":"1/kappa"},
      "exact_cases":cases,"N4_parameter_checks":n4checks,"N3_parameter_checks":n3checks,
      "J_scaling":scaling,"J_kappa_controls":controls,"profile_reversal_checks":reversal,
      "assertions":assertions}


def write_csv(path: Path, audit: dict):
    records=[]
    for c in audit["exact_cases"]:
        for profile,key in [("A","tau_A"),("B","tau_B")]:
            for site,value in enumerate(c[key]):
                records.append({"case":c["name"],"profile":profile,"site":site,"tau_integrated_exact":value})
    for x in audit["J_scaling"]:
        for profile,key,case_name in [
            ("A","tau_source_36","J_scaling_36"),
            ("B","tau_source_63","J_scaling_63"),
        ]:
            records.append({"case":case_name,"profile":profile,"site":0,
                            "tau_integrated_exact":x[key],"J":x["J"],"kappa":"1"})
    with path.open("w",newline="",encoding="utf-8") as f:
        fields=["case","profile","site","tau_integrated_exact","J","kappa"]
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(records)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--json",type=Path);p.add_argument("--csv",type=Path)
    args=p.parse_args();result=run_audit()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    if args.csv:
        args.csv.parent.mkdir(parents=True,exist_ok=True);write_csv(args.csv,result)
    print(json.dumps(result,ensure_ascii=False,indent=2))
    if not all(result["assertions"].values()): raise SystemExit(1)

if __name__=="__main__": main()
