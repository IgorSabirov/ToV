#!/usr/bin/env python3
"""Symbolically derive the coherent gamma=0 N=3 and N=4 MFPT formulas.

Requires sympy==1.14.0 (see requirements-symbolic.txt). Solves the full
Hermitian integrated-state equations over the rational-function field.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp


def solve_hermitian(energies, J, kappa):
    n=len(energies); sink=n-1
    H=sp.zeros(n)
    for i,e in enumerate(energies): H[i,i]=e
    for i in range(n-1): H[i,i+1]=H[i+1,i]=J
    rkeys=[(i,j) for i in range(n) for j in range(i,n)]
    ikeys=[(i,j) for i in range(n) for j in range(i+1,n)]
    ri={v:i for i,v in enumerate(rkeys)}
    ii={v:len(rkeys)+i for i,v in enumerate(ikeys)}
    x=sp.symbols(f"x0:{n*n}")
    def R(i,j): return x[ri[(min(i,j),max(i,j))]]
    def I(i,j):
        if i==j: return 0
        return x[ii[(min(i,j),max(i,j))]]*(1 if i<j else -1)
    eq=[]
    # Re: kappa/2 {P,R} - [H,I] = |0><0|, i<=j.
    for i in range(n):
        for j in range(i,n):
            v=kappa*(int(i==sink)+int(j==sink))*R(i,j)/2
            for m in range(n): v-=H[i,m]*I(m,j)-I(i,m)*H[m,j]
            eq.append(sp.Eq(v,int(i==0 and j==0)))
    # Im: kappa/2 {P,I} + [H,R] = 0, i<j.
    for i in range(n):
        for j in range(i+1,n):
            v=kappa*(int(i==sink)+int(j==sink))*I(i,j)/2
            for m in range(n): v+=H[i,m]*R(m,j)-R(i,m)*H[m,j]
            eq.append(sp.Eq(v,0))
    A,b=sp.linear_eq_to_matrix(eq,x)
    sol=sp.solve_linear_system(A.row_join(b),*x)
    if sol is None or len(sol)!=n*n:
        raise RuntimeError("symbolic integrated-state system is not uniquely solvable")
    return [sp.factor(sol[x[ri[(i,i)]]]) for i in range(n)]


def derive():
    J,k,a,b,D=sp.symbols("J kappa a b D", nonzero=True)
    t4=solve_hermitian([0,a,b,0],J,k)
    c=1/k+(a-b)**2/(J**2*k)+k/(4*J**2)
    expected4=[c+b**2*k/(4*J**4)+a**2*b**2*k/(4*J**6),
               c+b**2*k/(4*J**4),1/k+k/(4*J**2),1/k]
    residual4=[sp.factor(x-y) for x,y in zip(t4,expected4)]
    if any(residual4): raise AssertionError(f"N4 formula residual: {residual4}")
    trev=[sp.factor(v.subs({a:b,b:a},simultaneous=True)) for v in t4]
    delta=[sp.factor(y-x) for x,y in zip(t4,trev)]
    expected_delta=[k*(a**2-b**2)/(4*J**4),k*(a**2-b**2)/(4*J**4),0,0]
    delta_residual=[sp.factor(x-y) for x,y in zip(delta,expected_delta)]
    if any(delta_residual): raise AssertionError(f"reversal residual: {delta_residual}")

    t3=solve_hermitian([0,D,0],J,k)
    expected3=[1/k+k/(4*J**2)+D**2*k/(4*J**4),1/k+k/(4*J**2),1/k]
    residual3=[sp.factor(x-y) for x,y in zip(t3,expected3)]
    if any(residual3): raise AssertionError(f"N3 formula residual: {residual3}")

    return {
      "engine":f"SymPy {sp.__version__}",
      "equation":"(kappa/2){P_sink,X}+i[H,X]=|0><0|",
      "arithmetic":"exact symbolic rational functions; no floating point",
      "N4":{"energies":"[0,a,b,0]","tau_sites":[sp.sstr(v) for v in t4],
            "formula_residuals":[sp.sstr(v) for v in residual4],
            "reversal_delta":[sp.sstr(v) for v in delta],
            "reversal_identity_residuals":[sp.sstr(v) for v in delta_residual],
            "leading_tau0_J_to_zero":sp.sstr(a**2*b**2*k/(4*J**6)),
            "small_J_ratio_coefficient":sp.sstr((b**2-a**2)/(a**2*b**2))},
      "N3":{"energies":"[0,D,0]","tau_sites":[sp.sstr(v) for v in t3],
            "formula_residuals":[sp.sstr(v) for v in residual3]},
      "all_symbolic_identities_exact":True
    }


def main():
    p=argparse.ArgumentParser();p.add_argument("--json",type=Path);args=p.parse_args()
    result=derive();out=json.dumps(result,ensure_ascii=False,indent=2)+"\n"
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(out,encoding="utf-8")
    print(out)

if __name__=="__main__": main()
