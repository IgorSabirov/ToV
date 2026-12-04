#!/usr/bin/env python3
"""REV-03 exact denominator recovery from periodic p-adic digits.
Standard library only. A_n are exact integers; digits are emitted
least-significant-first, so S = sum(D[k] * p**k).
"""
from __future__ import annotations
import argparse
import json
from math import gcd, isqrt
from pathlib import Path


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    return all(n % d for d in range(3, isqrt(n) + 1, 2))


def valuation_p(a: int, p: int) -> int:
    if a <= 0 or not is_prime(p):
        raise ValueError("a must be positive and p prime")
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    return v


def multiplicative_order(p: int, q: int) -> int:
    if q < 2 or gcd(p, q) != 1:
        raise ValueError("require q>=2 and gcd(p,q)=1")
    x = 1
    for k in range(1, q + 1):
        x = x * p % q
        if x == 1:
            return k
    raise AssertionError("order not found")


def exact_trajectory(a: int, q: int, p: int, max_steps: int = 100_000) -> dict:
    """Distinct exact integer states/digits up to first repeated state."""
    if not is_prime(p):
        raise ValueError("p must be prime")
    if not (q >= 2 and 0 < a < q and gcd(a, q) == 1 and gcd(p, q) == 1):
        raise ValueError("require q>=2, 0<a<q, gcd(a,q)=gcd(p,q)=1")
    if max_steps < 1:
        raise ValueError("max_steps must be positive")
    inv = pow(q, -1, p)
    A, seen, states, digits = a, {}, [], []
    for _ in range(max_steps):
        if A in seen:
            j = seen[A]
            return {"states": states, "digits": digits, "preperiod": j,
                    "period": len(states)-j, "repeat_state": A}
        seen[A] = len(states)
        states.append(A)
        d = A * inv % p
        numerator = A - q*d
        assert numerator % p == 0
        digits.append(d)
        A = numerator // p
    raise RuntimeError("no repeated exact state found")


def residue_only_digit_cycle(a: int, q: int, p: int, max_steps: int = 100_000) -> dict:
    """Diagnostic orbit on Z/qZ; labels are not necessarily p-adic digits."""
    if not is_prime(p) or q < 2 or gcd(p, q) != 1 or not 0 < a < q:
        raise ValueError("invalid p,q,a")
    inv, rem, seen, digits, residues = pow(q, -1, p), a % q, {}, [], []
    for _ in range(max_steps):
        if rem in seen:
            j = seen[rem]
            return {"residues_unique": residues, "digits_unique": digits,
                    "preperiod": j, "period": len(digits)-j}
        seen[rem] = len(digits)
        residues.append(rem)
        d = rem * inv % p
        digits.append(d)
        rem = ((rem-q*d)//p) % q
    raise RuntimeError("no residue cycle found")


def encode_period(D: list[int], p: int) -> int:
    if not is_prime(p) or not D or any(not 0 <= d < p for d in D):
        raise ValueError("require prime p and nonempty valid digit block")
    return sum(d*p**k for k, d in enumerate(D))


def recover_from_period(D: list[int], p: int) -> dict:
    """For a genuine exact period D, recover q and A_j."""
    S, r = encode_period(D, p), len(D)
    N = p**r - 1
    g = gcd(S, N)
    q = N // g
    Aj_num = -q*S
    if Aj_num % N:
        raise ValueError("block does not give an integral A_j")
    return {"period": r, "S": S, "N": N, "gcd": g, "q": q, "A_j": Aj_num//N}


def reconstruct_numerator(p: int, q: int, A_j: int, v: int) -> dict:
    """Recover p-free numerator A_v and d_v; caller supplies v_p(a)."""
    if not is_prime(p) or q < 2 or gcd(p, q) != 1 or v < 0:
        raise ValueError("invalid p,q,v")
    A_v = p*A_j % q
    if A_v == 0:
        raise ValueError("zero residue incompatible with coprime a,q")
    numerator = A_v-p*A_j
    if numerator % q:
        raise AssertionError("d_v is not integral")
    d_v = numerator//q
    if not 1 <= d_v < p:
        raise AssertionError("invalid first nonzero digit")
    return {"A_v": A_v, "d_v": d_v, "v_p_a": v, "a": p**v*A_v}


def verify_case(a: int, q: int, p: int) -> dict:
    tr = exact_trajectory(a, q, p)
    A, d = tr["states"], tr["digits"]
    j, r, v = tr["preperiod"], tr["period"], valuation_p(a, p)
    assert j == v+1 and r == multiplicative_order(p, q)
    assert -q < A[j] < 0 and all(-q < x < 0 for x in A[j:])
    D = d[j:j+r]
    assert len(D) == r
    S, N = encode_period(D, p), p**r-1
    g = gcd(S, N)
    q_rec = N//g
    assert q*S == -N*A[j] and q_rec == q
    Aj_rec = -(q_rec*S)//N
    assert Aj_rec == A[j]
    num = reconstruct_numerator(p, q, A[j], v)
    assert num["a"] == a and num["A_v"] == a//p**v
    return {"p":p,"q":q,"a":a,"v_p_a":v,"preperiod":j,"period":r,
            "states_unique":A,"digits_unique":d,"period_digits":D,
            "S_low_order_first":S,"p_power_minus_1":N,"gcd":g,
            "recovered_q":q_rec,"A_j":A[j],"A_v":num["A_v"],
            "d_v":num["d_v"],"recovered_a_given_v":num["a"]}


def prime_list_below(limit: int) -> list[int]:
    return [x for x in range(2, limit) if is_prime(x)]


def run_exhaustive(p_limit: int = 50, q_limit: int = 251) -> dict:
    by_p, total = {}, 0
    max_pre, max_period = {"value":-1,"witness":None}, {"value":-1,"witness":None}
    for p in prime_list_below(p_limit):
        count = 0
        for q in range(2, q_limit):
            if q % p == 0:
                continue
            for a in range(1, q):
                if gcd(a, q) != 1:
                    continue
                cert = verify_case(a, q, p)
                count += 1
                total += 1
                w = {"p":p,"q":q,"a":a,"period":cert["period"]}
                if cert["preperiod"] > max_pre["value"]:
                    max_pre = {"value":cert["preperiod"],"witness":w}
                if cert["period"] > max_period["value"]:
                    max_period = {"value":cert["period"],"witness":w}
        by_p[str(p)] = count
    return {"schema_version":"1.0","result_id":"REV-03-EXHAUSTIVE-2026-12-04",
            "status":"FINITE_EXHAUSTIVE_REGRESSION_PASS",
            "arithmetic":"exact Python integers; no floating point",
            "domain":{"p":f"primes below {p_limit}","q":f"2<=q<{q_limit}, p does not divide q",
                      "a":"1<=a<q, gcd(a,q)=1"},
            "case_count":total,"counts_by_p":by_p,
            "max_preperiod":max_pre,"max_period":max_period,
            "checks":["j=v_p(a)+1","r=ord_q(p)","cycle stays in (-q,0)",
                      "exact A_(j+r)=A_j","q*S=-(p^r-1)*A_j",
                      "recover q","recover A_j","recover a given v_p(a)"],
            "scope":"rational p-adic expansions only; no BT/Hecke/spectral transfer claimed"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--example", nargs=3, type=int, metavar=("A","Q","P"))
    ap.add_argument("--exhaustive", action="store_true")
    ap.add_argument("--json-out", type=Path)
    args = ap.parse_args()
    if args.example:
        print(json.dumps(verify_case(*args.example), ensure_ascii=False, indent=2))
    if args.exhaustive:
        out = run_exhaustive()
        if args.json_out:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(json.dumps(out, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
        print(json.dumps({"case_count":out["case_count"],"counts_by_p":out["counts_by_p"],
                          "max_preperiod":out["max_preperiod"],"max_period":out["max_period"],
                          "json_out":str(args.json_out) if args.json_out else None},
                         ensure_ascii=False, indent=2))
    if not args.example and not args.exhaustive:
        ap.error("choose --example A Q P and/or --exhaustive")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
