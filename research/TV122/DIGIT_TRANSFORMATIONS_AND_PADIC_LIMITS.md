# Digit transformations and p-adic limits

**Scope:** finite digit permutations, reversal of finite \(p\)-adic expansions, and limits of reversed truncations.  
**Status:** mathematical statements are separated from finite exhaustive checks. The checks below do not establish any BT, spectral, or physical bridge.

## 1. Conventions and spaces

Let \(p\) be prime and let
\[
x=\sum_{k=0}^{n-1}d_kp^k,\qquad d_k\in\{0,\ldots,p-1\},
\]
be the canonical representative of an element of \(\mathbb Z/p^n\mathbb Z\). Digits are indexed from the least significant digit.

Define
\[
\Phi_p(d_0,\ldots,d_{n-1})=\sum_{k=0}^{n-1}d_kp^k,
\]
and finite reversal
\[
R_n(x)=\operatorname{rev}_n(x)
=\sum_{k=0}^{n-1}d_kp^{n-1-k}.
\]

On \(\mathbb Z/p^n\mathbb Z\), use the genuine ultrametric
\[
d_n(x,y)=
\begin{cases}
0,&x=y,\\
p^{-v_p(x-y)},&x\ne y,
\end{cases}
\]
where for \(x\ne y\) the valuation is that of the nonzero residue modulo \(p^n\), hence belongs to \(\{0,\ldots,n-1\}\).

This must not be confused with either:
- the ordinary \(p\)-adic metric on the canonical integer representatives before reduction;
- the invalid truncated expression \(p^{-\min(v_p(x-y),n)}\), which assigns a nonzero distance to \(x=y\).

For a word \(w=(d_0,\ldots,d_{m-1})\), its affine cylinder map on \(\mathbb Z_p\) is
\[
f_w(x)=\Phi_p(w)+p^m x.
\]
On the full ring \(\mathbb Z_p\), this map is an exact similarity:
\[
|f_w(x)-f_w(y)|_p=p^{-m}|x-y|_p.
\]
On a finite quotient, this similarity is truncated by the quotient scale; see §4.

## 2. Digit permutations

Let \(\pi\) be a permutation of the digit alphabet \(\{0,\ldots,p-1\}\). Apply it coordinatewise:
\[
F_{\pi,n}\left(\sum_{k=0}^{n-1}d_kp^k\right)
=\sum_{k=0}^{n-1}\pi(d_k)p^k.
\]

### Proposition 2.1 — coordinatewise digit permutations are isometries

For every \(p,n,\pi\), the map \(F_{\pi,n}\) is a bijective isometry of \(\mathbb Z/p^n\mathbb Z\) with metric \(d_n\).

**Proof.** If \(x\ne y\), let \(k\) be the least digit position at which their canonical expansions differ. Then
\[
v_p(x-y)=k.
\]
Because \(\pi\) is injective, the transformed digits still agree at positions \(0,\ldots,k-1\), and differ at position \(k\). Thus
\[
v_p(F_{\pi,n}(x)-F_{\pi,n}(y))=k,
\]
so the distance is unchanged. The inverse is the coordinatewise action of \(\pi^{-1}\). \(\square\)

The same argument applies to infinite digit sequences in \(\mathbb Z_p\): every fixed finite prefix is preserved as an equality pattern, so the induced map is a bijective isometry and hence a homeomorphism.

### Affine subfamily: finite exhaustive evidence

An affine map on the finite ring has the form
\[
x\longmapsto ax+b\pmod{p^n}.
\]
The following table reports exhaustive checks of all digit permutations and all input pairs for the listed parameter pairs:

| \(p,n\) | Digit permutations | Isometries found | Affine coordinatewise permutations |
|---:|---:|---:|---|
| 2, 3 | 2 | 2 | identity; complement |
| 3, 3 | 6 | 6 | identity; complement |
| 5, 3 | 120 | 120 | identity; complement |
| 7, 2 | 5,040 | 5,040 | identity; complement |

Here complement means
\[
\pi(d)=p-1-d,\qquad
F_{\pi,n}(x)=p^n-1-x\pmod{p^n}.
\]
The tested affine parameters \((a,b)\) are respectively \((1,0)\) and \((-1,-1)\) modulo \(p^n\).

**Scope warning.** The isometry statement is proved for all \(p,n\). The affine classification in this table is only an exhaustive computational result for the four displayed parameter pairs. It is not promoted here to a theorem for all primes and lengths.

## 3. Finite reversal: exact Lipschitz constant

Equip the set of canonical representatives \(\{0,\ldots,p^n-1\}\) with the ordinary \(p\)-adic distance inherited from \(\mathbb Z_p\):
\[
d_p(x,y)=|x-y|_p.
\]
This is a metric on that finite set, but it is not the quotient metric obtained by identifying residues after applying arbitrary integer operations.

### Theorem 3.1

For every prime \(p\) and \(n\ge1\),
\[
\boxed{\operatorname{Lip}(R_n)=p^{n-1}.}
\]

**Proof.** The map \(R_n\) is a permutation of the \(p^n\) canonical digit strings, so distinct inputs have distinct outputs. Every nonzero output difference has \(p\)-adic absolute value at most \(1\). Every nonzero input difference between canonical representatives has valuation at most \(n-1\), hence distance at least \(p^{-(n-1)}\). Therefore every distance ratio is at most \(p^{n-1}\).

Equality is attained by \(x=0\) and \(y=p^{n-1}\): their input distance is \(p^{-(n-1)}\), while \(R_n(0)=0\) and \(R_n(p^{n-1})=1\), whose distance is \(1\). \(\square\)

Consequently the family \((R_n)\) has no uniform Lipschitz bound as \(n\to\infty\). This rules out a uniformly Lipschitz extension of these finite reversal maps in the same \(p\)-adic metric. It does not, by itself, rule out every possible limit on a restricted subset or under a different topology.

Exhaustive exact-rational checks for \(p=2\) gave:

| \(n\) | \(\operatorname{Lip}(R_n)\) | \(2^{n-1}\) |
|---:|---:|---:|
| 6 | 32 | 32 |
| 7 | 64 | 64 |
| 8 | 128 | 128 |

## 4. Finite quotient versus full \(\mathbb Z_p\)

For a fixed word \(w\) of length \(m\),
\[
f_w(x)-f_w(y)=p^m(x-y).
\]
Thus on \(\mathbb Z_p\) the similarity factor is exactly \(p^{-m}\).

On \(\mathbb Z/p^N\mathbb Z\), define the quotient ultrametric by
\[
d_N(x,y)=
\begin{cases}
0,&x=y,\\
p^{-v_p(x-y)},&x\ne y,
\end{cases}
\]
with valuation of a nonzero residue in \(\{0,\ldots,N-1\}\). For \(m\le N\), the correct finite-quotient formula is
\[
\boxed{
d_N(f_w(x),f_w(y))=
\begin{cases}
p^{-m}d_N(x,y),&v_p(x-y)<N-m,\\
0,&v_p(x-y)\ge N-m.
\end{cases}}
\]
In the second case multiplication by \(p^m\) sends the difference to zero modulo \(p^N\). This is quotient-scale saturation, not a failure of the full \(\mathbb Z_p\) similarity.

The expression \(p^{-\min(v_p(x-y),N)}\) is not a metric: it gives \(p^{-N}\), not zero, on the diagonal. Always define the diagonal separately.

## 5. Limits of reversed truncations

Let
\[
x=\sum_{k\ge0}d_kp^k\in\mathbb Z_p,
\qquad
R_n(x)=\sum_{k=0}^{n-1}d_kp^{n-1-k},
\]
where \(R_n(x)\) means reversal of the first \(n\) low-order digits of \(x\). The limit depends on the tail of the digit sequence.

### Theorem 5.1 — eventually constant tail

If there are \(t\ge0\) and a digit \(c\in\{0,\ldots,p-1\}\) such that \(d_k=c\) for all \(k\ge t\), then
\[
\boxed{\lim_{n\to\infty}R_n(x)
=\sum_{j=0}^{\infty}cp^j
=-\frac{c}{p-1}\quad\text{in }\mathbb Z_p.}
\]

**Proof.** Rewrite
\[
R_n(x)=\sum_{j=0}^{n-1}d_{n-1-j}p^j.
\]
For any fixed \(K\), once \(n\) is sufficiently large, the first \(K\) coefficients \(d_{n-1-j}\), \(0\le j<K\), all equal \(c\). The remaining tail is divisible by \(p^K\). Hence
\[
R_n(x)\equiv \sum_{j=0}^{K-1}cp^j\pmod{p^K}
\]
for all sufficiently large \(n\). This is precisely convergence to the displayed \(p\)-adic sum. Since \(1-p\) is a unit in \(\mathbb Z_p\), the geometric series equals \(-c/(p-1)\). \(\square\)

Examples:
- \(x=5\in\mathbb Z_2\) has eventual tail \(c=0\), so \(R_n(x)\to0\).
- \(x=-1\) has all digits \(1\) in base 2, so \(R_n(x)\to-1\).
- \(x=-3\) has eventual base-2 tail \(1\), so \(R_n(x)\to-1\).
- \(x=-2\) has eventual base-3 tail \(2\), so \(R_n(x)\to-1\).

### Theorem 5.2 — eventually periodic tail

Suppose the digit sequence is eventually periodic: for some preperiod length \(t\) and period \(r\ge1\),
\[
d_k=c_{(k-t)\bmod r}\qquad(k\ge t),
\]
where \(c_0,\ldots,c_{r-1}\) are the period digits. For each \(s\in\{0,\ldots,r-1\}\), define
\[
C_s=\sum_{j=0}^{r-1}c_{(s-1-j)\bmod r}p^j,
\qquad
L_s=\frac{C_s}{1-p^r}\in\mathbb Z_p.
\]
Then along the subsequence \(n\to\infty\) with \(n-t\equiv s\pmod r\),
\[
\boxed{R_n(x)\longrightarrow L_s.}
\]

**Proof.** For fixed \(j\), once \(n\) is large and \(n-t\equiv s\pmod r\),
\[
d_{n-1-j}=c_{(s-1-j)\bmod r}.
\]
Thus the first \(K\) digits of the reversed truncation stabilize to the first \(K\) terms of the periodic series
\[
\sum_{j\ge0}c_{(s-1-j)\bmod r}p^j.
\]
Grouping that series into blocks of length \(r\) gives \(C_s(1+p^r+p^{2r}+\cdots)=C_s/(1-p^r)\). \(\square\)

There are at most \(r\) subsequential limits. Some may coincide, so the number of distinct limits can be smaller.

### Rational examples

The digit expansions of \(1/3\in\mathbb Z_2\) and \(1/5\in\mathbb Z_3\) are eventually periodic.

For \(1/3\in\mathbb Z_2\), the digits have preperiod \(t=1\) and period \((1,0)\). The two subsequential limits are:
\[
\begin{array}{c|c}
n\bmod2&\lim R_n(1/3)\\\hline
0&-1/3\\
1&-2/3
\end{array}
\]
Their residues modulo \(2^6=64\) are \(21\) and \(42\), respectively.

For \(1/5\in\mathbb Z_3\), the digits have preperiod \(t=2\) and period \((1,2,1,0)\). The four subsequential limits are:
\[
\begin{array}{c|c|c}
n\bmod4&\lim R_n(1/5)&\text{residue modulo }3^6=729\\\hline
0&-2/5&437\\
1&-1/5&583\\
2&-3/5&291\\
3&-4/5&145
\end{array}
\]

These are subsequential limits in the \(p\)-adic topology, not ordinary real limits. The dependence on \(n\bmod r\) is a direct consequence of the periodic tail.

## 6. Reproducible computational evidence

The finite exhaustive checks used the following parameter sets:

- Digit permutations: \((p,n)=(2,3),(3,3),(5,3),(7,2)\); all \(p!\) digit permutations and all pairs of residues were checked for isometry; affine form was checked on every residue.
- Reversal Lipschitz constants: \(p=2\), \(n=6,7,8\); all pairs of canonical representatives were checked, using exact integer valuations/rational ratios.
- Periodic limits: \(1/3\in\mathbb Z_2\), \(12\le n<40\); \(1/5\in\mathbb Z_3\), \(16\le n<44\). Reversed truncations were grouped by \(n\bmod r\) and compared modulo \(p^6\) with the rational limits above.

These checks are regression evidence for the formulas, not substitutes for the proofs in §§2–5. In particular, finite tests do not establish an unrestricted affine-classification theorem.

## 7. Consequences for the ToV#122 word-coding programme

1. A finite word can be treated as a primary symbolic object; its \(p\)-adic integer is a coordinate encoding. Prefix equality is equivalent to congruence modulo \(p^k\).
2. Coordinatewise digit permutations preserve the prefix ultrametric, but generally need not be affine in the numeric coordinate.
3. Reversal is naturally an isometry only when the source prefix metric is compared with the target suffix metric. In the same \(p\)-adic metric its finite Lipschitz constant grows as \(p^{n-1}\).
4. Reversal of truncations has stable limits for eventually constant tails and finitely many subsequential limits for eventually periodic tails. This gives a precise link between finite-state periodic digit structure and \(p\)-adic limit behavior.
5. None of these results alone constructs a BT-boundary map, a Hecke operator, or a spectral intertwiner. Such a bridge still requires an explicit map of symbolic states, transition structure, boundary cylinders, and the relevant operator, together with preservation tests.

**Status discipline:** §§2, 3, 5 contain proofs under their stated assumptions; the tables in §§2, 3, 6 are finite computational checks. No new GATE is marked PASS by this document, and no existing GATES entry is modified.


## 8. Rational p-adic denominator recovery — REV-03

The rational p-adic digit recurrence, exact integer-state preperiod/period, and denominator recovery from a correctly oriented periodic block are documented separately in [REV-03_EXACT_DENOMINATOR_RECOVERY.md](REV-03_EXACT_DENOMINATOR_RECOVERY.md). The exact implementation and exhaustive regression data are kept in rev03_exact_denominator.py and REV03_EXHAUSTIVE_RESULTS.json. The distinction between the exact integer trajectory and the residue-only orbit is explicit: a shared multiplicative-order period does not make the residue labels the p-adic digit stream. This result concerns rational p-adic expansions only and does not itself provide a BT or spectral transfer.
