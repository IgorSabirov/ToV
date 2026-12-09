# Exact coherent-limit audit: gamma = 0 (N=3 and N=4)

## Scope and equation

This addendum isolates the exactly coherent limit of the transient chain model. The Hamiltonian is a real symmetric nearest-neighbour chain with hopping \(J>0\), the source is site 0, and the last site \(s=N-1\) is coupled to an absorbing sink with loss rate \(\kappa>0\). There is no pure dephasing: \(\gamma=0\).

For the integrated density matrix
\[
X=\int_0^\infty \rho(t)\,dt
\]
the transient master equation gives the exact linear equation
\[
\boxed{\frac{\kappa}{2}\{P_s,X\}+i[H,X]=|0\rangle\langle0|.}
\]
The integrated site residence times are \(\tau_i=X_{ii}\), and the full mean first-passage time is \(T=\operatorname{Tr}X=\sum_i\tau_i\). All exact computations below use rational arithmetic over \(\mathbb Q\) or \(\mathbb Q(i)\); decimal input is converted through its string representation.

## Independent exact implementations

'gamma0_exact.py' contains two independent rational solvers:

1. Full \(N^2\times N^2\) complex Liouvillian solve over \(\mathbb Q(i)\), using column-major vectorisation and exact Gauss–Jordan elimination.
2. Hermitian reduction to \(N^2\) real variables over \(\mathbb Q\), with separate maps for symmetric real coordinates \(R_{ij}\) and antisymmetric imaginary coordinates \(I_{ij}\).

The two solvers agree exactly for all recorded profiles and parameter probes. The integrated populations also agree with the independent NumPy full-Liouvillian implementation in the parent 'check.py'; the maximum relative discrepancy across the eight profile instances is \(3.607\times10^{-14}\).

The real-coordinate implementation deliberately uses separate 'ridx' and 'iidx' dictionaries. This prevents the key-collision defect in the earlier candidate implementation, where identical \((i,j)\) keys for real and imaginary variables overwrote one another. The sink diagonal anticommutator also has coefficient \(\kappa\), since \((\kappa/2)\{P_s,R\}_{ss}=\kappa R_{ss}\); using \(\kappa/2\) there doubles the sink residence and corrupts the diagonal solution.

## Exact rational data: N=4 profile reversals

Parameters: \(J=1/4\), \(\kappa=1\), \(\gamma=0\). Each vector lists \((\tau_0,\tau_1,\tau_2,\tau_3)\).

| Profile A | Profile B | \(\tau_A\) | \(\tau_B\) | \(\Delta\tau_{B-A}\) | \(\Delta T\) |
|---|---|---|---|---|---:|
| (0,3,6,0) | (0,6,3,0) | (334229,2453,5,1) | (332501,725,5,1) | (−1728,−1728,0,0) | −3456 |
| (0,2,5,0) | (0,5,2,0) | (104149,1749,5,1) | (102805,405,5,1) | (−1344,−1344,0,0) | −2688 |
| (0,1,4,0) | (0,4,1,0) | (17557,1173,5,1) | (16597,213,5,1) | (−960,−960,0,0) | −1920 |

For each N=4 reversal, the source and the first internal site carry exactly half of the signed MFPT difference:
\[
\frac{\Delta\tau_0}{\Delta T}
=\frac{\Delta\tau_1}{\Delta T}=\frac12,
\qquad
\Delta\tau_2=\Delta\tau_3=0.
\]
This is specific to \(\gamma=0\) and the declared four-site family. It does not replace or contradict the earlier \(\gamma=0.01\) result, where the source accounts for approximately \(98.64\%\) of the total difference. The fraction of \(\Delta T\) residing at the source is parameter-dependent.

## Closed-form N=4 solution

For the four-site chain with onsite energies \((0,a,b,0)\), source at site 0 and sink at site 3, the exact symbolic solution of the integrated-state equation is
\[
\boxed{
\begin{aligned}
\tau_0(a,b)&=\frac1\kappa+
\frac{(a-b)^2}{J^2\kappa}+\frac{\kappa}{4J^2}
+\frac{b^2\kappa}{4J^4}+\frac{a^2b^2\kappa}{4J^6},\\[2mm]
\tau_1(a,b)&=\frac1\kappa+
\frac{(a-b)^2}{J^2\kappa}+\frac{\kappa}{4J^2}
+\frac{b^2\kappa}{4J^4},\\[2mm]
\tau_2(a,b)&=\frac1\kappa+\frac{\kappa}{4J^2},\\[2mm]
\tau_3(a,b)&=\frac1\kappa.
\end{aligned}}
\]

Under reversal \((a,b)\mapsto(b,a)\), the terms common to both orientations cancel, leaving
\[
\boxed{
\Delta\tau_0=\Delta\tau_1=
\frac{\kappa(a^2-b^2)}{4J^4},\qquad
\Delta\tau_2=\Delta\tau_3=0,
}
\]
and therefore
\[
\boxed{\Delta T=\frac{\kappa(a^2-b^2)}{2J^4}.}
\]
The signed source share is exactly \(1/2\), provided \(\Delta T\ne0\).

The symbolic driver 'derive_symbolic.py' constructs the Hermitian real/imaginary linear equations with symbolic \(a,b,J,\kappa\), solves them over the rational-function field using SymPy 1.14.0, and checks that all four N=4 formula residuals and all four reversal-identity residuals simplify identically to zero. The symbolic output is retained in 'GAMMA0_SYMBOLIC_DERIVATION.json'.

### Interpretation of the powers of J

The leading source-residence term as \(J\to0\) is
\[
\tau_0(a,b)\sim\frac{a^2b^2\kappa}{4J^6},
\]
which is invariant under reversing \(a,b\). Orientation first enters at order \(J^{-4}\), through \(b^2\kappa/(4J^4)\). Thus the two orientations can have very large and almost equal source residence times while their difference scales as \(J^{-4}\).

More precisely, for fixed nonzero \(a,b,\kappa\),
\[
1-\frac{\tau_0(b,a)}{\tau_0(a,b)}
\sim \frac{b^2-a^2}{a^2b^2}J^2.
\]
For \(a=3,b=6\), the coefficient is \(1/12\). This is the orientation-sensitive asymptotic; it is not the isolated two-level \(\Delta^2/J^2\) rule.

## N=3 closed form

For the three-site chain \((0,D,0)\), source at site 0 and sink at site 2:
\[
\boxed{
\begin{aligned}
\tau_0(D)&=\frac1\kappa+\frac{\kappa}{4J^2}
+\frac{D^2\kappa}{4J^4},\\
\tau_1(D)&=\frac1\kappa+\frac{\kappa}{4J^2},\\
\tau_2(D)&=\frac1\kappa.
\end{aligned}}
\]
Changing \(D=3\) to \(D=6\) changes only the source:
\[
\Delta\tau_0=\Delta T=\frac{(6^2-3^2)\kappa}{4J^4},
\qquad \Delta\tau_1=\Delta\tau_2=0.
\]
At \(J=1/4,\kappa=1\), the exact residence vectors are \((581,5,1)\) and \((2309,5,1)\), with \(\Delta T=1728\). Therefore N=3 and N=4 have different spatial decompositions: N=3 puts the entire difference at the source, whereas N=4 profile reversal splits it equally between source and site 1 in the coherent limit.

## Exact J and kappa controls

For \((0,3,6,0)\leftrightarrow(0,6,3,0)\):

| J | \(\kappa\) | \(\Delta\tau_0\) | \(\Delta\tau_1\) | \(\Delta T\) | Source share |
|---:|---:|---:|---:|---:|---:|
| 1/4 | 1 | −1728 | −1728 | −3456 | 1/2 |
| 1/8 | 1 | −27648 | −27648 | −55296 | 1/2 |
| 1/4 | 2 | −3456 | −3456 | −6912 | 1/2 |

For \(\kappa=1\), exact rational solves at \(J=1/4,1/8,1/16,1/32,1/64\) give:
\[
\begin{aligned}
\tau_{0,36}(J)&=\frac{81}{J^6}+\frac9{J^4}
+\frac{37}{4J^2}+1,\\
\tau_{0,63}(J)&=\frac{81}{J^6}+\frac9{4J^4}
+\frac{37}{4J^2}+1.
\end{aligned}
\]
These five exact rational points agree with the symbolic N=4 expression. Their source differences are \(-27/(4J^4)\), their site-1 differences are identical, and the total difference is \(-27/(2J^4)\).

The N=4 closed form is also cross-checked against six rational parameter probes, including a non-integer case \(a=3/2,b=7/3,J=2/5,\kappa=3/2\). The N=3 form is cross-checked against five rational probes. Exact test outcomes are recorded in 'GAMMA0_EXACT_RESULTS.json'; per-site rational values are in 'GAMMA0_EXACT_DATA.csv'.

## What this changes in the scientific interpretation

- At \(\gamma=0\), the N=4 source is not the sole carrier of the reversal asymmetry. The source and first internal site carry exactly equal signed contributions.
- At the earlier \(\gamma=0.01\) anchor, the source share is about \(98.64\%\). Dephasing therefore redistributes the spatial contributions; the source-share percentage is not a universal invariant.
- In N=4 the orientation-sensitive term is subleading in \(J\): the dominant \(J^{-6}\) term is invariant under reversal, while the difference is \(J^{-4}\).
- N=3 and N=4 differ in where the profile-dependent residence is accumulated. A scalar two-level detuning rule cannot encode this spatial redistribution.
- These statements concern the exact coherent-limit finite-chain model. They do not identify the finite-\(\gamma\) microscopic dynamical pathway or establish a universal law for arbitrary N.

## Reproduction

From repository root:

~~~bash
python experiments/EXP-mfpt-input-residence-scaling/gamma0_exact.py \
  --json /tmp/gamma0_exact_results.json \
  --csv /tmp/gamma0_exact_data.csv

python -m pip install -r experiments/EXP-mfpt-input-residence-scaling/requirements-symbolic.txt
python experiments/EXP-mfpt-input-residence-scaling/derive_symbolic.py \
  --json /tmp/gamma0_symbolic_derivation.json

python tools/reproduce.py EXP-mfpt-input-residence-scaling --profile fast
~~~

The first exact script uses only the Python standard library. The optional symbolic proof uses the pinned SymPy version. 'check.py' imports the rational audit, cross-checks every recorded exact profile against the independent NumPy solver, and includes the exact-audit assertions in the registered EXP gate.
