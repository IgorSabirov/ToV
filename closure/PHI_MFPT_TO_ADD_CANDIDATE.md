# Candidate partial map \(\Phi_{\rm spec}:X_{\rm MFPT}^{(4)}\rightharpoonup X_{\rm ADD}\)

**Status: EXPLORATORY / NOT FROZEN / NOT A PHYSICAL IDENTIFICATION.**  
This note records a first explicit construction and its controls. It is deliberately not added to the registered MFPT protocol, does not alter Q10, and does not claim that ADD iteration is Lindblad time evolution.

## 1. Type-check the proposed map first

For this attempt, \(X_{\rm MFPT}^{(4)}\) means the family of four-site transient Lindblad generators together with their fixed site basis and \(P/Q\) split:

\[
x_{\rm M}=(L;\ |0\rangle,\ldots,|3\rangle;\ P_{\rm pop},Q_{\rm coh}),
\]

with parameters \((d_1,d_2,J,\gamma,\kappa,\text{source},\text{sink})\). It does **not** mean the set of instantaneous density matrices \(\rho(t)\).

The target \(X_{\rm ADD}\) is the raw initial-state subset of the pinned R135 engine:

\[
w=(a_0,\ldots,a_{L-1})\in\{0,1,2\}^L
\quad\longmapsto\quad
\operatorname{named}(w)
=((({\rm atom},0),a_0),\ldots,(({\rm atom},L-1),a_{L-1})).
\]

This makes the type of the first candidate precise:

\[
\Phi_{\rm spec}:X_{\rm MFPT}^{(4)}\rightharpoonup X_{\rm ADD}^{\rm raw}.
\]

The arrow is partial: mode crossings, missing positive-frequency modes, or ambiguous grade assignments can make the map undefined. A map from \(\rho(t)\) itself remains a separate, unresolved problem.

## 2. The natural \(\mathbb Z_3\) grading of the coherence sector

Use the column-major Liouville basis \(|i\rangle\langle j|\), with \(i,j\in\{0,1,2,3\}\) and \(i\ne j\). Define

\[
\chi(|i\rangle\langle j|)=(i-j)\pmod 3.
\]

This choice has a structural reason. A nearest-neighbour Hamiltonian action on the ket index changes \(\chi\) by \(+1\) or \(-1\); the corresponding action on the bra index changes it with the opposite sign. The coherence space therefore has a natural three-sector grading compatible with the R135 alphabet. It is not yet a derivation of a physical ternary degree of freedom.

Let \(Q=L_{QQ}\) be the exact \(12\times12\) coherence block. For a right eigenvector \(v_\alpha\),

\[
Qv_\alpha=\lambda_\alpha v_\alpha,
\]

define its normalized grade weights

\[
p_{\alpha,a}=
\frac{
\displaystyle\sum_{\substack{i\ne j\\i-j\equiv a\;({\rm mod}\;3)}}
|v_{\alpha,ij}|^2
}{
\displaystyle\sum_{i\ne j}|v_{\alpha,ij}|^2
},
\qquad a=0,1,2.
\]

Take the six eigenvalues with \(\operatorname{Im}\lambda_\alpha>0\), sort them by increasing imaginary part, and encode each mode by its dominant grade:

\[
a_\alpha=\arg\max_{a\in\{0,1,2\}}p_{\alpha,a}.
\]

The six labels form a cyclic word \(w_{\rm spec}=(a_1,\ldots,a_6)\). The map is then

\[
\boxed{\Phi_{\rm spec}(x_{\rm M})=\operatorname{named}(w_{\rm spec}(L_{QQ})).}
\]

The source code implementing exactly this rule is **closure/phi_mfpt_add_candidate.py**. It calls the registered four-site builder, the existing \(P/Q\) decomposition, and the pinned R135 ADD forward operator; it does not reimplement either dynamics.

## 3. Finite numerical witness

For the current four-site setup \(J=0.25,\ \kappa=1\), with source 0 and sink 3, the mode code is:

| MFPT onsite detunings \((d_1,d_2)\) | Spectral ADD word | Minimum dominant-grade weight | Minimum adjacent positive-frequency gap |
|---|---:|---:|---:|
| (3,6) | 022211 | 0.984574586 | 0.004484359 |
| (6,3) | 011122 | 0.984742441 | 0.011107961 |

Here the confidence is \(\min_\alpha\max_a p_{\alpha,a}\); it measures concentration of each mode in one grade, not a probability of a physical event. The two tested profiles are not related by a cyclic rotation of their words, nor by reversing the word. Their words are related by the label involution \(0\mapsto0,\ 1\leftrightarrow2\).

The pinned R135 ADD engine gives different forward orbits:

| Step | (3,6), start 022211 | Length | (6,3), start 011122 | Length |
|---:|---|---:|---|---:|
| 0 | 022211 | 6 | 011122 | 6 |
| 1 | 022310 | 6 | 11122 | 5 |
| 2 | 0230300 | 7 | 1123 | 4 |
| 3 | 030210200 | 9 | 1303 | 4 |

This is an actual distinction produced by the pinned ADD transition, not merely a difference in a hand-written counter. However, the initial R135 observables \(M_+\) and \(M_-\) are both zero on these two six-letter words. The discrimination here occurs in the subsequent ADD orbit, not in the initial \(M_\pm\) values.

A small local detuning check at \((2.9,6),(3.1,6),(3,5.9),(3,6.1),(5.9,3),(6.1,3)\) retained the corresponding word and kept the minimum dominant-grade weight above 0.9840. This is only a small neighbourhood check, not a global stability result.

## 3.1. Oriented Bohr-transition interpretation and its domain

The finite witness admits a simpler zero-hopping reference construction. Let the four site energies be

\[
\epsilon=(0,a,b,0).
\]

For each of the six unordered site pairs \(\{i,j\}\), orient the pair from the lower onsite energy \(i_-\) to the higher onsite energy \(i_+\), and define

\[
\omega_{ij}^{(0)}=|\epsilon_i-\epsilon_j|,
\qquad
\ell_{ij}=(i_--i_+)\pmod3.
\]

Sort these six directed edges by increasing \(\omega_{ij}^{(0)}\), with a deterministic tie-break by site indices. Their labels give a bare oriented Bohr word. For the two profiles:

\[
(0,3,6,0)\longmapsto 0\,222\,11,\qquad
(0,6,3,0)\longmapsto 0\,111\,22.
\]

This reproduces the signed-grade words extracted from the six positive-frequency eigenmodes of \(L_{QQ}\) at the tested well-separated profiles. Thus the numerical word is not an arbitrary six-letter classifier: in this regime it is the oriented transition-edge list of the four-level site graph, ordered by its Bohr frequencies. The low-frequency first edge is the endpoint pair \(\{0,3\}\); the five higher modes track the other site-pair transitions.

There is an important distinction between two label conventions in the exploratory code. The initial absolute site-distance rule \(|i-j|-1\) creates an **unsigned site-distance word**. It gives 200101 for both reversed profiles and therefore loses the orientation signal. The useful code is the signed grade \((i-j)\bmod3\) of the dominant coherence pair, or the equivalent dominant grade-mass assignment. These give 022211 and 011122, respectively.

The bare Bohr word is only a reference/asymptotic comparator, not an exact substitute for the open-system spectrum. At \((a,b)=(3,3.01)\), the bare code remains 022211, while the \(L_{QQ}\) grade-mass code is 022121; its minimum dominant-grade weight falls to about 0.5247. A single-symbol assignment is then ambiguous. The map must be partial and should return “unresolved” near mode mixing, rather than force a hard label.

### Orientation carried by the R135 observables

For the two length-six words, the cyclic R135 current is

\[
J_w=\frac{3\sqrt3}{2L}(N_{12}-N_{21})
=
\begin{cases}
-\sqrt3/4,& w=022211,\\
+\sqrt3/4,& w=011122.
\end{cases}
\]

The selected four-point period-two counters still give \(M_+=M_-=0\) for both words. Here it is \(J_w\), not \(M_\pm\), that detects the sign of the oriented transition ordering. The code distinguishes the orientation of the onsite profile, but this sign is independent of \(\gamma\) and therefore does not encode the \(\gamma\)-dependent MFPT reversal.

### Origin of the small endpoint frequency: a Feshbach diagnostic

The lowest positive frequency is associated with the pair of end sites, whose bare onsite energies are degenerate. A useful reference calculation is the Hamiltonian Feshbach reduction onto endpoint sites \(P=\{0,3\}\), eliminating inner sites \(Q=\{1,2\}\):

\[
H_{QQ}=\begin{pmatrix}a&J\\J&b\end{pmatrix},\qquad
D(E)=(E-a)(E-b)-J^2.
\]

The endpoint self-energy is

\[
\Sigma_H(E)
=J^2\begin{pmatrix}
(E-b)/D(E)&J/D(E)\\
J/D(E)&(E-a)/D(E)
\end{pmatrix}.
\]

At \(E=0\), the difference of its diagonal shifts has magnitude

\[
\Delta_{\rm diag}^{(0)}
=\frac{J^2|a-b|}{|ab-J^2|}.
\]

This is the differential endpoint self-energy (a diagonal level-shift difference), **not** the off-diagonal induced coupling. The latter is

\[
J_{\rm eff}^{(0)}=\frac{J^3}{|ab-J^2|}.
\]

For \(J=0.25\), \(a=3,b=6\), the first diagnostic is about \(0.010453\), close to the slow coherence-block frequency reported in the numerical experiment. This proximity is a useful explanation of the small first frequency in the detuning-dominated regime, but not an exact identity for the open Liouvillian eigenvalue: the Hamiltonian Feshbach operator is energy-dependent, and the \(L_{QQ}\) block also contains sink/dephasing effects and a different projection.

### ADD orbit receipt: use the pinned engine, not an unverified transcription

The exact r135_add_engine.py at the pinned R135 source generates

\[
022211\to022310\to0230300\to030210200
\]

and

\[
011122\to11122\to1123\to1303.
\]

A separate hand transcription in the exploratory scratch output produced 022230 as the first image of 022211. That value does **not** match the pinned transition primitive and must not be used as the R135 result. The regression test in this branch freezes the pinned result 022310.

## 4. Symmetry check

For the **full** spatial reflection of the four-site setup, the site map is \(i\mapsto3-i\); the onsite profile is reversed and source and sink are exchanged. Then

\[
(i-j)\pmod3\mapsto -(i-j)\pmod3.
\]

Consequently the induced alphabet involution is

\[
\sigma(0)=0,\qquad \sigma(1)=2,\qquad \sigma(2)=1.
\]

The tested code satisfies

\[
\Phi_{\rm spec}(\mathcal R x_{\rm M})
=\sigma(\Phi_{\rm spec}(x_{\rm M})),
\]

with 022211 mapping to 011122. This is the expected equivariance of the proposed grading under full reflection. It must not be confused with the MFPT comparison in which the detuning profile is reversed while source and sink remain fixed: that is not, by itself, the full reflection operation.

## 5. A hard negative control: the code forgets \(\gamma\)

For this model, the exact generator identity is

\[
L_{QQ}(\gamma)=L_{QQ}(0)-\gamma I_{12}.
\]

Therefore the eigenvectors, their grade weights, and the resulting raw ADD word are independent of \(\gamma\). This is not a numerical coincidence: it follows because site dephasing shifts every off-diagonal density-matrix component by the same \(-\gamma\).

The code was checked at

\[
\gamma\in\{0,\gamma_1,0.01,\gamma_2,1,6.5\},
\]

where \(\gamma_1=3.0229904988\times10^{-6}\) and \(\gamma_2=0.2583111776\) are the two MFPT roots. The word remains 022211 for profile (3,6) and 011122 for profile (6,3).

But the existing full-MFPT ratio \(T_{(6,3)}/T_{(3,6)}\) is strongly \(\gamma\)-dependent: it is about 2.05274 at \(\gamma=0.01\), and about 0.75104 at \(\gamma=1\); it equals one at the two reported crossings. Hence the unweighted map \(\Phi_{\rm spec}\) cannot preserve the MFPT observable or conjugate the complete MFPT parameter dynamics to the ADD orbit. All ADD iterates of a fixed raw word are also independent of \(\gamma\).

This is the central limitation, not a detail to hide. The candidate currently extracts a **dephasing-independent coherence-mode skeleton**, not the full MFPT dynamics.

## 6. What needs to be added for a stronger map

A plausible next object is not the unweighted ADD state alone, but a weighted/marked extension:

\[
\widetilde X_{\rm ADD}
=
\left\{
\left(w_{\rm spec},
\{\,\lambda_\alpha,C_\alpha,p_{\alpha,\cdot}\,\}_{\alpha=1}^{6},
\gamma\right)
\right\}.
\]

For a biorthogonal eigensystem \(Qr_\alpha=\lambda_\alpha r_\alpha\),
\(\ell_\alpha^\dagger Q=\lambda_\alpha\ell_\alpha^\dagger\),
\(\ell_\alpha^\dagger r_\beta=\delta_{\alpha\beta}\), the modal residue entering the exact memory kernel is

\[
C_\alpha=L_{PQ}r_\alpha\ell_\alpha^\dagger L_{QP}.
\]

With all twelve modes included (or six representatives plus their conjugate partners where the Hermiticity pairing applies),

\[
K_\gamma(t)
=
\sum_\alpha e^{(\lambda_\alpha^{(0)}-\gamma)t}C_\alpha.
\]

This retains the pole locations and matrix residues that the raw word discards. The unresolved operation is how the ADD transport and interaction rules should act on these continuous matrix-valued marks. Simply carrying them along unchanged would be decoration, not a dynamical bridge. A proper extension must specify a weight-composition rule and then prove/test its compatibility with the ADD merge/split operations.

### 6.1. A direct weighted-word expansion from the Schur resolvent

There is a less spectral, more operator-native route. Let \(\Pi_a\) project onto the three coherence grades, whose dimensions are \((2,5,5)\), and decompose

\[
Q=Q_{\rm diag}+V,\qquad
Q_{\rm diag}=\sum_{a=0}^{2}\Pi_aQ\Pi_a,\qquad
V=Q-Q_{\rm diag}.
\]

Set \(D_s=sI-Q_{\rm diag}\) and \(R_a(s)=(sI_{\mathcal H_a}-Q_{aa})^{-1}\). Wherever the Neumann series converges,

\[
(sI-Q)^{-1}
=\sum_{n=0}^{\infty}(D_s^{-1}V)^nD_s^{-1}.
\]

Consequently,

\[
\Sigma(s)=
\sum_{n=0}^{\infty}
\sum_{a_0,\ldots,a_n}
L_{PQ}\,
R_{a_n}(s)V_{a_na_{n-1}}R_{a_{n-1}}(s)
\cdots
V_{a_1a_0}R_{a_0}(s)
\,L_{QP}.
\]

The inner terms are matrix-valued weights of grade paths
\(a_0\to a_1\to\cdots\to a_n\) over the ternary alphabet. This is a concrete bridge candidate: the MFPT Schur operator is a weighted sum over ternary paths, while R135 ADD supplies a rewriting dynamics on ternary cyclic words.

Two gaps remain explicit. First, this expansion is directly convergent only where \(\rho(D_s^{-1}V)<1\); outside that region the exact resolvent still exists by analytic continuation, but this particular path series cannot be used naively. Second, the Schur contributions are open paths from the P-sector into Q and back, whereas R135 inputs are cyclic words. A closing/boundary map must be derived from the MFPT source/sink ports, not inserted silently. Only after this is specified does it make sense to ask whether ADD merge/split preserves the weighted resolvent sum.

This route may be better than the six-mode hard coding because it retains internal sector structure and has an exact link to \(\Sigma(s)\). The spectral word above is still useful as a compact diagnostic and a finite witness, not yet as the primary physical map.

### 6.2. The P/Q boundary already selects two of the three grades

For the four-site chain, the grade-sector dimensions are exactly

\[
(\dim\mathcal H_0,\dim\mathcal H_1,\dim\mathcal H_2)=(2,5,5).
\]

All four retained populations lie in grade 0, while the two grade-0 Q coordinates are the endpoint coherences \(|0\rangle\langle3|\) and \(|3\rangle\langle0|\). Yet the direct P/Q coupling has no component into that Q grade:

\[
L_{PQ}\Pi_0=0,\qquad \Pi_0L_{QP}=0.
\]

For the nearest-neighbour Hamiltonian with coupling J, the Frobenius norms of the P/Q port blocks are

\[
(\|L_{PQ}\Pi_0\|_F,\|L_{PQ}\Pi_1\|_F,\|L_{PQ}\Pi_2\|_F)
=(0,\sqrt6J,\sqrt6J).
\]

Likewise, with \(V=Q-\sum_a\Pi_aQ\Pi_a\), the off-grade block Frobenius norms are

\[
\frac{1}{J}(\|V_{ab}\|_F)_{a,b=0}^2
=
\begin{pmatrix}
0&\sqrt2&\sqrt2\\
\sqrt2&0&2\sqrt2\\
\sqrt2&2\sqrt2&0
\end{pmatrix}.
\]

These incidence norms come only from the hopping term; changing \(d_1,d_2,\gamma,\kappa\) does not change them. Thus every Q excursion entering from P starts in grade 1 or 2 and exits to P from grade 1 or 2. Grade 0 is an internal sector reached only after Q-sector transitions.

This is a useful boundary fact for the next construction: the ternary path is not an unrooted arbitrary cycle. It is a **boundary-marked excursion** with input/output ports in grades 1 or 2 and an internal grade-0 channel. The four retained population coordinates still distinguish source, sink, and mediator sites, so collapsing the P boundary to one unmarked symbol 0 would lose information. A candidate lift into ADD should encode those boundary ports in its tree/port component and reserve the three masks for the internal grade path. Whether the existing ADD join/split algebra can do this while preserving the weighted Schur contribution is the next concrete test.

## 7. Required falsification gates before calling it a map

1. **Basis covariance:** verify invariance under local site-phase gauge changes. Arbitrary unitary rotations of the Q basis will generally change the grade weights; either the site basis must be physically privileged or a basis-invariant construction must replace the current one.
2. **Mode collisions:** scan detuning space for equal/near-equal imaginary parts and changes of dominant grade. Define how the map behaves at a degeneracy instead of silently relying on the eigensolver's ordering.
3. **Full MFPT information:** attach the modal residues and pole shifts, then test whether weighted ADD observables reconstruct \(\Sigma(s)\), \(K(t)\), or at least a declared MFPT functional.
4. **Dynamics compatibility:** only after defining a map on an actual MFPT state/history space should one test a commuting relation such as \(\Phi\circ\mathcal T_\tau=F_{\rm ADD}\circ\Phi\). At present there is no justified sampling interval \(\tau\), reset rule, or state map.
5. **Generality:** test more detuning profiles, \(J,\kappa\), then \(N>4\). The six-symbol construction is tied to the six positive-frequency Q modes of this four-site example.

## 8. Current conclusion

There is a concrete, numerically concentrated, symmetry-compatible **partial spectral coding** from the four-site MFPT generator to a raw R135 ADD state. The pinned ADD transition distinguishes the two reversed detuning profiles at the level of their forward orbits.

There is not yet a full map preserving MFPT observables or dynamics. The exact \(\gamma\)-blindness of the raw word proves why: the information responsible for the MFPT crossing is discarded. The next mathematical step should be a weighted \(\mathbb Z_3\)-graded ADD state whose weights are derived from the Schur/memory-kernel pole residues, not an attempt to identify the two existing unweighted evolutions by analogy.

The exploratory source and its tests are intentionally outside the registered EXP protocol. No hypothesis, interface, Q10 status, or physical interpretation is promoted by this note.
