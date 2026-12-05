# Algebra-to-phenomenology contract: scalar-isoscalar sector

## 1. Proposed map (not yet derived)

The intended chain is

[
\mathcal A_Q\oplus\mathcal A_G\oplus\mathcal A_{QG}
\xrightarrow{\Phi}
(M_0,W(E),\Sigma(E))
\longrightarrow
(T_{ab}(E),z_p,\text{branching data}).
]

The first arrow is the missing theory-specific map. The second arrow is standard multichannel resonance formalism once normalization, analytic structure and channel dynamics are specified.

No algebraic invariant is currently assigned a numerical mass or coupling by a proved map.

## 2. Internal state space

The minimal flavour-resolved scalar-isoscalar basis is

[
|N\rangle=(|u\bar u\rangle+|d\bar d\rangle)/\sqrt2,
\quad |S\rangle=|s\bar s\rangle,
\quad |G\rangle=|gg\rangle.
]

(G) denotes a glueball-like basis component. It is not a claim that a physical observed resonance is a pure glueball.

[
M_0=
\begin{pmatrix}
m_N&\delta_{NS}&\delta_{NG}\\
\delta_{NS}&m_S&\delta_{SG}\\
\delta_{NG}&\delta_{SG}&m_G
\end{pmatrix}.
]

All six independent parameters require independent theoretical constraints or a clearly declared fit protocol.

## 3. Open channels

At minimum, assess

[
\pi\pi, K\bar K, \eta\eta, \eta\eta', 4\pi.
]

The 4-pion contribution is multibody and includes substructure; it is not interchangeable with a constant two-body width.

For internal index (i) and channel (c), define vertices (g_{ic}(E)) with explicit dimensions and phase-space normalization. The self-energy must be analytic:

[
\Sigma_{ij}(z)=\sum_c\int
\frac{g_{ic}(E')g^*_{jc}(E')}{z-E'}d\mu_c(E').
]

On the physical cut,

[
\Sigma(E+i0)=\Delta(E)-\frac{i}{2}\Gamma(E).
]

Do not fit Δ and Γ independently unless the approximation and its limitations are explicit.

## 4. Poles and observables

[
\det[zI-M_0-\Sigma(z)]=0
]

must be solved on specified analytic sheets. Distinguish complex T-matrix poles from Breit-Wigner parameters and from bare entries of (M_0).

For a channel transition,

[
T_{ba}=T^{\rm bg}_{ba}
+W_b^\dagger[E I-H_{\rm eff}(E)]^{-1}W_a.
]

A Fano interpretation requires coherent background and resonant contributions to the same observable amplitude. A zero in one channel is not a simultaneous zero in every channel.

## 5. BIC gate

A nonzero internal vector (d) must satisfy

[
W^\dagger(E_B)d=0,
\qquad
[M_0+\Delta(E_B)]d=E_Bd,
]

with (E_B) embedded in an open continuum. Rank deficiency of (W) is necessary for a dark internal direction but is not sufficient: the nullspace must also be invariant under the Hermitian internal dynamics.

A narrow width alone is not a BIC certificate.

## 6. PDG comparison policy

The PDG 2025 (f_0(1500)) and (f_0(1710)) values are external comparison targets. Store T-matrix pole ranges, Breit-Wigner mass/width and decay-mode information in separate fields. Never identify them with (m_N,m_S,m_G) or use the toy-model parameters as physical calibration.

The (f_0(1500)) summary includes a large (4\pi) fraction, so a model that omits the multibody sector cannot claim a complete joint fit.

## 7. Falsification gates

1. Freeze conventions and dimensions for (W), (d\mu_c), (T), and ρ.
2. Implement threshold functions and analytic continuation.
3. Fit multiple resonances and channels jointly, with covariance and model comparison.
4. Hold out at least one observable and predict it without refitting.
5. Test BIC conditions over every open channel.
6. Derive Φ from the vacuum algebra and constrain it independently of the resonance fit.

Until all six gates are met, the package remains a research scaffold and no physical closure status is justified.
