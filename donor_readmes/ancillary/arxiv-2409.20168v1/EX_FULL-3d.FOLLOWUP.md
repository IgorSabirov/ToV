# Baker EX_FULL-3d: literature and numerical follow-up

**Date:** 2026-12-02  
**PR:** [#112](https://github.com/IgorSabirov/ToV/pull/112), Draft  
**Input:** EX_FULL-3d.dat, 20,504 bytes, 203 numeric rows, 7×29  
**SHA-256:** 9a9951ddfee7cfd921f8b51a628698d0fa63163377cd8587b031aae2ab0ed87f  
**Scope:** literature-method audit and numerical diagnostics; not a ToV scientific run.

## 1. Primary article and field-kind boundary

M. Baker et al., [Unveiling the flux tube structure in full QCD](https://doi.org/10.1140/epjc/s10052-024-13725-2), EPJC 85, 29 (published 19 January 2025; [arXiv:2409.20168](https://arxiv.org/abs/2409.20168)), defines at the longitudinal midplane

\[
\sigma_{\rm eff}=\frac12\int d^2x_t\,[E_x(x_t)]^2,\qquad
w^2=\frac{\int d^2x_t\,r^2E_x(x_t)}{\int d^2x_t\,E_x(x_t)}.
\]

The authors evaluate these for the full measured \(E_x\) and its nonperturbative component \(E_x^{NP}\), reporting them separately in Tables 3 and 2. Numerical integration is by the trapezoidal rule.

This distinction is decisive: EX_FULL-3d.dat contains full \(E_x\), so its numerical result can be compared with the full-field Table 3 row only. A previous audit incorrectly compared the reconstructed full field with the NP Table 2 row and marked the NP values as unreproduced. That comparison was invalid because the observables came from different fields. The NP integrated row is now confirmed separately using the author's Grace output files (Section 5 below).

## 2. Smearing procedure and recoverability

Section 3 specifies one HYPt step with parameters \((1.0,1.0,0.5)\), HYP3d parameters \((0.75,0.3)\), and a HYP3d step count selected separately for each \(x_t\) where \(E_x\) reaches its maximum. The authors report typically a few steps near the axis and a few tens at larger transverse distance. They also state that the field-strength operator has an \(x_t\)-dependent renormalization and treat smearing as an effective renormalization.

EX_FULL-3d.dat has no HYP3d-step-count column. The final field values do not encode the per-coordinate smearing scan or selected step count. This is a method/provenance gap for exact reconstruction from this table, not proof of an error in the paper.

The arXiv index lists Ex_FULL_vs_smearing_xl0.148_beta7.158.agr (18.995 KB), but its filename identifies a different \(\beta\) and longitudinal coordinate. It can inform the general procedure, not recover the smearing history at \(\beta=6.3942,d=6a\).

## 3. Angular measure and axial symmetry

For an axially symmetric transverse profile \(E_x(r)\),

\[
d^2x_t=2\pi r\,dr,\quad
\sigma_{\rm eff}=\pi\int_0^R rE_x(r)^2dr,\quad
w^2=\frac{\int_0^R r^3E_x(r)dr}{\int_0^R rE_x(r)dr}.
\]

The \(2\pi\) factor follows from the circular measure after adopting axial symmetry; it is not a free adjustable factor. The \(1/2\) in \(\sigma_{\rm eff}\) changes \(2\pi\) to \(\pi\). In \(w^2\), the common angular factor cancels.

The later paper [Flux tubes in QCD at finite temperature](https://doi.org/10.1140/epjc/s10052-026-15367-y), EPJC 86, 277 (published 16 March 2026; [arXiv:2510.02177](https://arxiv.org/abs/2510.02177)), explicitly states the assumption of cylindrical symmetry and a field constant along the tube before writing radial integrals. This clarifies the method; it does not prove axial symmetry for the 2025 EX_FULL dataset.

The committed table has \(x_l\) and one signed transverse coordinate \(x_t\), not two independent transverse coordinates. Exact equality of \(+x_t\) and \(-x_t\) establishes evenness on that line only. It cannot determine \(E_x(r,\varphi)\) at other transverse angles. A proper test needs a transverse 2-D map or multiple transverse directions; on a lattice, fourfold anisotropy also needs control.

Statuses:
- EVEN_ON_MEASURED_TRANSVERSE_LINE — CLOSED;
- AXIAL_SYMMETRY — NOT_TESTED;
- CYLINDRICAL_INTEGRAL — CONDITIONAL_ON_AXIAL_SYMMETRY.

## 4. Numerical diagnostics on the committed full field

The profile is interpolated to \(x_l=d/2=0.45609\) fm between the stored slices 0.380076 and 0.532106 fm. The transverse even profile is integrated with \(2\pi r\,dr\), retaining signed \(E_x\) in \(I_1\) and \(I_{r^2}\), and squaring it only for \(I_2\).

For the complete stored radial extent:

\[
w=0.3412018405600552\ {\rm fm},\qquad
\sqrt{I_2/2}=0.5816852009903865\ {\rm GeV}.
\]

The source-specific audit also records \(A_{\rm IPR}=1.0674230337690134\ {\rm fm}^2\), an effective profile area under the declared convention, not a geometric area.

### 4.1 Window sensitivity

| Requested cutoff | Last included node | \(w\) (fm) | \(\sqrt{I_2/2}\) (GeV) |
|---:|---:|---:|---:|
| 0.5 fm | 0.456091 fm | 0.290776 | 0.553075 |
| 1.0 fm | 0.912182 fm | 0.425244 | 0.581307 |
| 1.5 fm | 1.368273 fm | 0.456911 | 0.581628 |
| 2.0 fm | 1.976394 fm | 0.356186 | 0.581682 |
| full stored profile | 2.128424 fm | 0.341202 | 0.581685 |

The 2.0-fm requested cutoff includes nodes only through 1.976394 fm because the grid has no point exactly at 2.0 fm. No extrapolation beyond the last point is used. The width is strongly non-monotonic with cutoff; the quadratic integral is much less sensitive once the central profile is included.

### 4.2 Sign of the outer wings

The interpolated profile is positive through \(r=1.216242\) fm, then has small negative values at several outer nodes. At \(r=1.368273\) fm, \(E_x\simeq-0.001045\ {\rm GeV}^2\) with marginal error about \(0.000523\ {\rm GeV}^2\). The table alone does not establish that the negative tail is a physical sign reversal rather than statistical fluctuation.

| Wing convention | \(w\) (fm) | \(\sqrt{I_2/2}\) (GeV) |
|---|---:|---:|
| signed values retained | 0.341202 | 0.581685 |
| negative values clipped to zero | 0.464869 | 0.581620 |
| absolute value of all values | 0.555448 | 0.581685 |

These are diagnostics, not inferred author prescriptions. The signed \(r^3E_x\) numerator makes \(w\) sensitive to small outer wings. Clipping hardly changes the quadratic integral because the affected values are small and squared.

A radial cutoff near \(R=0.288832\) fm can be chosen to hit the author's full-field \(\sqrt{\sigma_{\rm eff}}=0.465\) GeV under this reconstruction, but then \(w\simeq0.2126\) fm, not \(0.1585\) fm. This one-parameter cutoff adjustment does not jointly reproduce both author-integrated full-field central values; it does not establish that the authors used that cutoff.

## 5. Author-integrated Grace outputs: direct verification of Tables 2 and 3

The current PR contains two author ancillary Grace files:

- width_from_integral.agr — 10,682 bytes, SHA-256 eb6cde15b32f2454c8a7dafdfd6f7f2cc9613c6fe81d3c51a1bab2cf7414ffc3, Git blob 307763597ae28b365330afd459782b51d1f11aef.
- sqrtstring_from_integral.agr — 10,706 bytes, SHA-256 b9c775a7b754e7ff1d0ba8aeaebfea22a923a61304ad3f861e900ab4c2dd8ee6, Git blob fc8e3211b7c0369fedd772d4232879ffa3cbee47.

At \(d=0.912182\) fm, the Grace file metadata and data-set labels distinguish full and NP series:

| Observable | Grace set | Field | Value |
|---|---|---|---:|
| \(w\) | G0.S2, red | full \(E_x\) | \(0.158464\pm0.05371\) fm |
| \(w\) | G0.S0, blue | \(E_x^{NP}\) | \(0.564672\pm0.143845\) fm |
| \(\sqrt{\sigma_{\rm eff}}\) | G0.S2 | full \(E_x\) | \(0.464997\pm0.000124\) GeV |
| \(\sqrt{\sigma_{\rm eff}}\) | G0.S0 | \(E_x^{NP}\) | \(0.354552\pm0.000319\) GeV |

The Grace comments identify their source directories as INTEGRALS_EVALUATION-ExFULL and INTEGRALS_EVALUATION-ExNP; legends label the two field kinds. These values round exactly to the paper's Table 3 full-field row \(0.16(5)\) fm and \(0.46500(12)\) GeV, and Table 2 NP row \(0.56(14)\) fm and \(0.35455(32)\) GeV.

Thus:
- the published NP scalar observables are confirmed from author-integrated data;
- the full-field width dip is present in the author's own integrated output, not a PDF digit error;
- these Grace files are already integrated observable-versus-separation series, not raw spatial field maps.

This distinction corrects the previous invalid statement that the NP row was “also not reproduced” by the full-field calculation. The raw EX_FULL-3d.dat calculation is not an NP calculation.

## 6. The actual unresolved discrepancy

The committed EX_FULL-3d.dat reconstruction gives \(w=0.341202\) fm and \(\sqrt{I_2/2}=0.581685\) GeV. The author's Grace full-field values at the same separation are \(0.158464\pm0.05371\) fm and \(0.464997\pm0.000124\) GeV.

Differences of central values are:
- width: \(+0.182738\) fm;
- \(\sqrt{\sigma_{\rm eff}}\): \(+0.116688\) GeV.

Ratios to the author-reported uncertainties are about 3.40 for width and 941 for \(\sqrt{\sigma_{\rm eff}}\). These are descriptive ratios, not formal combined significances: the raw-table error propagation is diagonal/uncorrelated, point covariance is unavailable, and the full systematics are not jointly propagated.

The mismatch is now localized: the author integrated series confirm the paper rows; our reconstruction of the published full-field spatial table does not reproduce the author's full-field integrated result. The cause remains open. Plausible method/data differences include finite radial window or endpoint treatment, the precise profile data and smearing selection used in the original integration, and the conditional reconstruction of a 2-D radial integral from one sampled transverse line. The angular prefactor itself is not a free missing factor after adopting cylindrical symmetry.

The two bracketing longitudinal slices also fail to reproduce the author full-field values, so the midplane interpolation alone is not the explanation.

## 7. NP spatial data and remaining ancillary candidates

The author-integrated NP Grace series verifies scalar \(w(d)\) and \(\sqrt{\sigma_{\rm eff}}(d)\), but it does not provide \(E_x^{NP}(x_l,x_t)\) on the same 7×29 grid as EX_FULL-3d.dat.

The 2025 paper obtains \(E_x^{NP}\) by curl-based decomposition. A single scalar component \(E_x(x_l,x_t)\) on one transverse line is not enough to reconstruct the full vector derivatives and transverse components required by this procedure.

The arXiv ancillary index lists these possible spatial profile files:

| Ancillary file | Listed size | Status |
|---|---:|---|
| Ex_NP_d0.9fm_scaling_normfact.agr | 19,083 bytes | committed; see Section 10 |
| Ex_FULL_d0.9fm_scaling_normfact.agr | 19,174 bytes | committed; see Section 10 |
| ENP_1064_0532.agr | 57.658 KB | annotated \(\beta=6.3942,d=7a=1.064\) fm,\(x_l=0.532\) fm; not the \(d=6a\) target |
| Ex_FULL_vs_smearing_xl0.148_beta7.158.agr | 18.995 KB | different \(\beta\)/longitudinal coordinate; method context only |
| Ex_FULL-NP_beta7.158d10a.agr | 12.154 KB | different \(\beta\)/separation |

The two d0.9fm_scaling_normfact files are candidates because the paper's scaling comparison covers separations 0.855–0.959 fm, which contains \(d=0.912182\) fm. The filename and distance band do not establish that an exact \(\beta=6.3942,d=6a\) curve is present; that must be checked from actual Grace data sets and labels.

Do not confuse an integrated curve with a spatial field profile. A midplane profile is a one-dimensional section; it is not an \(E_x^{NP}(x_l,x_t)\) 7×29 map unless the actual data contain all those samples.

## 8. Scientific and repository boundary

This follow-up updates the documentary audit only. It does not change ToV scientific status or claim a new ToV run. The author integrated outputs are now verified, while the origin of the difference between author full-field integrals and the cylindrical reconstruction of EX_FULL-3d.dat remains unresolved. Axial symmetry remains an assumption for this one-line data product, and the raw NP grid remains unavailable.


## 9. Descriptive statistics of the author-integrated series

The script donor_readmes/tools/analyze_baker_integrated_grace.py parses the committed Grace sets directly; it does not duplicate the arrays manually.

For all 20 full-field widths, an inverse-variance weighted constant fit gives \(0.434420\pm0.010459\) fm and \(\chi^2=45.813\) for 19 degrees of freedom. Removing \(d=0.912182\) fm gives \(0.445298\pm0.010664\) fm and \(\chi^2=18.374\) for 18 degrees of freedom.

Under independent Gaussian marginal errors, the selected point is 5.24 combined standard errors below the leave-one-out mean. It contributes 26.40 to the all-point \(\chi^2\), but carries only 3.79% of the total inverse-variance weight. Adding it shifts the weighted mean by \(-0.010878\) fm, about 1.02 leave-one-out fit standard errors. It is a conspicuous residual but does not dominate the weighted mean.

The correct median of the 20 full-field central values is \(0.4553045\) fm; the median of the other 19 is \(0.459008\) fm. The earlier shortcut using only sorted position 11 (zero-based index 10) was not the median for an even-sized sample. There is one central value below 0.25 fm and exactly one point whose upper one-sigma bound is below 0.30 fm.

The NP width series has 17 points. Its descriptive inverse-variance constant fit is \(0.480796\pm0.016198\) fm with \(\chi^2=13.020\) for 16 degrees of freedom. These fits are descriptive summaries, not evidence that the measurements are independent or that a constant-width model is established.

At \(d=0.912182\) fm the full and NP author-integrated widths are \(0.158464\pm0.053710\) fm and \(0.564672\pm0.143845\) fm. If their errors are treated as independent, the difference is \(z=2.646\), with an unadjusted two-sided \(p=0.00816\). There are 17 common distances in the two width series; a Bonferroni sensitivity calculation gives \(p=0.1387\). Neither is a formal significance result: full/NP covariance is not published, and the 17-distance correction does not repair that missing covariance.

For \(d=0.912182\) versus \(d=0.949777\) fm, the full-width central-value difference corresponds to \(z=1.631\) if quoted errors are independent. The geometric gap between the one-sigma intervals is 0.083483 fm, but that gap is not itself a significance. The comparison with \(d=0.886605\) fm is only \(z=0.532\) under the same approximation; that point's width error is 0.300997 fm.

The neighboring full-field \(\sqrt{\sigma_{\rm eff}}\) values are 0.452573±0.000170, 0.464997±0.000124 and 0.427284±0.000957 GeV at \(d=0.886605,0.912182,0.949777\) fm. The third error is \(9.57\times10^{-4}\) GeV, not approximately \(3\times10^{-4}\) GeV. Central-value changes are large relative to the quoted marginal errors under an independence calculation, but cross-distance covariance and common systematics are unavailable.

For a self-similar profile at fixed integrated field \(I_1=\int E\,d^2x\), one expects approximately \(\sigma_{\rm eff}\propto 1/w^2\). The squared width ratio between the previous and target points is 4.106, whereas the corresponding central-value ratio of \(\sigma_{\rm eff}\) is 1.0557. This is a shape/normalization diagnostic, not a contradiction: the earlier width has an uncertainty of 0.301 fm and constancy of \(I_1\) has not been demonstrated.

All these results summarize author-integrated observables. They do not reconstruct spatial profiles, provide missing covariance, or constitute a ToV scientific result.


## 10. Closure path for the 0.341 fm versus 0.158 fm discrepancy

Section 6 compared the cylindrical integral of `EX_FULL-3d.dat` with the author-integrated full-field row. That comparison stays not reproduced. The input that does match the row is the midplane curve in `Ex_FULL_d0.9fm_scaling_normfact.agr`, set `G0.S0`, comment path `.../beta6.3942_al0.15203_dist6a_0.91fm_sm0-50-5/EX_FULL-midplane.dat-normalized`. SHA-256 `90faabfc5a243e840d7e3349488f0c814ed225b9c3aa9cb965bfd28457223d6a`, 19,174 bytes. The NP partner is `Ex_NP_d0.9fm_scaling_normfact.agr`, SHA-256 `68e4e9e879910ad339c73c4f4ce2e97af3786f1f7fb2820a055d28a5202e539e`, 19,083 bytes.

Same quadrature, no added tail:

- full: \(\sqrt{\sigma_{\rm eff}}=0.464985\) GeV against \(0.464997(12)\), and \(w=0.240\pm0.063\) fm against \(0.158(54)\) fm;
- NP: \(\sqrt{\sigma_{\rm eff}}=0.354552\) GeV against \(0.35455(32)\), and \(w=0.575\pm0.045\) fm against \(0.56(14)\) fm.

The same check on the other four curves in each file gives ten \(\sqrt{\sigma_{\rm eff}}\) pulls below \(0.5\) and ten width pulls below \(1.05\), using quoted marginal errors as if independent. Details are in Section 12.13. The \(1.25\) core factor between the 3-D midplane and this full scaling curve accounts for the string-tension mismatch of the 3-D file. It cannot account for the width, and the full-field width central values remain unequal. No ToV scientific result is claimed.
