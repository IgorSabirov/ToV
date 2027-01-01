# Baker full-width endpoint audit

**Status:** reproducible descriptive audit; endpoint hypothesis not verified.  
**Paper:** M. Baker et al., *Unveiling the flux tube structure in full QCD*, arXiv:2409.20168v1; EPJ C 85, 29 (2025).  
**Target:** \(\beta=6.3942\), \(d=6a=0.912182\) fm, \(a=0.15203\) fm.

## What is being tested

The author-integrated full-field width at the target is \(0.158464\pm0.053710\) fm in the author's width Grace file, set G0.S2. The author full-field \(\sqrt{\sigma_{\rm eff}}\) is \(0.464997\pm0.000124\) GeV in the square-root-string-tension Grace file, also G0.S2.

The target full scaling midplane is set G0.S0 in the full scaling Grace file. Integrating its signed field with \(2\pi r\,dr\) to the last stored radius gives:

- \(w=0.2403294140\pm0.0632748161\) fm;
- \(\sqrt{\sigma_{\rm eff}}=0.4649849454\pm0.0006498540\) GeV.

A sensitivity scenario appends the next radial lattice node \(r=2.280454\) fm (one \(a\) beyond the last point \(r=2.128424\) fm) and sets \(E_x=0\) there. It gives:

- \(w=0.1647758974\pm0.1050825522\) fm;
- \(\sqrt{\sigma_{\rm eff}}=0.4649958138\pm0.0006499314\) GeV.

Thus the central width approaches the author value (residual 0.006312 fm), while the quadratic integral barely changes. The appended node is not measured data. It is not established by the 2025 paper as the authors' endpoint rule.

The same operation is tested on all five full-field and all five NP scaling curves. It does **not** improve all five full-field central values uniformly. Therefore the target-specific improvement is evidence for an endpoint-sensitive ambiguity, not proof of a universal author prescription.

## Formulae and implementation variables

The script keeps the signed moments explicit:

\[
I_0=2\pi\int_0^R r E(r)\,dr,\qquad
I_2=2\pi\int_0^R r^3 E(r)\,dr,\qquad
w=\sqrt{I_2/I_0}.
\]

The field is folded from \(+x_t\) and \(-x_t\) as
\(E_{\rm even}(r)=[E(+r)+E(-r)]/2\), with diagonal marginal error
\(\delta E_{\rm even}=\frac12\sqrt{\delta E_+^2+\delta E_-^2}\).
The quadrature is composite trapezoidal integration of \(2\pi r\,dr\).
No tail is appended in the primary result. append_zero_node=True is a
separate explicit sensitivity variable.

Named variables such as TARGET_D_FM, LATTICE_A_FM, MIDPLANE_XL_FM,
SCALING_SETS, EXPECTED_SHA256, append_zero_node, I0, I2, and
width_fm appear directly in analyze_baker_width_tail.py.
The full variable report is generated as analysis.json.

## What is and is not an identified typo

No corrupted number or textual typo in the authors' publication is established.
The author value 0.158464 is present in the source Grace series and rounds to
the paper's \(0.16(5)\). The candidate issue recorded here is a **possible
omitted endpoint node / off-by-one tail convention** in the reconstruction.
It remains HYPOTHESIS_NOT_VERIFIED until the author's integration input or
code identifies the boundary rule.

The 2020 curl-method paper uses \(E_x^C(x,y_{\max}+1)=0\) as a boundary
condition while reconstructing the *Coulomb component*. That is not equivalent
to documenting \(E_x(R+a)=0\) for the *full-field width integral*. Keep these
two operations separate.

## 3-D full-field file and NP grid

The 3-D file contains 203 rows on a complete \(7\times29\) product grid
for full \(E_x\), not \(E_x^{NP}\). Its target midplane is interpolated
between \(x_l=0.380076\) and \(0.532106\) fm. On \(|x_t|\le0.456091\) fm it is
approximately 1.25 times the scaling midplane (maximum relative residual
0.0016). This explains why its quadratic functional is about 0.582 GeV rather
than 0.465 GeV; a constant factor cancels in \(w\), so it does not resolve
the width discrepancy. The cylindrical width from the 3-D table remains
about 0.3412 fm.

No target \(7\times29\) \(E_x^{NP}\) array is present in the inspected arXiv
ancillary inventory. The NP scaling Grace file contains five one-dimensional
midplane profiles (29 signed transverse coordinates each), not seven
longitudinal slices. ENP_1064_0532.agr is a different setup:
\(\beta=6.3942\), \(d=7a=1.064\) fm, \(x_l=0.532\) fm. Exact reconstruction
by the curl method also needs the transverse component \(E_y\) on the grid
and the boundary prescription. It cannot be obtained from the full \(E_x\)
table alone.

## Reproduce

No external Python packages are needed.

    python3 analyze_baker_width_tail.py --output analysis.json
    python3 -m unittest -v test_analyze_baker_width_tail.py

The numeric data files and source hashes are pinned in the script. The
sqrt-string Grace file is a UTF-8-normalized transport copy: GitHub API text
retrieval converted a non-UTF-8 character in its legend, so this copy is
pinned by its Git blob SHA-1 while the original source SHA-256 is retained in
the script. Its numeric series are unchanged. Error propagation is diagonal; published cross-coordinate and
cross-ensemble covariance matrices are unavailable. This is not a new ToV
scientific result.

## Primary sources

- Baker et al. 2025, Sec. 3–4: https://link.springer.com/article/10.1140/epjc/s10052-024-13725-2
- Baker et al. 2020, Sec. 4–5: https://link.springer.com/article/10.1140/epjc/s10052-020-8077-5
- Upstream arXiv source archive: https://arxiv.org/src/2409.20168v1
