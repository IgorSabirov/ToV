# Source-residence asymmetry: N-scaling and two-level applicability map

## Question and observable

The parent four-site run reports, at J=0.25, kappa=1, gamma=0.01:

- integrated source-site population tau_in(3,6)=12,544.864924971487;
- integrated source-site population tau_in(6,3)=31,860.203089177336;
- Delta tau_in=19,315.33816420585;
- total MFPTs 18,600.737107126028 and 38,182.481426080536, hence Delta T=19,581.74431895451.

The source population accounts for 98.6395% of this difference. This localizes the numerical carrier of the asymmetry; it does not identify its microscopic cause. tau_in is the integral of p_0(t) over the whole transient trajectory and includes repeated returns to the source. It is not merely the first uninterrupted waiting time before the first departure.

## Exact two-level benchmark

For N=2, source energy 0, lossy second-site energy Delta, hopping J, local pure-dephasing rate gamma, and sink loss kappa, the exact integrated source population is

    a = gamma + kappa/2
    tau_in^(2) = 1/kappa + (Delta^2 + a^2)/(2 a J^2).

The finite sink linewidth remains present as gamma -> 0. The 1/kappa term belongs to the integrated source population for this coherent two-site model; the full MFPT has one further 1/kappa contribution from the lossy site. The proportionality tau_in ∝ Delta^2/J^2 is therefore only a limiting scaling, not the exact finite-kappa formula.

At gamma=0, kappa=1, J=0.25, the exact N=2 source populations are 149 and 581, giving ratio 3.899328859 (close to but not identically 4).

## N-extension: an unavoidable modelling choice

The parent model fixes N=4 energies [0,3,6,0] and [0,6,3,0]. It does not specify a unique continuation for N>4. We therefore do not pretend that N alone determines the model. Two explicit families are scanned:

1. **alternating**: repeat internal motif (3,6) or its reversal;
2. **linear_ramp**: linearly interpolate the N-2 internal sites from 3 to 6 or from 6 to 3.

Both families coincide exactly at N=4. N=2 is the exact two-level reference. Differences between the two N>4 families are model uncertainty, not numerical noise.

## Numerical design and validation

Deep profile:
- N=2..8;
- J fixed at 0.25;
- gamma: 61 logarithmic points from 1e-8 to 1e2;
- kappa: 25 logarithmic points from 1e-2 to 1e2;
- two profile families, both orientations: 21,350 parameter/profile rows (each row contains both orientations).

At every grid point the full N^2-dimensional transient Liouvillian is constructed and the linear system (-L)X=|0><0| is solved. We record tau_in=X_00, total MFPT=Tr(X), absorption probability, backward error, and positivity of the integrated density matrix. The exactly coherent gamma=0 axis is reported separately at kappa=1 for every N; it is not mixed into the positive-gamma two-dimensional scan because selected coherent high-N/high-kappa corners need a separate conditioning/high-precision audit.

The local deep run took 26.6 s. Max relative backward error was 3.46e-17; max absorption-probability error on the positive-gamma grid was 4.90e-13; maximum relative PSD violation was zero. The N=2 analytic formula agrees with the full Lindblad solve to 6.7e-16 relative error. The N=4 parent anchors reproduce the earlier experiment exactly.

## Results: direct falsification at the parent N=4 point

At gamma=0.01, kappa=1:

| Quantity | (3,6) | (6,3) |
|---|---:|---:|
| Exact source residence tau_in | 12,544.8649 | 31,860.2031 |
| Exact full MFPT | 18,600.7371 | 38,182.4814 |
| Two-level tau_in prediction | 146.2565 | 569.7859 |

Exact source-residence ratio is 2.53970077. The two-level ratio is 3.89579948, a relative ratio error of 53.40%. The individual source-residence predictions are also far too small (about 98% relative error). Thus neither the input-residence magnitude nor its profile ratio is explained by the isolated two-level model at this parent point.

At gamma=0, kappa=1 the N=4 exact ratio is 0.99482989, whereas the N=2 benchmark ratio is 3.89932886: relative ratio error 291.96%. This is a direct counterexample to applying the two-level Delta^2/J^2 ratio law to the four-site chain in the coherent limit.

## Applicability map

The percentage below is the fraction of the 61×25 grid cells for which the two-level prediction of the **ratio** has relative error <10%. It is not the fraction for which each absolute residence time is correct.

| N | alternating | linear_ramp | both absolute tau estimates <10%, alternating / ramp |
|---:|---:|---:|---:|
| 2 | 100.0% | 100.0% | 100.0% / 100.0% |
| 3 | 44.5% | 44.5% | 0.85% / 0.85% |
| 4 | 15.4% | 15.4% | 0% / 0% |
| 5 | 57.1% | 14.8% | 0% / 0% |
| 6 | 26.5% | 19.7% | 0% / 0% |
| 7 | 54.0% | 29.5% | 0% / 0% |
| 8 | 37.4% | 33.4% | 0% / 0% |

This non-monotone N-dependence and the strong difference between the N=5 continuation families show why there is no single N-only validity cutoff. At N=4 and kappa=1, the first sampled gamma from which all larger sampled gamma values pass the 10% **ratio** criterion is 21.54; this is a grid boundary, not a continuous critical value. At N=5 the corresponding sampled boundary is 10.0 for alternating but 21.54 for linear_ramp. Such high-gamma ratio agreement must not be mistaken for an accurate prediction of absolute residence: for every N>=4, no grid point has both absolute source-residence estimates within 10%.

At gamma=0, kappa=1, the exact ratios for N=2..8 further expose profile dependence:

| N | alternating exact ratio | linear_ramp exact ratio | N=2 prediction |
|---:|---:|---:|---:|
| 2 | 3.89933 | 3.89933 | 3.89933 |
| 3 | 3.97418 | 3.97418 | 3.89933 |
| 4 | 0.99483 | 0.99483 | 3.89933 |
| 5 | 3.93832 | 0.99024 | 3.89933 |
| 6 | 0.98458 | 0.98555 | 3.89933 |
| 7 | 3.89775 | 0.98084 | 3.89933 |
| 8 | 0.97444 | 0.97608 | 3.89933 |

The alternating family happens to return close to the two-level ratio for N=5 and N=7; the ramp family does not. These are not robust convergence with N. They are resonant/profile-dependent coincidences in two explicitly chosen extensions.

## Interpretation

1. The source node is a quantitatively dominant *carrier* of the N=4 MFPT difference at the supplied point (98.64%); the cause is still unresolved.
2. The isolated two-level formula is exact for N=2 only. For N>=3, 10% ratio agreement occurs in scattered parameter regions and depends on how the internal potential profile is continued.
3. Agreement of ratios is weaker than agreement of absolute times. Beyond N=2, essentially none of the scanned cells predicts both absolute tau_in values to 10%.
4. Strong dephasing can suppress the asymmetry itself, allowing ratios to approach unity. Small relative error in that regime is not evidence that the two-level mechanism has explained the large input residence.
5. There is no universal boundary stated only by (N,gamma,kappa) from this finite scan. A defensible boundary must also specify the profile family, J, the target observable (ratio or absolute tau), the error definition, and the sampled parameter domain.

## Reproduction

From repository root:

    python tools/reproduce.py EXP-mfpt-input-residence-scaling --profile fast
    python tools/reproduce.py EXP-mfpt-input-residence-scaling --profile deep

A manual workflow_dispatch deep run stores stdout and its manifest as a GitHub Actions artifact. The 21,350-row deep scan documented here was executed locally; the complete local JSON/CSV grid and the N=4 heat map are supplied as companion output files. The Actions artifact currently verified for this PR is the fast-profile run; no deep Actions artifact is claimed yet.


## Sitewise accounting at the parent N=4 anchor

At gamma=0.01, kappa=1, the integrated population vectors are:

- profile (3,6): [12,544.8649, 5,612.2446, 442.6276, 1.0000];
- profile (6,3): [31,860.2031, 6,158.4217, 162.8566, 1.0000].

The site-by-site differences (profile 63 minus profile 36) are:

| Site | Difference in integrated population |
|---:|---:|
| source 0 | +19,315.3382 |
| internal 1 | +546.1771 |
| internal 2 | -279.7709 |
| sink 3 | approximately 0 |
| **sum = Delta MFPT** | **+19,581.7443** |

This is an exact numerical accounting identity for the integrated density matrix. The source term contributes 98.64% of the total difference; the internal sites add a net 266.4062. The positive contribution at site 1 is partially cancelled by the negative contribution at site 2. This sharpens the localization but still does not supply a dynamical/causal mechanism for why the source occupation changes.


## Exact coherent-limit extension (2026-12-06)

A separate exact-arithmetic layer has been added in 'GAMMA0_EXACT_AUDIT.md'. It studies \(\gamma=0\), without floating-point approximations, through two independent rational implementations: the complete \(N^2\) complex Liouvillian over \(\mathbb Q(i)\), and a Hermitian real-coordinate system over \(\mathbb Q\). Both return identical fractions. The same populations agree with the parent NumPy solver to a maximum relative discrepancy \(3.607\times10^{-14}\) over eight profile instances.

For the N=4 family with energies \((0,a,b,0)\), the exact coherent-limit solution is
\[
\begin{aligned}
\tau_0&=\frac1\kappa+\frac{(a-b)^2}{J^2\kappa}
+\frac{\kappa}{4J^2}+\frac{b^2\kappa}{4J^4}
+\frac{a^2b^2\kappa}{4J^6},\\
\tau_1&=\frac1\kappa+\frac{(a-b)^2}{J^2\kappa}
+\frac{\kappa}{4J^2}+\frac{b^2\kappa}{4J^4},\\
\tau_2&=\frac1\kappa+\frac{\kappa}{4J^2},\qquad
\tau_3=\frac1\kappa.
\end{aligned}
\]
Under profile reversal, \(\Delta\tau_0=\Delta\tau_1=\kappa(a^2-b^2)/(4J^4)\), with zero difference on sites 2 and 3. Thus the signed source share is exactly \(1/2\) in this coherent four-site family. For N=3, by contrast, \((0,D,0)\) gives \(\tau_0=1/\kappa+\kappa/(4J^2)+D^2\kappa/(4J^4)\), and the profile change affects only the source.

The exact N=4 reversal data for \((3,6)\), \((2,5)\) and \((1,4)\) are retained in 'GAMMA0_EXACT_DATA.csv' and 'GAMMA0_EXACT_RESULTS.json'. Five rational J values, two additional J/kappa controls, six N=4 parameter probes and five N=3 probes pass exact checks. The arbitrary-parameter formulas and reversal identity have also been derived symbolically; the SymPy 1.14.0 derivation has identically zero formula residuals and is stored in 'GAMMA0_SYMBOLIC_DERIVATION.json'.

This does not conflict with the earlier \(\gamma=0.01\) anchor where the source contributes about 98.64%. Instead, it establishes that the spatial distribution of the signed MFPT difference depends on dephasing: at \(\gamma=0\), N=4 reversal splits it equally between the source and site 1; at \(\gamma=0.01\), the source dominates. These results are specific to the stated finite-chain model and do not prove a general N-law or a finite-\(\gamma\) causal mechanism.

The exact module is now part of 'code_paths' in protocol version 2 and is called by 'check.py'. Accordingly, the registered experiment gate checks both exact rational solvers and cross-checks their outputs against the floating-point full-Liouvillian solver. The deep-reproduction workflow also stores standalone CSV/JSON receipts and runs the optional pinned symbolic derivation.


## Exact execution receipt and reproducibility contract

The full run-level rational output is preserved separately in `GAMMA0_EXECUTION_RECEIPT.txt`. Machine-readable sitewise fractions and the five-point J-scaling data remain in `GAMMA0_EXACT_DATA.csv`; assertion outcomes and parameter probes remain in `GAMMA0_EXACT_RESULTS.json`. The symbolic rational-function residuals are in `GAMMA0_SYMBOLIC_DERIVATION.json`.

The exact audit is reproducible without third-party packages:

```bash
python experiments/EXP-mfpt-input-residence-scaling/gamma0_exact.py \
  --json /tmp/gamma0_exact_results.json \
  --csv /tmp/gamma0_exact_data.csv
```

The optional arbitrary-parameter symbolic derivation uses the pinned dependency:

```bash
python -m pip install -r experiments/EXP-mfpt-input-residence-scaling/requirements-symbolic.txt
python experiments/EXP-mfpt-input-residence-scaling/derive_symbolic.py \
  --json /tmp/gamma0_symbolic_derivation.json
```

The exact execution receipt explicitly records (i) all rational population vectors and their differences, (ii) N=3/N=4 results, (iii) J and kappa controls, (iv) the independent NumPy cross-check, (v) the five rational J points and float-fit residuals, and (vi) the two defects found and corrected in the initial Hermitian-reduced solver. The corrected solver in `gamma0_exact.py` uses separate real/imaginary index maps and the correct sink-diagonal anticommutator coefficient.

### Interpretation boundary

The identity `source_share = site1_share = 1/2` is an exact result for profile reversal in the stated N=4 chain at `gamma=0`; it is not a statement for arbitrary N, arbitrary site potentials, or positive dephasing. The `gamma=0.01` parent point remains a separate numerical result with source share approximately 98.64%. No interpolation between these endpoints is claimed. The exact formulas do not by themselves identify the finite-`gamma` mechanism.
