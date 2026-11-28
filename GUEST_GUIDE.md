# Guest guide — inspect ToV without misreading it

ToV welcomes independent criticism and reproduction. No prior conversation is required.

## Start from canonical records
Read README, START_HERE and the relevant question. HTML is generated output, not canonical data. Do not count records by regex over HTML when a catalogue exists. A missing item in a bounded AI packet may be omitted by truncation; inspect the canonical index before concluding it is absent.

## Identify the exact object before checking a formula
Record operator ID, state space, dimension, basis order, sign/phase convention, boundary conditions, units, spectral variable, mapping and multiplicities. If `A=cI-B`, map roots with `lambda=c-z`, then sort and compare.

## Common numerical traps
- NumPy SVD returns `U, s, Vh`; for an `m×n` matrix with `m<n`, use full right basis if the complete null space is needed. Check rank tolerance and `Q @ v ≈ 0`.
- Distinguish Chebyshev `T_n` and `U_n`; state polynomial basis, variable scaling and coefficient order.
- High-degree monomial roots can be ill-conditioned. Compare direct eigenspectra, polynomial residuals and conditioning; do not discard imaginary parts before measuring them.
- Sign-change root scans miss even-multiplicity/tangent roots. Check endpoints, poles, thresholds and symmetry modes explicitly.
- Preserve complex dtype. Test generic phases and verify `U†U=I`; tests only at 0 and π may miss a broken complex seam.
- State ensemble and particle-number/parity conventions for Fock sums. Distinguish `det(D)`, `det(D†D)`, `det(I+K)` and characteristic determinants.

## Do not overstate
A finite graph identity is not a continuum field theory. Wilson-loop covariance is not a dynamical gauge measure or proof of confinement. A zero mode alone is not fractional charge or topological protection. Monte Carlo iteration is not physical time. A donor link is not an executed reproduction. A zero exit code is not a scientific PASS.

## Provenance
Pin repository, commit/tag, path and licence. Recompute SHA-256 from actual bytes; a copied hash is not verification. Record command, environment, versions, seed, input hashes, raw output and diagnostics. Preserve failures.

## Three scales
For each `massless`, `massive`, `composite_massive` assignment, explain what physical object is classified and what mass means. Distinguish carrier, subsector, model limit, method-only and cross-scale bridge.

## Submit review
Use `templates/GUEST_REVIEW.yaml`. One finding per item: class, severity, target ID, location, observed/expected, minimal reproduction, reasoning, proposed fix, scientific consequence and confidence. Separate demonstrated errors from conjecture. Do not edit generated HTML or overwrite raw runs.
