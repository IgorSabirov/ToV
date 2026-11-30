# Architecture decisions from guest-code review

## Failure modes observed and design responses

1. HTML parsed as canonical data; formatting tags caused false zero counts. **Response:** canonical Markdown/YAML/JSON; HTML generated.
2. Anchor counts mistaken for document counts. **Response:** count canonical IDs in catalogues.
3. Hash presence mistaken for verification. **Response:** distinguish declared vs verified; recompute from bytes.
4. Polynomial roots compared with another operator's spectrum. **Response:** explicit spectral-variable mapping in operator record.
5. Chebyshev T and U conflated. **Response:** exact polynomial family and basis recorded/tested.
6. Monomial roots ill-conditioned at higher degree. **Response:** orthogonal basis, direct eigenspectrum, residuals and conditioning.
7. Sign-change scans missed tangent/threshold roots. **Response:** explicit endpoint, multiplicity and threshold tests.
8. SVD unpacking/null-space truncation errors. **Response:** guest guide and direct null residual/rank checks.
9. Zero exit code interpreted as scientific PASS. **Response:** separate execution, numerical and scientific statuses.
10. Scale membership inferred from method or zero mode. **Response:** typed scale role and physical-object justification.
11. Source link mistaken for executed code. **Response:** separate source inspection, build, run and independent reproduction.
12. Context truncation mistaken for absent data. **Response:** explicit truncated flag and continuation IDs.

## Optimisations
- Replace HTML-as-database with canonical records and generated views.
- Separate question, preparation, operator, claim, experiment, run, source and review.
- Stable IDs; atomic claims; immutable run folders.
- Pin legacy sources by commit/path/licence.
- External readers follow the [topic guide](START_HERE.md) and the [record index](catalog/index.json) to canonical files. Donor coverage is recorded per source.
- CI validates IDs, relations, schemas, paths, hashes and numerical invariants.

## Not decided
No unified physical action is selected. LQG, CDT, IsingCauset, spectral geometry and ADD are not assumed equivalent. Q10 is a proposed closure test with a scoped NO_GO outcome. The current claim/operator pilot is not exhaustive.
