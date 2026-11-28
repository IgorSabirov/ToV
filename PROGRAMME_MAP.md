# ToV: complete architecture map and two-stage implementation

## Owner's architectural decision

ToV is a **cluster research programme**. Its unit of work is not an isolated question pursued to exhaustion, but a coordinated set of questions, theories, physical scales, operators and observations. Questions may be advanced in parallel when they share a controlled interface. No question is presumed to be the universal foundation for all others.

The repository macro must represent the complete programme before bulk implementation begins. Implementation is deliberately split into two stages:

- **Stage I — complete architecture and migration-ready skeleton:** all questions, three scales, theory families, preparation slots, typed cross-links, schemas, guest protocol, AI retrieval contract, and migration map are present. Every domain has an explicit place, even where evidence is still absent.
- **Stage II — distributed implementation and evidence migration:** populate all clusters in parallel, migrate preparations and primary evidence in batches, add executable tests/adapters, and validate cross-cluster contracts. No single question is a gatekeeper for all others.

## Whole-programme map

### Ten questions

Q-01 Gauge-field dynamics, confinement and node thermodynamics.
Q-02 Gauge covariance of transport and Wilson loops.
Q-03 Continuum expansion and scaling.
Q-04 Physical effects versus fixed-background artefacts.
Q-05 Zero modes, index, chirality and topological protection.
Q-06 Fermionization and its physical/statistical justification.
Q-07 Spectra, characteristic polynomials and determinant consistency.
Q-08 Solitons, electron fractionalization and Lieb-type results.
Q-09 Mass preconditioning and centre-vortex dynamics.
Q-10 Gravity and dynamical geometry — **proposed, pending owner ratification**.

### Three cross-cutting physical scales

- `massless`: massless fields/modes and controlled zero-mass limits; never infer a massless particle from a zero eigenvalue alone.
- `massive`: massive elementary/material sectors, gaps and mass terms; distinguish rest mass, effective mass and spectral gap.
- `composite_massive`: bound/composite carriers and collective objects; distinguish internal spectra from total rest mass and binding energy.

Each preparation can have multiple scale relations, but every relation must specify a typed role, physical object, mass meaning, evidence and limits.

### Theory and method clusters

1. **Gauge and lattice cluster:** lattice gauge fields, Wilson/Polyakov observables, SU(2)/SU(3), Haar measure, centre sectors, LLR, EOS, Hasenbusch and vortex algorithms.
2. **Graph and discrete geometry cluster:** ADD, graph rewrites, ports/seams, causal orders, IsingCauset, CDT, piecewise-flat geometry.
3. **Quantum geometry cluster:** LQG spin networks, intertwiners, volume/area operators, canonical constraints, spin-foam amplitudes.
4. **Spectral/operator cluster:** spectral triples, Dirac-type operators, characteristic polynomials, transfer matrices, Schur/Feshbach reductions, continuum limits.
5. **Matter and topology cluster:** Fock/KMS, fermions, chiral blocks, index, Floquet, SSH/domain walls, solitons, fractionalization, Hubbard/Lieb.
6. **Material-carrier cluster:** photonic, atomic, molecular, electronic, graphene, BEC, polariton and nuclear/material preparations, classified by the three scales.
7. **Thermal/cosmological cluster:** BH1/Hawking–Page, CCC+TL, EOS, BBN, PRIMAT/LINX, CMB/FIRAS and thermal histories.
8. **Gravitational-observable cluster:** semiclassical background, physical clocks, tensor perturbations, GW source correlators, propagation and detector response.

These are overlapping clusters, not mutually exclusive silos.

## Cross-question dependency matrix

Legend: **D** = direct scientific interface to test; **M** = shared mathematical/method interface; **O** = observational/phenomenological interface; **—** = no dependency asserted yet.

| | Q1 | Q2 | Q3 | Q4 | Q5 | Q6 | Q7 | Q8 | Q9 | Q10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Q1 | — | D | D | D | M | D | D | O | D | D |
| Q2 | D | — | D | D | M | D | D | M | D | D |
| Q3 | D | D | — | D | D | D | D | M | M | D |
| Q4 | D | D | D | — | D | M | D | M | M | D |
| Q5 | M | M | D | D | — | D | D | D | M | D |
| Q6 | D | D | D | M | D | — | D | D | D | D |
| Q7 | D | D | D | D | D | D | — | M | D | D |
| Q8 | O | M | M | M | D | D | M | — | M | D |
| Q9 | D | D | M | M | M | D | D | M | — | D |
| Q10 | D | D | D | D | D | D | D | D | D | — |

This is an **interface hypothesis map**, not a claim that all arrows are already derived. Each D/M/O edge must eventually point to a named shared operator, observable, transformation or explicit reason why no physical mapping exists. The matrix is intentionally broad to prevent premature single-question tunnel vision.

## Parallel work packages for Stage II

- **WP-A Gauge:** Q1, Q2, Q9; interface to Q7 and Q10.
- **WP-B Geometry/gravity:** Q3, Q4, Q10; interface to Q2, Q5 and Q7.
- **WP-C Matter/topology:** Q5, Q6, Q8; interface to Q1, Q7 and Q10.
- **WP-D Spectral/continuum:** Q3, Q5, Q7; shared validation service for all work packages.
- **WP-E Observables/thermal:** Q1, Q8, Q10; BH1, BBN, CMB and GW interfaces.

Work packages may proceed concurrently. Shared contracts and evidence IDs prevent duplicate or contradictory definitions.

## Stage gates

### Stage I acceptance
- Q-01…Q-09 each have a full question brief and explicit current scope.
- Q-10 has a full proposal and is visibly marked proposed.
- All three scales and all theory clusters are represented.
- Cross-question matrix and work-package map exist.
- Preparation/operator/claim/experiment/run/source/review schemas and templates exist.
- Guest guide documents known numerical and provenance traps.
- AI entry route and truncation/continuation rules are documented.
- Migration inventory maps legacy R/E/PR and file paths to ToV records.
- No claim is made that the entire legacy corpus has already been migrated.

### Stage II acceptance
- All 66 known preparations are migrated with exact lineage and scale roles.
- Existing claims/operators are imported and checked for coverage across all ten questions.
- Each active cluster has at least one reproducible baseline or a precise reason it cannot yet have one.
- Runs have immutable manifests and preserved failures.
- Cross-cluster interface tests run in parallel.
- Generated HTML/search packets are built from canonical records.
- Guest review findings are linked to records and resolved or explicitly deferred.

## Anti-tunnel-vision rule

A question may be advanced deeply when necessary, but its work must identify which cluster interfaces it affects and which parallel work packages can continue independently. No global milestone is blocked by polishing one question unless a shared contract is genuinely required. Research progress is measured across the cluster: new validated objects, independent checks, interface tests, and reduced uncertainty—not by one question's local completion percentage.
