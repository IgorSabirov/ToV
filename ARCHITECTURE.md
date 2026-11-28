# ToV architecture

## Design objective
A new AI/researcher must recover the question, exact mathematical object, assumptions, evidence, limitations and reproduction path without prior conversation. Optimise retrieval and provenance, not the number of files or the size of a single HTML document.

Canonical relation:
`Question → Claim ↔ Operator/Observable → Preparation → Experiment → Run/Result → Source`

## Recommended layout
```
ToV/
  README.md  START_HERE.md  ARCHITECTURE.md  GUEST_GUIDE.md  CONTRIBUTING.md
  science/questions/Q-01.md ... Q-09.md
  science/questions/Q-10_gravity_proposal.md
  catalog/questions.json
  catalog/preparations/PRP-*.yaml
  catalog/operators/OP-*.yaml
  catalog/claims/CLM-*.yaml
  catalog/relations/scale-relations.yaml
  experiments/EXP-*/PROTOCOL.md config.yaml src/ tests/
  results/RUN-*/manifest.yaml stdout.txt stderr.txt diagnostics.json outputs/
  sources/legacy/ sources/external/
  templates/ schemas/ tools/ tests/ site/
```

## Stable IDs
Use immutable IDs: Q-01…Q-09; Q-10 only after ratification; PRP-, OP-, CLM-, EXP-, RUN-, SRC-. Titles may change; IDs do not. Legacy R/E/PR numbers are aliases with exact repository, commit and path.

## Typed relations
Prefer `implements`, `tests`, `uses_operator`, `supports`, `contradicts`, `derived_from`, `analogy_only`, `scale_role`, `supersedes`. Avoid vague `related_to`.

## Atomic claims
One claim contains one bounded statement, assumptions, domain, units, status rationale, supporting/contradicting evidence, non-conclusions and next discriminating test. A theorem, numerical check, paper, execution and physical interpretation are different evidence types.

## Operator contract
Every operator states: state space/dimension; domain/codomain; exact matrix/action; basis order; sign and phase conventions; boundary conditions; units; adjoint/symmetry/self-adjointness or unitarity conditions; spectral variable; mapping to reported observable; multiplicities; limiting cases and independent checks.

Example: if `A = c I - B`, then `lambda_A = c - z_B`. A polynomial in `z_B` cannot be compared directly to eigenvalues of `A`. Store and test the mapping.

## Preparation, experiment, result
A preparation describes reusable prior work. An experiment is a frozen discriminating protocol. A result is one immutable analytical derivation or execution. Never claim a new execution in a preparation summary without a run record.

Each run pins source commit, code/config/data hashes, environment, command, seed, resources, timestamps, exit status, stdout/stderr and diagnostics. Preserve failures; reruns receive new IDs.

## Three-scale model
Scales are cross-cutting classifications, not forced partitions. Each scale relation has label, role (`physical_carrier`, `subsector`, `model_limit`, `method_only`, `cross_scale_bridge`, `observable_interface`), object, mass meaning, justification and limits. A zero eigenvalue is not automatically a massless particle; a molecular internal zero mode is not zero molecular rest mass.

## Gravity
Legacy gravity material is a donor set, not a completed ToV theory. Keep Q-10 proposed until ratified. LQG, spin foams, IsingCauset, CDT, matter backreaction, semiclassical limits, gravitational waves and BH1 are distinct candidate tracks, not presumed equivalent.

## HTML and AI retrieval
Markdown/YAML/JSON plus code and run artefacts are canonical. HTML is generated, never hand-edited. Build metadata must state commit, timestamp, manifest digest, record counts and truncation. AI packets must include question, linked records, evidence paths, limitations and an explicit truncation flag/continuation. Never silently truncate.

## CI gates
Validate schemas, unique IDs, relation targets, local paths, hash syntax and recompute hashes when bytes are available. Check claims have scope/status/evidence or explicit open rationale; runs have immutable inputs; numerical tests cover degeneracies, thresholds, complex phases, multiplicities and conditioning. CI PASS is repository integrity, not scientific acceptance.
