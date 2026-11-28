# ToV — research repository

**Purpose:** a reproducible, machine-readable research corpus for studying quantum-mechanical, gauge, geometric, material and gravitational constructions across three physical scales: **massless**, **massive**, and **composite-massive**.

ToV is built for independent inspection by researchers and AI systems. A new visitor should be able to identify the exact question, operator, state, measure, observable, evidence, limitations and reproduction path without prior conversation.

The repository is the canonical source. HTML pages and review bundles are generated views, never the only location of scientific content.

## Start here

1. Read [START_HERE.md](START_HERE.md).
2. Read [ARCHITECTURE.md](ARCHITECTURE.md) before changing structure.
3. Read [GUEST_GUIDE.md](GUEST_GUIDE.md) before reviewing or contributing.
4. Select a question in `science/questions/` and follow its linked claims, operators, preparations and evidence.
5. Use `templates/`; validate machine-readable records against `schemas/`.

## Scientific programme

The initial programme contains nine questions: gauge dynamics, covariance, continuum limits, background artefacts, zero modes and chirality, fermionization, spectral/determinant consistency, solitons/fractionalization, and lattice-QCD algorithms.

A tenth gravity question has been proposed from legacy work. It remains **proposed** until its wording and acceptance criteria are ratified. Do not silently count it as accepted.

Three cross-cutting scales are used: `massless`, `massive`, `composite_massive`. They are not three separate theories. Every preparation-to-scale relation needs a typed role and physical justification. Mathematical analogy alone is not a physical mapping.

## Canonical information layers

| Layer | Location | Purpose |
|---|---|---|
| Questions | `science/questions/` | Scope, hypotheses, exclusions, acceptance tests |
| Preparations | `catalog/preparations/` | Existing work and legacy lineage |
| Operators | `catalog/operators/` | Exact definitions, domains, conventions, units |
| Claims | `catalog/claims/` | Atomic, qualified, source-backed statements |
| Experiments | `experiments/` | Frozen protocols, code, inputs, discriminants |
| Results | `results/` | Immutable run records, raw outputs, diagnostics |
| Sources | `sources/` | Pinned references, licences, hashes |
| Templates/schemas | `templates/`, `schemas/` | Standard contributions and validation |
| Generated views | `site/` or `build/` | HTML/indexes generated from canonical records |

## Evidence discipline

Keep these independent:
- **Scientific status:** `established_within_scope`, `conditional`, `proposed`, `open`, `refuted_within_scope`.
- **Execution status:** `not_run`, `prepared`, `running`, `passed`, `failed`, `blocked`, `not_applicable`.
- **Review status:** `unreviewed`, `guest_reviewed`, `owner_accepted`, `superseded`.

A passing script does not close a scientific question. A source link does not mean its code was run. A hash string does not mean the referenced bytes were checked. A failed numerical method does not automatically refute the scientific statement it was intended to test.

## Contribution contract

Every substantive contribution must include stable IDs; exact question/scale/preparation/operator/claim links; assumptions, conventions, units and domain; pinned source revision and path; command, environment, seed and input hashes; raw output and diagnostics including failures; bounded conclusion and non-conclusions; and the next discriminating test.

Use pull requests. Never overwrite raw results; create a new run ID. Corrections preserve history and identify superseded records.

## Repository state

This is the initial architecture and guest-contribution foundation. It does not claim that the nine questions are solved or that gravity Q10 has been ratified. Legacy R/E/PR identifiers are provenance/search aliases, not ToV question IDs.
