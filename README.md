# ToV — research repository

**Purpose:** a reproducible, machine-readable research corpus for studying quantum-mechanical, gauge, geometric, material and gravitational constructions across three physical scales: **massless**, **massive**, and **composite-massive**.

ToV is built for independent inspection by researchers and AI systems. A new visitor should identify the exact question, operator, state, measure, observable, evidence, limitations and reproduction path without prior conversation.

The repository is the canonical source. HTML pages and review bundles are generated views, never the only location of scientific content.

## Research principle: the whole cluster, not one isolated question

ToV is a coordinated cluster programme. It studies the nine initial questions and a proposed tenth gravity question across shared theory families, operators, carriers and observations. It does not assume that all branches form one theory, nor does it make one question a gatekeeper for the others.

The full programme, cross-question interface matrix and parallel work packages are in [PROGRAMME_MAP.md](PROGRAMME_MAP.md). The two-stage build is specified in [IMPLEMENTATION_PLAN.md](IMPLEMENTATION_PLAN.md).

## Start here

1. Read [START_HERE.md](START_HERE.md).
2. Read [PROGRAMME_MAP.md](PROGRAMME_MAP.md) for the whole cluster.
3. Read [ARCHITECTURE.md](ARCHITECTURE.md) and [GUEST_GUIDE.md](GUEST_GUIDE.md).
4. Select a question from [science/questions/](science/questions/README.md).
5. Follow stable IDs through catalogues, experiments, immutable runs and sources.
6. Use templates and validate records against schemas.

## Scientific programme

Q-01…Q-09 are the initial questions. Q-10 gravity is included in the complete architecture as a **proposal pending owner ratification**. See [catalog/questions.json](catalog/questions.json). The three scales remain cross-cutting: `massless`, `massive`, `composite_massive`.

## Evidence discipline

Keep independent:
- **Scientific status:** `established_within_scope`, `conditional`, `proposed`, `open`, `refuted_within_scope`.
- **Execution status:** `not_run`, `prepared`, `running`, `passed`, `failed`, `blocked`, `not_applicable`.
- **Review status:** `unreviewed`, `guest_reviewed`, `owner_accepted`, `superseded`.

A passing script does not close a scientific question. A source link does not mean its code was run. A hash string does not mean referenced bytes were checked. A failed numerical method does not automatically refute the scientific statement it intended to test.

## Contribution contract

Every substantive contribution includes stable IDs; exact question/scale/preparation/operator/claim links; assumptions, conventions, units and domain; pinned source revision and path; command, environment, seed and input hashes; raw output and diagnostics including failures; bounded conclusion and non-conclusions; and next discriminating test.

Use pull requests. Never overwrite raw results; create a new run ID. Corrections preserve history and identify superseded records.

## Implementation state

The architecture is implemented in two stages. Stage I establishes the complete programme map, all question briefs, scales, clusters, templates and guest/AI contracts. Stage II migrates the full preparation corpus and implements experiments and cross-cluster validation in parallel. The current PR is the architecture/skeleton stage; it does not claim the legacy corpus has already been migrated or all science reproduced.
