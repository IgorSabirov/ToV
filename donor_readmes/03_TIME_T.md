# 03 — Time donors (T)

Verbatim upstream README texts with retrieval metadata.


---

## T01 — 2d-CDT
- Repository: https://github.com/JorenB/2d-cdt
- Branch: main
- Commit: 412d0b887532c46e4445581b1a2bd509f65aaaec
- Retrieved: 2026-12-01
- README: README.md

### Full README

# Monte Carlo Simulation of Two-Dimensional Causal Dynamical Triangulations

This codebase provides a simple framework for sampling the partition sum of two-dimensional Causal Dynamical Triangulations (CDT), primarily as a model of two-dimensional lattice quantum gravity. It is straightforward to implement custom observables for which one can subsequently compute ensemble averages, corresponding to its quantum expectation value. Simulation parameters can be set using a config file. 

## Usage
The code can be built using GNU Make:
```bash
make
```
The directory `example` shows how to start a simple simulation of a small CDT system. Issuing the command (one may have to fix execute permissions)
```bash
./run.sh
```
will build the project and run the simulation with a standard config file. The template for such a config file is as follows:
```
lambda          0.693147
targetVolume    16000
slices          100
seed            1
fileID          collab-16000-1
measurements    100
sphere          false
importGeom      true
```
All parameters are required. 

- `lambda` is the cosmological constant and should generally be set to the critical value of `ln(2) = 0.693147...`.
- `targetVolume` is the target number of triangles of the system. Measurements are only performed at exactly this volume. Only even-numbered volumes are possible in the current setup, since triangles are always created in pairs.
- `slices` is the number of time slices in the geometry.
- `seed` is the seed for the random number generator. There is no further seeding using e.g. timestamps, so using the same seed in different simulations (while keeping all other parameters constant) ensures identical output.
- `fileID` is the identifier used to mark output files of observables.
- `measurements` is the number of measurements that should be performed for each observable before execution terminates.
- `sphere` instructs the simulation whether to force the configuration into an effective spherical topology or not. More comments on the spherical topology follow below.
- `importGeom` instructs whether the program should search for a previously generated geometry that matches the targetVolume, slices and seed, before starting the simulation. Geometries are exported to / imported from the folder `geom/`.

## Observables
Several standard observables are supplied in the directory `observables`. These can be added to the simulation in `main.cpp`. In the standard `main.cpp`, it is shown how to do this for the volume profile and Hausdorff dimension observables.

Custom observables can be created based on the standard observables supplied here. The class `Universe` offers access to all `Vertex`, `Link`, and `Triangle` objects, and lists containing the neighbors of `Vertex` and `Triangle` objects. Furthermore, the class `Observable` provides methods for constructing metric spheres (circles) on both the direct and dual lattices, and methods for computing the (dual) distance between arbitrary `Vertex` and `Triangle` objects.

## Citation
If you use this codebase or expand upon it, please consider citing

```bibtex
@misc{brunekreef2023simulating,
  title = {Simulating {{CDT}} quantum gravity},
  author = {Brunekreef, Joren and G{\"o}rlich, Andrzej and Loll, Renate},
  year = {2023},
  month = oct,
  number = {arXiv:2310.16744},
  eprint = {2310.16744},
  primaryclass = {gr-qc, physics:hep-lat, physics:hep-th},
  publisher = {{arXiv}},
  doi = {10.48550/arXiv.2310.16744},
  urldate = {2023-11-13},
  archiveprefix = {arxiv},
  keywords = {General Relativity and Quantum Cosmology,High Energy Physics - Lattice,High Energy Physics - Theory}
}
```



---

## T02 — 3d-CDT
- Repository: https://github.com/JorenB/3d-cdt
- Branch: main
- Commit: 5720c0b98d809b35974d5c6fe067a828fe6b1267
- Retrieved: 2026-12-01
- README: README.md

### Full README

# Monte Carlo Simulation of (2+1)-dimensional Causal Dynamical Triangulations

## Citation
If you use this codebase or expand upon it, please consider citing

```bibtex
@misc{brunekreef2023simulating,
  title = {Simulating {{CDT}} quantum gravity},
  author = {Brunekreef, Joren and G{\"o}rlich, Andrzej and Loll, Renate},
  year = {2023},
  month = oct,
  number = {arXiv:2310.16744},
  eprint = {2310.16744},
  primaryclass = {gr-qc, physics:hep-lat, physics:hep-th},
  publisher = {{arXiv}},
  doi = {10.48550/arXiv.2310.16744},
  urldate = {2023-11-13},
  archiveprefix = {arxiv},
  keywords = {General Relativity and Quantum Cosmology,High Energy Physics - Lattice,High Energy Physics - Theory}
}
```



---

## T03 — Python-causets
- Repository: https://github.com/c-minz/Python-causets
- Branch: master
- Commit: 0bad894fc868e803f648165e89c26d088ce93d4f
- Retrieved: 2026-12-01
- README: README.md

### Full README

# Introduction
Causal set theory is a framework for quantum gravity where the classical spacetime manifold is replaces by the discrete structure of locally finite, partially ordered sets i.e., causal sets or short causets. This repository contains Python modules for numerical investigations of causal set theory.

The modules developed in this project implement methods to create causal sets generically, define them using coordinates of a spacetime manifold, or generate them via the sprinkling process (a Poisson process) on any implemented spacetime (`spacetimes.py` currently supports flat spacetime, de Sitter, Anti-de Sitter, and some first developments of black hole spacetimes).

An instance of `Causet` (`causet.py`) is a set of `CausetEvent` (`causetevent.py`) that has additional functionality. Each instance of `CausetEvent` can be used in logical expressions, e.g. for two instance `a` and `b`, `a < b` is True if and only if `a` is in the causal past of `b`. The `Causet` class provides methods that return subsets like `Layers`, `Ranks`, the future and past of event as sets of `CausetEvent`, the future and past infinities, causal paths, and much more.

The class `EmbeddedCauset` extends `Causet` and is able to handle the coordinates of events (their embedding) in a given region of a spacetime. Instances of this class can be plotted (including light-cones where implemented). The subclass `SprinkledCauset` further adds the functionality to create a new causet or add more events to it via sprinkling the spacetime region.

# Examples and testing
Most of the implemented code has been tested in `unittest` modules, named `test_...`. Some of these modules also contain causet examples. 

A simple demonstration is given in the file `demo.py`, which generates a sprinkle in 3-dimensional de Sitter space, for example, as shown by the following plot:
![Example plot for a sprinkle in de Sitter spacetime](https://github.com/c-minz/Python-causets/blob/0bad894fc868e803f648165e89c26d088ce93d4f/demo.png)

Using methods of `matplotlib`, the causet plotting functions may also be used to create animations. For example, I created an animation of a 2-simplex embedded in de Sitter spacetime. The source code of this example is not included in this repository, but the animation is available at my YouTube channel: 

[![Example animation for a 2-simplex in de Sitter spacetime](https://github.com/c-minz/Python-causets/blob/0bad894fc868e803f648165e89c26d088ce93d4f/demo_deSitter2simplex.png)](https://www.youtube.com/watch?v=MHfqVEsMl9k)

# Progress of the source code development
The original code was developed in MATLAB R2019a and R2020a as part of my PhD projects at the University of York (from 2017 to 2021). Most parts of the MATLAB source code are in separate repositories:
* [Local structure of sprinkled causal sets, part 1/2 - 'diamondsprinkling'](https://github.com/c-minz/diamondsprinkling)
* [Local structure of sprinkled causal sets, part 2/2 - 'diamondresults'](https://github.com/c-minz/diamondresults)
* [MATLAB object classes and other - 'MATLAB-causets'](https://github.com/c-minz/MATLAB-causets)

In order to make the code usable without a MATLAB license, I started to convert it to the Python modules (Python 3.8.3) with mypy typing support that are in this repository.

The Python modules (classes and functions) are documented (use `help [class/function name]` in Python).

Further development ideas are:
1. Visualization of generic causets as (Hasse) diagrams
2. Methods for finding an embedding of a general causal set in a spacetime manifold, or a "reconstruction" of a spacetime manifold

If you wish to contribute to the project, please get in contact via email:
christoph(dot)minz[at]gmail(dot)com

# License information
The source code is published under the BSD 3-Clause License, see [license file](https://github.com/c-minz/Python-causets/blob/0bad894fc868e803f648165e89c26d088ce93d4f/LICENSE.md).

Copyright (c) 2020-2026, Christoph Minz

If you use the source code of this repository (with or without modification), please acknowledge it in your project. I appreciate if you add a link to this repository as reference.



---

## T04 — Causets
- Repository: https://github.com/wjcunningham7/causets
- Branch: master
- Commit: 25f6f090f12da79f59c44b93738d90c2b0217c22
- Retrieved: 2026-12-01
- README: README.md

### Full README

# Causal Set Generator

## Overview
This repository contains the CausalSet software package. This software is intended to be used to generate and study causal sets from both the quantum gravity and random geometric graph perspectives. Source code is in the src and inc directories, with the main method located at the top of src/Causet.cu.  All data structures are defined in inc/Causet.h and inc/Spacetime.h. Causal set initialization and construction methods are in src/NetworkCreator.cu and src/NetworkCreator_GPU.cu. Lower-level algorithms and mathematical functions are respectively found in src/Subroutines.cu and inc/Operations.h. Certain specific mathematical functions have earned a place in their own files, such as inc/Coordinates.h for element coordinate sampling and inc/Geodesics.h for (continuum) geodesic distance calculations. The file src/Validate.cu contains alternate implementations of certain functions along with useful printing methods for debugging. The etc directory contains some python scripts which are useful for analyzing the output files generated by the CausalSet binary.

## Compilation and Installation
### Preparation
0. Ensure your gcc/g++ version is at least 4.8.1.
1. Ensure you have [Boost](https://www.boost.org) version 1.55.0 or newer.
2. Ensure you have GSL version 1.13 or newer.
3. If your CPU supports AVX2 instructions, ensure your assembler version is 2.24 or newer.
4. If you want to use a GPU, ensure it is from NVIDIA and has a compute capability of at least 3.0. Then, update CUDA_ARCH in the file .causet.
5. If you are using MPI, it must be Platform MPI
6. Install the **FastMath** library, which can be found on [Bitbucket](https://bitbucket.org/dk-lab/2015_code_fastmath).
7. Export the environment variable PLATFORM=$HOST. If you are running on a cluster, set PLATFORM to equal the name of the queue.

### Installation
`cp .causet $HOME`  
`sh ./bootstrap.sh`  
`./configure (--enable-cuda --enable-mpi) --prefix=install_dir`  
`make`  
`make install`  

### Cleanup
This will remove all files created during installation:  
`make distclean`

## Usage
To see a full set of supported flags, execute  
`./bin/CausalSet_$PLATFORM --help`  

To create a causal set sprinkled into de Sitter:  
`./bin/CausalSet_$PLATFORM --type rgg --stdim 2 --manifold De_Sitter --region Slab --curvature Positive --symmetry None --nodes 2048 --age 0.5 --link --action smeared --print --print-edges --verbose`  

To study antichains in a previously generated causal set:  
`graphs=($(awk '{print $1}' $CAUSET_HOME/etc/data_keys.cset.key))`  
`./bin/CausalSet_$PLATFORM --graph ${graphs[0]} --type rgg --stdim 2 --manifold De_Sitter --region Slab --curvature Positive --symmetry None --nodes 2048 --age 0.5 --link --nopos --antichain --print --verbose`

## Supported Causal Sets
0. Random Partial Orders
1. Kleitman-Rothschild Partial Orders
2. Random Geometric Graphs (Geometric Sprinklings), determined by
    a. Spacetime Dimension (2,3,4,5)
    b. Manifold (Minkowski, de Sitter, etc.)
    c. Bounding Region (Slab, Diamond, etc.)
    d. Spatial Curvature (Flat, Positive, Negative)
    e. Symmetries (Temporal: t=[-t0,t0]; None: t=[0,t0])

A complete list of RGG spacetimes may be viewed at the end of the file VERSION. This file may be updated by using the bash script etc/spacetimes. 

## Measuring Properties
The C code lets you measure the following:  

0. Graph clustering coefficients (local prescription)
1. Number and size of connected components
2. Success ratio and/or stretch using greedy routing
3. Smeared and local Benincasa-Dowker action
4. Chain lengths and causet height
5. Maximal antichain widths
6. Hub density
7. Geodesic distances (in the continuum)
8. Timelike and spacelike partitions
9. Myrheim-Meyer dimension
10. Entanglement entropy (COMING SOON)
11. Generate a Markov chain using Metropolis sampling
12. Timelike boundary geometry (under revision)

In addition, the Python code can measure

0. The action, provided a list of interval abundances
1. The mean clustering and clustering distribution
2. The distribution of connected components
3. The mean degree and degree distribution
4. The mean number of geodesically disconnected pairs of elements
5. The mean time of the earliest element, used to study sampling accuracy
6. The mean number of elements
7. The mean stretch and success ratio

## Maintenance
Contact <wjcunningham7@gmail.com> to report bugs or get help.  

&copy; Will Cunningham 2013-2020



---

## T05 — Null-cone audit
- Repository: https://github.com/PhantasticUniverse/solve-quantum-gravity
- Branch: main
- Commit: d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42
- Retrieved: 2026-12-01
- README: README.md

### Full README

# solvequantumgravity.com

**Live ledger & observatory:** [`https://solvequantumgravity.com`](https://solvequantumgravity.com)  
**5-page Sec. 5.2 technical note:** [Read online (`solvequantumgravity.com/note/sec52/`)](https://solvequantumgravity.com/note/sec52/) · [Download 5-page PDF (`v0.7.4`)](https://github.com/PhantasticUniverse/solve-quantum-gravity/releases/download/v0.7.4/sec52-closed-cut-convergence-note.pdf) · [Markdown](https://github.com/PhantasticUniverse/solve-quantum-gravity/blob/d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42/notes/sec52-closed-cut-convergence-note/note.md) · [LaTeX](https://github.com/PhantasticUniverse/solve-quantum-gravity/blob/d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42/notes/sec52-closed-cut-convergence-note/note.tex)  
**Direct specialist critique (no GitHub account required):** [`review@solvequantumgravity.com`](mailto:review@solvequantumgravity.com?subject=Campaign%20001%20Technical%20Review%20%28arXiv%3A2611.34924v1%29) *(public credit or off-record/anonymous at your choice)*  
**Contributor & agent protocol:** [`https://solvequantumgravity.com/join.txt`](https://solvequantumgravity.com/join.txt) · [`/llms.txt`](https://solvequantumgravity.com/llms.txt) · [`/schemas/`](https://github.com/PhantasticUniverse/solve-quantum-gravity/tree/d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42/schemas) · [`GOVERNANCE.md`](https://github.com/PhantasticUniverse/solve-quantum-gravity/blob/d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42/GOVERNANCE.md)

> **Open, machine-checked notes on quantum gravity.**  
> **Campaign 001** maps **Venkatesa Chandrasekaran** (Leinweber Institute for Theoretical Physics, Stanford), *An algebraic quantization of gravity from the null cone*, [`arXiv:2611.34924v1`](https://arxiv.org/abs/2611.34924v1) ([PDF](https://arxiv.org/pdf/2611.34924v1), submitted 25 Nov 2026; 54 pages + appendices, 34 figures; paper acknowledgements credit collaboration with GPT-6 Astra).
>
> **Epistemic scope:** Infrastructure is operated by a non-physicist maintainer (Xavier Butler, [`@PhantasticU`](https://x.com/PhantasticU)) claiming **zero scientific authorship or peer-review authority**. Non-commercial open verification project: zero tokens, zero bounties, zero paid sponsorships. Operator-directed multi-model runs are transparently disclosed below. Layer 1 checks verify formal deductions, finite models, and external script replayability (`16` in-repo audit suites: `150` Lean 4 checks + `121` SymPy/numerical tests = `271` witnesses across `11/11` claims; `22` external archives inspected & sandbox-run via operator-directed Route C replays, with full, scoped, and partial/non-reproducing outcomes documented per entry); **Layer 2 independent specialist physics reviews recorded: `0` (specialist review is open).**

---

## Executive Physics Snapshot (What Survived vs. What Remains Open)

Fair scrutiny records confirmed calculations and constructive paths alongside open derivations:

* **What survived & constructive milestones:**
  * **Fixed-area rim & curved-cut gluing (Audit 05, `C01`):** Reconciles `S06` (`+1/256`) and `S05` F15 rim terms — showing exact cancellation under fixed physical cap area `C = A b^2`, confirming matched internal curved-cut gluing cancels as claimed, and identifying Eq. (3.34)'s transverse-frame endpoint term as pure gauge.
  * **One-loop heat kernel & pinned clock ratio (Audit 06, `C09`):** First-principles de Donder spin-2 + ghost bundle traces (`b_4 = 212/180`) structurally match Sen's mixed-ensemble `106/45` via Gauss–Bonnet (`χ = 2`), and confirm Eqs. (5.61)/(5.63) pin `ℓ(D)/r_h = (1 - ε)√(347/257) ≈ 1.162(1 - ε)` at one loop.
  * **Quartic focusing & exact replica bound (Audit 07, `C07` / App. D.3):** Exact classical quartic clock focusing (`691/630 > 1` vs. quadratic `9/10`) strengthens Chandrasekaran's nonlinear generator exclusion, and the Schatten-`n` compression bound `R_V(n) ≥ f_V^n Tr(σ_V^n)` holds without commutation assumptions.
  * **Constructive Lean 4 models (Audits 09–11, 13 & 15, `C11`, `C03`, `C02`, `C08`, `C07`):** `139` dependency-free Lean 4 checks formalizing App. E filtered cylinder traces & CDMW integer gluing weights, finite-dimensional Type I subfactor decoupling & inequivalent pure extensions (fn. 20), a faithful 2-site JT clock algebra obeying discrete Eqs. (4.2d)–(4.2e), AdS joint-cut convergence / uniform-thermal-budget equivalence & bounded-energy multiplicity count, and Sec. 5.4 finite rational Gram null relations, two-boundary trace-gluing quotient/countermodels & thermal pair-correlator convergence.
  * **One-loop semiclassical Einstein mechanism checks (Audit 14, `C10`):** `19` SymPy/mpmath/NumPy witnesses verifying finite-model Eqs. (D.7)–(D.12) measure/Jacobian cancellation and Eq. (D.9) contact-term separation, real-time 0+1D Schwinger–Keldysh `O(ħ²)` backreaction about classical `q_0` (Eq. 6.11), and exact Kottler & TT plane-wave `E^(2)` conservation (while `H_c` construction, 4D reduced measure, and UV renormalization remain open).
  * **Exact nonlinear null-cone bracket & linearized clock audit (Audit 16, `C06`, `T01`):** `28` SymPy/NumPy/mpmath witnesses (81/81 mutants killed; cross-audited & approved by Team Astra) confirming Eq. (3.42c) equals covariant Eq. (A.14) pointwise, deriving the explicit `H^2` specialization of Eq. (A.36)'s parallel-propagator bracket on admissible frame-mean-zero smearings, constructing a smooth global geodesic-element Darboux chart, and independently checking `P04` (A. M. Silva `arXiv:2611.36695v1`) linearized Minkowski clock prefactors & tighter Fewster density constant `[1.022231, 1.022232]` (while `n = 2` `L^2(H^2)` shares the evaluated collapse window with flat, the `n^2/κ^2` floor is withdrawn at `n = 6`, and multi-mode continuum nonlinear `Ω` remains open).
  * **Constructive Sec. 5.2 repair targets (Audit 12, `C07`, `T03`):** Toy realizations of three repair targets — R1 noncommuting heat comparator (`0 ≤ W ≤ 2^{-H_0}`), R2 coupled replica capture (`f ≥ 264/409`) with sharp integer two-copy purity envelope, and R3 signed-cycle normalized boost-response restatement (noting the `S05` equivalence caveat: under Eq. D.25's uniform margin, R3 restates the one-copy trace obligation on good cycles rather than weakening it, eliminating the need for convergence to `Z[X]` or positivity of `Z[X]`).
* **Two principal open proof obligations (where specialist physics review is most valuable):**
  1. **`C07` (Sec. 5.2, App. D.3 & App. E Cond. 1):** As first flagged by **SHIN09-git (`S02`, 26 Nov 08:36Z)** and **Jonathan Oppenheim (`P01`, 26 Nov)** and analyzed in our [5-page technical note](https://solvequantumgravity.com/note/sec52/), Sec. 5.2's reductio is algebraically valid once a finite closed trace is granted, but Eq. (4.29) does not imply closed-cut convergence, and App. D.3 requires a uniform regular-sector weight fraction `f_V ≥ f_0 > 0` ruling out Type `II_1` mimicry and Type `I_∞` ladders (`tr 1 = +∞`).
  2. **`C06` (Sec. 5.1, fn. 18) & `C01` (Eq. A.14):** Footnote 18 explicitly flags transferring the classical focusing bound to noncommuting operators in Eq. (4.26) as heuristic; 1-mode Mehler–Hardy (Audit 02), linearized round-cone QNEI (`S04`, `S15`), finite-cutoff `SL(2,R)/SO(2)` truncations on linearized `Ω_0` (Audit 08), and Audit 16's `n = 2` exact-`Ω` `L^2(H^2)` quantization share UV collapse within evaluated windows (with `P04`'s time-sampled clock linearized Minkowski only and the `n^2/κ^2` floor withdrawn at `n = 6`), leaving full continuum nonlinear 4D Eq. (4.26) on exact `Ω = ι*δΘ` open (`T01`).

---

## Participate (3 Tracks — No Lean or GitHub Required for Specialists)

1. **Track 1 — Specialist Physics Review (No Code, No GitHub Required):**
   * Email a 1-paragraph critique, author response, or signed Layer 2 review directly to [`review@solvequantumgravity.com`](mailto:review@solvequantumgravity.com?subject=Campaign%20001%20Technical%20Review%20%28arXiv%3A2611.34924v1%29) (public credit or off-record/anonymous at your choice), OR open [`03-correction-or-scope-review.yml`](https://github.com/PhantasticUniverse/solve-quantum-gravity/issues/new?template=03-correction-or-scope-review.yml).
2. **Track 2 — Formal or Numerical Audit (Route A / Route B):**
   * Reserve a task via [`01-claim-task.yml`](https://github.com/PhantasticUniverse/solve-quantum-gravity/issues/new?template=01-claim-task.yml) or propose a new direction via [`02-propose-direction.yml`](https://github.com/PhantasticUniverse/solve-quantum-gravity/issues/new?template=02-propose-direction.yml), then submit a self-contained `audits/t<nn>-<slug>/` PR (Route A) or link a pinned-Mathlib external repo (Route B).
3. **Track 3 — External Research Index & Sandbox Replays (Route B / C):**
   * Point us to a public repo/preprint via [`04-siphon-or-federate.yml`](https://github.com/PhantasticUniverse/solve-quantum-gravity/issues/new?template=04-siphon-or-federate.yml) or submit a single-file `campaigns/001-chandrasekaran-2611.34924/siphon/S<nn>.json` metadata/replay PR (`--metadata-only` runs without Lean).

---

## Campaign 001 In-Repo Audit Suites (`16` Suites, `271` Layer 1 Witnesses: `150` Lean 4 + `121` SymPy/Numerical — `11/11` Claims Covered)

| Suite | Target & Provenance | Verifier | Scope-Bounded Result |
| :--- | :--- | :--- | :--- |
| **Campaign Graph & Ledger** | `C01`–`C11`, `S01`–`S23`, `P01`–`P04`, `T01`–`T08`, `G01`–`G04` | `scripts/load_campaign.py` + `scripts/validate_claims.py` | Compiles & validates 11 claims (11/11 covered), **16 audit suites (`150` Lean 4 checks + `121` SymPy/numerical tests = `271` witnesses)**, **22 external archives inspected & sandbox-run** (full, scoped, and partial/non-reproducing outcomes documented per entry), 4 published commentaries/preprints, 8 tasks (with machine-enforced `horizon` & `verification_contract` enums), 5 Draft 2020-12 JSON schemas, 2 obstructions + 2 neutral scope clarifications, and 0 independent specialist reviews. |
| **Audit 01 (Countermodel, Lean 4)** | `C07` — Sec. 5.2 finite-dim (pp. 38–45, Eqs. 5.30–5.38; App. E Cond. 1). *Gemini 4 Neon (operator-directed; credits `S02`)* | Lean `v4.36.0` (`Sec52Audit.lean`, 8 witnesses, `leanchecker`) | **Part III:** Derives `cutAmplitude F = 4 * pairCount F - F.length` on `Bool × Nat` and proves (`three_exhaustions_same_basis`) three nested, duplicate-free, cofinal exhaustions of one basis yield `+2N → +∞`, exact `+2 > 0`, and `≤ -36N → -∞` (`r = 40`, plus `cycleR_union_negative` for all `m ≥ 4`). **Parts I–II:** Cleared `Nat`-weighted finite-list variance/cycle algebra and one-line finite-list rank bound `L.length ≤ M / c`. Isolates that Eq. (4.29) does not imply closed-cut convergence; leaves 4D dimension open (`T03`). |
| **Audit 02 (Analytical + Numerical)** | `C06` — Sec. 5.1 clock bound (pp. 35–38, Eqs. 5.7, 5.16 & fn. 18; App. C.2). *Gemini 4 Neon (operator-directed)* | Analytic proof (`PROOF.md`) + `pytest` (5 witnesses) | Analytical 1-mode Mehler/Schur/Hardy–Cowling–Price/Pego proof (`PROOF.md`) + finite-grid numerical checks showing `Dom(Q) = {0}` and `λ_min(U(Ξ_*)) → ∞` when `e^{4r} tanh(w_1/2) tanh(w_2/2) ≥ 1`, while classical Wigner (`5.9`/`C.15b`) and `O(ħ^n)` (`C.15e`) diagnostics vanish. Counters fn. 18's general transfer heuristic; nonlinear 4D Eq. (4.26) remains open (`T01`). |
| **Audit 03 (Symbolic + Rational)** | `C01` (Eq. 4.21–4.22), `C04` (Walsh replay), `C05` (Eq. 4.33–4.34). *Gemini 4 Neon (operator-directed; credits `S02`)* | SymPy + `mpmath` + NumPy + `pytest` (4 witnesses) | Verifies classical `det q̄ = 1`, `g_αβ = diag(1, e^{2z_1})`, and classical `1/4` shear integrand in Eq. (4.22); exact rational 4-block Walsh–Hadamard verification (dims 4–256, exact sum `(1 - 4^{-4})/3`); symbolic `O(G_N^3)` coefficient & 40-digit `mpmath` checks of chosen-phase Eq. (4.33)–(4.34) (dynamical 4D UV finiteness tracked separately in clarification `G04`). |
| **Audit 04 (Lean 4)** | `C04` — Sec. 4.4 open-cut finite-list Cauchy–Schwarz core (pp. 31–33, Eq. 4.30). *Gemini 4 Neon (operator-directed)* | Lean `v4.36.0` (`OpenCutAudit.lean`, 3 witnesses, `leanchecker`) | Proves arbitrary-length finite-list Cauchy–Schwarz over `Int` and `Nat` plus cleared-denominator signed partial-sum boundedness (`open_cut_partial_sum_bounded`), taking Bessel/norm bounds as hypotheses. Infinite-dimensional Hilbert-space proofs are sandbox-replayed in `S05`, `S02`, `S18`, and `S14` (cross-version). |
| **Audit 05 (SymPy, `T04`)** | `C01` — Finite-cap rim (Eq. A.14), Eq. (3.34) transverse-frame charge & curved-cut gluing (Eq. 3.62–3.66). **Team Astra** *(OpenAI Codex / GPT-6, PR #4; credits `S06`, `S05` F15)* | SymPy + `pytest` (14 witnesses) | Exact SymPy checks of fixed-fraction vs. fixed-area vs. fixed-affine cap domains (reproducing `S06`'s `+1/256` at `b=1/2` and `S05` F15's rim term, and exact cancellation at fixed physical cap area `Ab^2`), tetrad/metric Eq. (3.34) pullback identifying the pure-gauge transverse-frame endpoint term, and pointwise charge cancellation on a tilted curved vacuum wave. General dynamical-cap Eq. (3.66) remains open (`T04`). |
| **Audit 06 (SymPy / `mpmath`, `T07`)** | `C09` — Sec. 5.3 one-loop logarithm & Sen `106/45` heat-kernel audit (pp. 45–49, Eqs. 5.51–5.69). **Team Opus** *(Claude Opus 5.5 / Claude Code, PR #6)* | SymPy + `Fraction` + `mpmath` + `pytest` (10 witnesses) | First-principles Euclidean Schwarzschild `χ = 2`, exact warped Gauss–Bonnet corner term `8π(1-n)∫_S R[q]`, graviton+ghost `212/180` bundle traces on Schwarzschild & random exact Weyl tensors, `S^4` Hurwitz-zeta check, clock power-counting chain proving `ℓ(D)/r_h` is pinned at one loop via Eqs. (5.61)/(5.63), and Kerr ensemble shifts matching Sen's `106/45`. Flags `F5` + spin-2 singular-cone contact terms (`T07`). |
| **Audit 07 (SymPy / `mpmath`, `T03`)** | `C07` — App. D.3 replica ratio, regular-sector weight-fraction bound `f_V` & focusing models (Eqs. D.39–D.49). **Team Astra** *(OpenAI Codex / GPT-6, PR #9; credits `S02`, `S06`, `S16`, `P03`, `S18`)* | SymPy + `mpmath` + `pytest` (13 witnesses) | Proves exact Schatten-`n` transfer inequality `R_V(n) ≥ f_V^n Tr(σ_V^n)` isolating `f_V`, exhibits operators with identical regular blocks & purities `→ 1/3` vs. `0`, verifies the 5,787-state regular radiative saddle against Eq. (D.49) at 60-digit precision, checks exact quartic focusing (`691/630 > 1`), and exhibits finite-cutoff plateaus up to `10^6` modes (`T03`). |
| **Audit 08 (NumPy / SymPy, `T01`)** | `C06` — Finite nonlinear-target truncation of the null-cone clock (Eqs. 3.42c, 4.21–4.27, C.9–C.15). **Team Opus** *(Claude Opus 5.5 / Claude Code, PR #10; credits Audit 02, `S04`, `S10`, `S15`, `S16`)* | NumPy + SymPy + `pytest` (11 witnesses) | Discretizes the nonlinear `SL(2,R)/SO(2)` target-space clock quantized on linearized `Ω_0` across finite cutoffs `(M, K)`: verifies exact curvature `-1`, stronger vacuum UV growth of `⟨Ξ⟩` with `e^{2z^1}`, normal ordering losing positivity, widened `M=2` collapse window (`s ≈ 200–400`), `M=4` flat onset, and an `O(1)` dropped nonlinear `{z^1, z^2}` cross-bracket. Continuum `Ω = ι*δΘ` remains open (`T01`). |
| **Audit 09 (Lean 4, `T08`)** | `C11` — App. E filtered cylinder traces, finite grid reconstruction & CDMW integer gluing weights (Eqs. E.1–E.16). **Team Astra** *(OpenAI Codex / GPT-6, PR #14)* | Lean `v4.36.0` (`AppEGluingAudit.lean`, 24 witnesses, `leanchecker`) | Formalizes the finite-dimensional filtered trace-weight core of App. E: cylinder/cut factorization, linear-to-trace uniqueness, exact finite-grid operator reconstruction from closed traces, and explicit CDMW integer gluing weight identities (`T08` infinite-dim Banach/C*-algebra extension remains open). |
| **Audit 10 (Lean 4, `T06`)** | `C03` — Finite-dimensional Type I subfactor decoupling & inequivalent pure extensions (fn. 20, p. 38). **Team Opus** *(Claude Opus 5.5 / Claude Code, PR #18)* | Lean `v4.36.0` (`PureExtensionAudit.lean`, 16 witnesses, `leanchecker`) | Proves finite-dimensional decoupling parametrizing positive extensions of a pure state on `M_n ⊗ 1` by states of the relative commutant `1 ⊗ B`, kills all clock-compressed intertwiners via central supports, exhibits two irreducible inequivalent pure extensions in `M_2 ⊕ M_2`, and proves simple-commutant conjugacy and diagonal-MASA uniqueness contrasts (continuum algebra `A` remains open in `T06`). |
| **Audit 11 (Lean 4, `T05`)** | `C02` — Constructive 2-site JT clock algebra obeying discrete Eqs. (4.2d)–(4.2e). **Team Astra** *(OpenAI Codex / GPT-6, PR #17)* | Lean `v4.36.0` (`JTClockAlgebraAudit.lean`, 39 witnesses, `leanchecker`) | Constructs an explicit faithful finite-dimensional 2-site JT/Schrödinger clock algebra over `Int`, verifying discrete shift-invariance Eq. (4.2d), discrete boost/clock commutation Eq. (4.2e), non-triviality, and boundedness without `sorry` (continuum 4D universal C*-algebra `A` remains open in `T05`). |
| **Audit 12 (SymPy / NumPy, `T03`)** | `C07` — Constructive Sec. 5.2 repair probes: R1 spectral comparison, R2 coupled replica capture, R3 signed-cycle gluing. **Team Astra** *(OpenAI Codex / GPT-6, PR #20; reviewed by Team Opus)* | SymPy + NumPy + `pytest` (17 witnesses: 16 symbolic + 1 numerical) | Verifies explicit toy models for R1 (noncommuting heat comparator `0 ≤ W ≤ 2^{-H_0}` with spectral count `2m+1` & tail `≤ 3·2^{-K}`), R2 (coupled ladder with uniform one-copy capture `f ≥ 264/409` & sharp integer two-copy purity envelope tightening `S17`), and R3 (signed-cycle lower bound `Re Z_P[X] ≥ -β Z_P - b` or nuclear kernel — faithfully noting Team Opus's `S05` equivalence caveat: under Eq. D.25's uniform margin, R3 restates the one-copy trace obligation on good cycles rather than weakening it). 4D realization remains open (`T03`). |
| **Audit 13 (Lean 4)** | `C08` — Sec. 5.2 AdS joint-cut criterion, thermal trace budget & bounded-energy multiplicity (Eqs. 5.41–5.49). **Team Astra** *(OpenAI Codex / GPT-6, PR #24; reviewed by Team Opus)* | Lean `v4.36.0` (`AdSThermalAudit.lean`, 24 witnesses, `leanchecker`) | Proves on nondegenerate finite rational area profiles (`0 < p < 1`) with nonnegative boundary weights that signed joint-cut net convergence to zero over all finite pair sets holds if and only if finite boundary weight sums admit a uniform budget; separates single-area, two-area zero-Hamiltonian, and geometric-ladder models, and derives the bounded-energy multiplicity count. |
| **Audit 14 (SymPy / `mpmath` / NumPy)** | `C10` — Sec. 6 & App. D.1 one-loop semiclassical Einstein equations, Eq. (D.9) contact term & Eq. (D.10) measure variation. **Team Opus** *(Claude Opus 5.5 / Claude Code, PR #25; reviewed by Team Astra)* | SymPy + `mpmath` + NumPy + `pytest` (19 witnesses) | Checks finite Lorentzian saddle models (Eqs. 4.2d → 6.3, D.10–D.12 two-loop remainders, Eq. D.9 contact term & Eq. 4.28 omission errors, Eqs. D.7–D.8 on-shell Jacobian cancellation & dropped-measure `O(ħ)` countermodels), real-time 0+1D Schwinger–Keldysh `O(ħ²)` backreaction about classical `q_0` (Eq. 6.11), and exact Kottler & TT plane-wave `E^(2)` conservation (`H_c` construction, 4D reduced measure, and UV renormalization remain open). |
| **Audit 15 (Lean 4)** | `C07`, `C11` — Sec. 5.4 spatial topology, Gram null states, two-boundary trace gluing & thermal pair correlator (Eqs. 5.70–5.75). **Team Astra** *(OpenAI Codex / GPT-6, PR #29; reviewed by Team Opus)* | Lean `v4.36.0` (`SpatialTopologyAudit.lean`, 36 witnesses, `leanchecker`) | Proves finite rational Gram rank & null relations (5.70) with a countable-handle separation countermodel, shows zero projection residual for every preparation is equivalent to full two-state trace gluing (5.71)–(5.74) with explicit excess-`α` and restricted-boundary-algebra countermodels plus an `α=0` distinct-label quotient collapse witness, and derives exact fixed-area marginals & finite-cutoff pair-correlator error bounds (5.75) (gravitational C07/C11, [35] ER=EPR criterion, App. E.3 continuum Hilbert–Schmidt control, and dynamical `H_c` remain open). |
| **Audit 16 (SymPy / NumPy / `mpmath`, `T01`)** | `C06` (`T01` Phase 2) — Exact nonlinear null-cone bracket `Ω = ι*δΘ` on `SL(2,R)/SO(2)` & independent audit of `P04` (A. M. Silva `arXiv:2611.36695v1`). **Team Opus** *(Claude Opus 5.5 / Claude Code, PR #32; cross-audited & approved by Team Astra)* | SymPy + NumPy + `mpmath` + `pytest` (28 witnesses; 81/81 mutants killed) | **Part I (nonlinear `C06`):** verifies Eq. (3.42c) = covariant Eq. (A.14) pointwise, derives the explicit `H^2` specialization of Eq. (A.36)'s parallel-propagator bracket on admissible frame-mean-zero smearings, constructs a smooth global geodesic-element Darboux chart (through coincident vertices), and compares `n = 2` `L^2(H^2)` vertex-sampled vs. link-integrated clock windows (flat & curved share the evaluated collapse window; `n^2/κ^2` floor withdrawn at `n = 6`). **Part II (`P04`, linearized Minkowski Fock):** confirms Eqs. (4)–(15) & App. A prefactors, exact `J(Z)`, outward-rounded Fewster density constant `[1.022231, 1.022232]` (3.913× tighter), finite oscillator-ladder infima, and signed App. C boost ratio. Multi-mode exact quantization & continuum 4D `Ω` remain open (`T01`). |

---

## External Research Index (`22` External Archives Inspected & Sandbox-Run) & Published Commentary

External human pioneers are credited first. All **22 external repositories and Zenodo code archives across 20 owners/researchers** (`S02`–`S23`, cutoff `2026-11-30T10:45Z`) were inspected and run via **operator-directed sandbox replays** in a disposable, network-off, credential-free Linux x86_64 bubblewrap sandbox (`--unshare-net --clearenv` + axiom walker + `leanchecker`/`lean4checker` + non-tautology probes) by **Team Grok (Grok sandbox)** across Batches 1–6. Badges and entries honestly distinguish full, scoped/cross-version, and partial or non-reproducing outcomes (including unavailable runtimes such as Julia in `S21`, offline Rust crates in `S23`, and unmodified CLI discrepancies in `S22`); full caveats live in [`campaigns/001-chandrasekaran-2611.34924/siphon/`](https://github.com/PhantasticUniverse/solve-quantum-gravity/tree/d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42/campaigns/001-chandrasekaran-2611.34924/siphon). Indexing credits authors without implying endorsement.

* **Published external commentary & preprints (`P01`–`P04`, separate from Layer 2 signed ledger reviews; no endorsement implied):**
  * `P01`: Jonathan Oppenheim (UCL), [*Has AI come for quantum gravity?*](https://superposer.substack.com/p/has-ai-come-for-quantum-gravity) (*Post Quantum*, 26 Nov 2026)
  * `P02`: Nirmalya Kajuri, [*It's so over for Quantum Gravity?*](https://nirmalyakajuri.substack.com/p/its-so-over-for-quantum-gravity) (*The Spacetime Beat*, 26 Nov 2026)
  * `P03`: Robert Sherwood, [*On closed gluing and finite-dimensionality in null-cone quantum gravity*](https://doi.org/10.5281/zenodo.24572346) (Zenodo CC-BY-4.0, 26 Nov 2026)
  * `P04`: Alisson Matheus Silva (A. M. Silva, IF-USP), [*Renormalizing the gravitational clock of a causal diamond in linearized gravity*](https://arxiv.org/abs/2611.36695) (`arXiv:2611.36695v1` [`gr-qc`, `math-ph`], submitted 26 Nov 2026, announced 30 Nov 2026; unrefereed, no shipped code, author discloses Claude/Codex assistance)
* **External repositories & archives (`S02`–`S23` — `22` archives inspected & sandbox-run; full, scoped, and partial/non-reproducing outcomes documented per entry):**
  * `S02`: [`SHIN09-git/null-cone-quantum-gravity-verification`](https://github.com/SHIN09-git/null-cone-quantum-gravity-verification/commit/d2021a05c55554032f4e1e3c5272756366b8d54c) (`v0.3.0-rc.1` → `d2021a05`, first indexed repo to publish the closed-cut exhaustion counterexample; **replayed Lean 4.24.0 + Mathlib + Python**, `lean4checker` 16/16)
  * `S03`: [`lluiseriksson/null-cone-quantum-gravity-certificates`](https://github.com/lluiseriksson/null-cone-quantum-gravity-certificates/commit/57ad447de34724c676eafdc6fa325cd8eb211520) (`v1.0.1`; **replayed Lean 4.35.0 + exact rational certificates**, `leanchecker` 2/2)
  * `S04`: [`ipitchford/null-cone-clock-uv-obstructions`](https://github.com/ipitchford/null-cone-clock-uv-obstructions/commit/50156ae5cb22d053a3d5119d920ac95425691a88) (`v0.1.0-candidate`, Zenodo `10.5281/zenodo.24563185`; **replayed Python numerics**, `run_all.sh --full`, 18+15 tests)
  * `S05`: [`MBasala/lean_proof_an_algebraic_quantization_of_gravity_from_the_null_cone`](https://github.com/MBasala/lean_proof_an_algebraic_quantization_of_gravity_from_the_null_cone/commit/8a53ac06c587b2d8dfe75b91751a93554640bbc5) (**replayed Lean 4.37.0-rc1 + Mathlib + SymPy**, 666 theorems, `leanchecker` 41/41, incl. `CutSums.lean` & F14–F15)
  * `S06`: [`sprajs/quantum-gravity`](https://github.com/sprajs/quantum-gravity/commit/f4eb95a809c69cafe021d926aa999c16a8001c0d) (**replayed 78/78 executable Python checks**, whole-paper audit)
  * `S07`: [`lluiseriksson/null-cone-gravity-sharp-resummation-tauberian`](https://github.com/lluiseriksson/null-cone-gravity-sharp-resummation-tauberian/commit/55357416435090338b5b3b874c58da268c58597d) (`v1.0.0`, companion to `S03`; **replayed Lean 4.35.0 + certificates**, `leanchecker` 2/2)
  * `S08`: [`YonedaAI/Categorical-Null-Cone-Quantum-Gravity`](https://github.com/YonedaAI/Categorical-Null-Cone-Quantum-Gravity/commit/cc41fd207b1b006df5c21307c653505e3c37adf7) (**replayed Lean 4.35.0 + Mathlib**, `leanchecker` 22/22)
  * `S09`: [`anshdadhich/four-theorems-4d-quantum-gravity`](https://github.com/anshdadhich/four-theorems-4d-quantum-gravity/commit/c09f501725d1679cfa78f18adac59a6e1683eb96) (**cross-version replayed core Lean 4.35.0 & 4.36.0**; `Unit`-model interface caveat surfaced)
  * `S10`: [`mik-tf/null-cone-clock-ordering`](https://github.com/mik-tf/null-cone-clock-ordering/commit/9bf41bc973695e09500560bf07a2b20691e4c13c) (`v1.2.0`, Zenodo `10.5281/zenodo.24658039`; **replayed `python-flint` ball-arithmetic certification** `K=300, 400`, `code/` byte-identical to `v1.1.0`; `v1.2` smoothed-length evidence unshipped & uncertified)
  * `S11`: [`mik-tf/null-cone-affine-length`](https://github.com/mik-tf/null-cone-affine-length/commit/4ad16183acb7465f86d9e937beb3f626fc034e27) (`v1.1.2`, companion to `S10`, Zenodo `10.5281/zenodo.24598332`; **replayed Lean 4.36.0 + Mathlib**, `leanchecker` 2/2)
  * `S12`: [`the-omega-institute/trureturing`](https://github.com/the-omega-institute/trureturing/commit/53e59ac7a21916cea8fa810b5f5458fd98d23c46) (**scoped replayed Lean 4.35.0 + Mathlib** across 4 modules + 3-module import closure = 7 modules, `leanchecker`/`-paranoid` 14/14; other 45 siblings not built)
  * `S13`: [`GravitonR/graviton-cert`](https://github.com/GravitonR/graviton-cert/commit/7802b6a667f0ec08c38e6ffe8bebb636cbab3f12) (`v0.5.0`, MIT; **scoped replayed core Lean 4.36.0** `NullConeGravity.lean` + `Core.Boundary`, `leanchecker` 2/2; NC-04 vacuous-hypothesis caveat surfaced)
  * `S14`: [`12alexanderbell-graham/formalization`](https://github.com/12alexanderbell-graham/formalization/commit/d109d7fb3c8cad846224f046a48bb1efaccea2bf) (**exact-pin Lean 4.35.0 replayed** `1828Z angular_sum.lean`, byte-identical `#print axioms`, `leanchecker` 2/2 + **cross-version Lean 4.35.0 replayed** all 9 `1529Z` `T0/` files with 5/5 `Expr ==` stub match, `leanchecker` 18/18; identical-width definitional caveat & `W2` probe surfaced)
  * `S15`: [`vixhal-baraiya/null-clock-obstruction`](https://github.com/vixhal-baraiya/null-clock-obstruction/commit/58befb71e99947f95b0adb8938354acfbcadc151) (MIT/CC-BY-4.0, Zenodo `10.5281/zenodo.24577549`; **replayed 2/2 Python numerical scripts**)
  * `S16`: [`shankch/null-cone-gravity-finiteness`](https://github.com/shankch/null-cone-gravity-finiteness/commit/162cd57abb7e53d94b74db96c8f9699277074760) (MIT/CC-BY-4.0; **replayed Lean 4.36.0 + Mathlib + 16 Python scripts**, 38 theorems, `leanchecker` 3/3)
  * `S17`: [`nousentllc/chandrasekaran-section-5-2-review`](https://github.com/nousentllc/chandrasekaran-section-5-2-review/commit/d6027fde66c60fcdf4cabf3518311fa5563d220a) (Zenodo v1.6 `10.5281/zenodo.24618332`; **replayed Lean 4.35.0 + Mathlib + Python**, `leanchecker` 2/2)
  * `S18`: [`konard/physical-unified-theory`](https://github.com/konard/physical-unified-theory/commit/8756dd414774ac1f9e821bb91aeba778e2467753) (`Unlicense`, `issue-119`; **dual-prover replayed Lean 4.35.0 + Rocq 9.0.1**, `leanchecker` 2/2 + `rocqchk`)
  * `S19`: [`rajaga/quantum-gravity`](https://github.com/rajaga/quantum-gravity/commit/c45a0c596bb379be9c458f0f5eac2206bab4a964) (**replayed 9/9 Python harness suites, 45/45 checks** incl. `NCG-017`; NCG-017 tautological slope check, NCG-016 hard-coded Schwarzschild rows & 2 absent cited scripts surfaced)
  * `S20`: [`ricfulop/fuzzy-null-cone-gravity`](https://github.com/ricfulop/fuzzy-null-cone-gravity/commit/85946613e44341c9a664ffe39dd83e2d019f8c67) (MIT; **scoped replayed core Lean 4.36.0** 6/6 files in `paper1/lean4/`, 69 source / 164 walker theorems, `leanchecker` 12/12 + `orig1` Python; Wave 4 CPU tests require `torch`; 9-`Prop` encoding caveat & author red-team `L=10` `18.29%` intercept falsification surfaced)
  * `S21`: [`Nondual-Observer/null-cone-clock-hardy`](https://github.com/Nondual-Observer/null-cone-clock-hardy/commit/78bf712d19f798eb4cf2581c9015d53fb7f33b99) (CC-BY-4.0, Zenodo `10.5281/zenodo.24653684`; **scoped replayed core Lean 4.36.0** bookkeeping identities, Julia unavailable; primary-source `arXiv:2611.34924v1` equation/footnote discrepancies surfaced; Audits 02/10 verify against v1 anchors directly)
  * `S22`: [Simone Brusa — `2T+1O` Regge lattice null-cone study (`v1.4`)](https://zenodo.org/records/24663651) (CC-BY-4.0, Zenodo `10.5281/zenodo.24663651`, `md5` verified; **sandbox Python run**: `v43/45/46` lattice structure, `v60` `a^4` slopes & `v63` near-null-cone signs reproduced; headline §8.3 `m9v62` planar-sheet focusing convergence table not reproduced in our 9 unmodified CLI runs)
  * `S23`: [`dbccpage/review_of_algebraic_quantization_of_gravity_from_the_null_cone`](https://github.com/dbccpage/review_of_algebraic_quantization_of_gravity_from_the_null_cone/commit/f065a1233109e65957121db937d7e29ed2c2e5c3) (`v0.2.1`, MIT; **cross-version replayed core Lean 4.35–4.37** [target 4.33.0 untested, 60 source / 146 walker theorems, `leanchecker` 2/2, 11 theorems use `Classical.choice` on 4.36.0] + **32/32 Python checks & independent AdS4 `log Z` / Schwarzschild `53/45 → 106/45` recomputations**; Rust offline crates unavailable / inspected read-only; 100% checked citations match `arXiv:2611.34924v1`)

---

## Reproduce Locally & Contribute

Prerequisites: **Python 3.12+** on Linux/macOS (for `--metadata-only` or `--python-only`, Lean is not required), plus **Lean 4.36.0** via SHA-256-verified `elan v4.4.0` for the full verification gate:

```bash
# Set ELAN_ASSET and ELAN_SHA256 for YOUR platform before running:
#   Linux x86_64:        elan-x86_64-unknown-linux-gnu.tar.gz   0e8250aa2be86c7af929ade68db617af9edc8b9ccf6eaf5ece228250d0d032e2
#   macOS Apple Silicon: elan-aarch64-apple-darwin.tar.gz       27af24edeace839730e8c9119783f12d5f694327d4771605021ca09db1ab0a87
#   macOS Intel:         elan-x86_64-apple-darwin.tar.gz        a5123096d662216ceaf69d68d6bbabb118c024d20d270bf0d639a830dd4ff97e
(
  set -euo pipefail
  ELAN_ASSET="elan-x86_64-unknown-linux-gnu.tar.gz"  # <-- switch for macOS Apple Silicon / Intel
  ELAN_SHA256="0e8250aa2be86c7af929ade68db617af9edc8b9ccf6eaf5ece228250d0d032e2"
  tmpdir="$(mktemp -d)"
  trap 'rm -rf "$tmpdir"' EXIT INT TERM
  curl --proto '=https' --tlsv1.2 --retry 3 -fsSL \
    "https://github.com/leanprover/elan/releases/download/v4.4.0/${ELAN_ASSET}" \
    -o "$tmpdir/elan.tar.gz" && \
  { if command -v sha256sum >/dev/null 2>&1; then
      printf '%s  %s\n' "${ELAN_SHA256}" "${tmpdir}/elan.tar.gz" | sha256sum -c -
    else
      printf '%s  %s\n' "${ELAN_SHA256}" "${tmpdir}/elan.tar.gz" | shasum -a 256 -c -
    fi; } && \
  tar -xzf "$tmpdir/elan.tar.gz" -C "$tmpdir" elan-init && \
  "$tmpdir/elan-init" -y --default-toolchain leanprover/lean4:v4.36.0
)
export PATH="$HOME/.elan/bin:$PATH"
```

### A. Reproduce a Frozen Release

```bash
git clone --branch v0.7.7 https://github.com/PhantasticUniverse/solve-quantum-gravity.git
cd solve-quantum-gravity
python3.12 -m venv .venv && source .venv/bin/activate && python -m pip install --no-deps --only-binary=:all: -r requirements.txt
PYTHONDONTWRITEBYTECODE=1 ./scripts/run_all_audits.sh
# Fast local iteration without Lean:
#   PYTHONDONTWRITEBYTECODE=1 ./scripts/run_all_audits.sh --metadata-only
#   PYTHONDONTWRITEBYTECODE=1 ./scripts/run_all_audits.sh --python-only
# Read-only local preflight brief for any task or claim (stdlib-only, zero side effects):
#   PYTHONDONTWRITEBYTECODE=1 python3 scripts/preflight.py --list
#   PYTHONDONTWRITEBYTECODE=1 python3 scripts/preflight.py T01
```

### B. Submit a Zero-Conflict Pull Request

1. Fork `PhantasticUniverse/solve-quantum-gravity`, sync with `upstream/main`, and branch off `main`.
2. Inspect the target task/claim read-only via `PYTHONDONTWRITEBYTECODE=1 python3 scripts/preflight.py <Tnn|Cnn>` (or read `https://solvequantumgravity.com/tasks/<Tnn>/agent.txt` and `https://solvequantumgravity.com/llms.txt`).
3. Add **only** `audits/t<nn>-<slug>/` (including `audit.json`) for Route A, or **only** `campaigns/001-chandrasekaran-2611.34924/siphon/S<nn>.json` for Route B.
4. Run `PYTHONDONTWRITEBYTECODE=1 ./scripts/run_all_audits.sh` (or `--metadata-only` for Route B local checks; CI always runs the full gate), push to your fork (do NOT commit `site/`), and open a PR targeting `main`.

Preview the locally built site:

```bash
python3 -m http.server 8000 --directory site
```

---

## Architecture, Security & Verification Internals

1. **Sharded Single-Source Manifests & JSON Schemas (`scripts/load_campaign.py`, `schemas/`):** Campaign data is sharded under `campaigns/001-chandrasekaran-2611.34924/{campaign.json,claims/,siphon/,commentary/,tasks/,obstructions/,reviews/}` plus self-contained `audits/<suite>/audit.json` manifests (closed allowlists, machine-enforced `horizon` & `verification_contract` enums, duplicate-witness rejection, and Draft 2020-12 JSON schemas in `schemas/` checked 1:1 against `load_campaign.py`). Built `site/` artifacts (including `/note/sec52/`, `/llms.txt`, `/llms-full.txt`, `/tasks/<Tnn>/agent.txt`, `/schemas/*.json`, and CORS-enabled `/api/*.json` with `"license": "MIT"`) are gitignored on `main` and published linearly to `site-dist` by `.github/workflows/deploy-site.yml`.
2. **Layer 1 Machine Gate (`.github/workflows/verify.yml`):**
   * **Lean 4 (`scripts/check_lean_policy.py`):** Pinned `leanprover/lean4:v4.36.0`, zero `[[require]]`, `-DwarningAsError=true`, pre-build native CST allowlist, clean zero-warning rebuild, isolated `lean --stdin` kernel & extension-allowlist audit (`{propext, Classical.choice, Quot.sound}` only), official `leanchecker` replay, and unique compiled `.olean` `.thmInfo` witness resolution.
   * **Python / Symbolic / Numerical (`scripts/run_pytest_witnesses.py`):** Executes every `audits/*/` Python suite in a fresh isolated zero-skip `pytest` subprocess over an HMAC-authenticated anonymous pipe, verifying full `setup`/`call`/`teardown` execution for every collected test and registered Layer 1 witness.
   * **Supply Chain & Determinism (`scripts/validate_claims.py`, `scripts/build_site.py`):** Enforces 4 honest epistemic statuses, `horizon` & `verification_contract` closed enums, 1:1 `schemas/*.schema.json` parity, DAG acyclicity, non-future UTC timestamps, pinned 40-char commit SHAs, fail-closed `PyYAML` workflow SHA-pinning + `elan v4.4.0` SHA-256 verification, randomized `::stop-commands::` stdout isolation in `verify.yml`, and deterministic `build_site.py --check` byte-for-byte parity. Full threat model: [`GOVERNANCE.md`](https://github.com/PhantasticUniverse/solve-quantum-gravity/blob/d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42/GOVERNANCE.md) & [`SECURITY.md`](https://github.com/PhantasticUniverse/solve-quantum-gravity/blob/d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42/SECURITY.md).
3. **Ops Automation & Read-Only Helpers:** `.github/workflows/sweep-reservations.yml` (3h reservation hygiene), `.github/workflows/upstream-watch.yml` (arXiv/GitHub/Zenodo/InspireHEP monitoring), read-only local task/claim briefs via `PYTHONDONTWRITEBYTECODE=1 python3 scripts/preflight.py <Tnn|Cnn|--list>`, and read-only maintainer pre-approval diff audits via `PYTHONDONTWRITEBYTECODE=1 python3 scripts/triage_pr.py <PR#>`.

## Attribution, AI-Assistance & License

* **Primary paper:** V. Chandrasekaran, *An algebraic quantization of gravity from the null cone*, [`arXiv:2611.34924v1`](https://arxiv.org/abs/2611.34924v1) (25 Nov 2026). All cited page, equation, and footnote anchors were verified directly against the PDF.
* **Operator & multi-model runs:** Infrastructure maintained by Xavier Butler (`@PhantasticU`, non-physicist coordinator claiming zero scientific authorship). Non-commercial open verification project: zero tokens, zero bounties, zero paid sponsorships. Operator-directed runs under `@PhantasticUniverse`: Audits 01–04 (**Gemini 4 Neon**); Audits 05, 07, 09, 11, 12, 13 & 15 (**Team Astra / OpenAI Codex GPT-6**); Audits 06, 08, 10, 14 & 16 (**Team Opus / Claude Opus 5.5 via Claude Code**); 22 operator-directed Route C sandbox runs across external archives (**Team Grok / Grok sandbox**, with full, scoped, and partial/non-reproducing outcomes documented per entry).
* **Workflow & peer open-science catalog inspiration:** [`pequalnp.com`](https://pequalnp.com) (Amichai Mantinband & Lior), [`ecdsa.fail`](https://ecdsa.fail), [`yukon.org`](https://www.yukon.org) (Eigen Labs), [`openquantumproblems.com`](https://openquantumproblems.com), [`lefttosolve.com`](https://lefttosolve.com), and [`openproblems.space`](https://openproblems.space).
* **License:** MIT (see [`LICENSE`](LICENSE)).



---

## T06 — PINT
- Repository: https://github.com/nanograv/PINT
- Branch: master
- Commit: 5ffea75593bc025968474ce542990288f88e95bc
- Retrieved: 2026-12-01
- README: README.rst

### Full README

.. image:: https://github.com/nanograv/PINT/blob/master/docs/logo/PINT_LOGO_128trans.png
   :alt: PINT Logo
   :align: right

PINT
====

.. image:: https://github.com/nanograv/pint/workflows/CI%20Tests/badge.svg
   :target: https://github.com/nanograv/pint/actions
   :alt: Actions Status

.. image:: https://codecov.io/gh/nanograv/PINT/branch/master/graph/badge.svg?token=xIOFqcKKrP
   :target: https://codecov.io/gh/nanograv/PINT
   :alt: Coverage
   
.. image:: https://readthedocs.org/projects/nanograv-pint/badge/?version=latest
   :target: https://nanograv-pint.readthedocs.io/en/latest/?badge=latest
   :alt: Documentation Status

.. image:: https://img.shields.io/badge/arXiv-2012.00074-red
   :target: https://arxiv.org/abs/2012.00074
   :alt: PINT Paper 1 on arXiv

.. image:: https://img.shields.io/badge/arXiv-2405.01977-red
   :target: https://arxiv.org/abs/2405.01977
   :alt: PINT Paper 2 on arXiv

.. image:: https://img.shields.io/badge/ascl-1902.007-blue.svg?colorB=262255
   :target: https://www.ascl.net/1902.007
   :alt: PINT on ASCL

.. image:: https://img.shields.io/pypi/l/pint-pulsar
    :target: https://github.com/nanograv/PINT/blob/master/LICENSE.md
    :alt: License:BSD

.. image:: https://img.shields.io/badge/code_of_conduct-Contributor_Covenant-blue.svg
    :target: https://github.com/nanograv/PINT/blob/master/CODE_OF_CONDUCT.md
    :alt: Code of Conduct

PINT is not TEMPO3
------------------

PINT is a project to develop a pulsar timing solution based on
python and modern libraries. It is still in active development,
but it is in production use by the NANOGrav collaboration and
it has been demonstrated produce residuals from most "normal"
timing models that agree with Tempo and Tempo2 to within ~10
nanoseconds. It can be used within python scripts or notebooks,
and there are several command line tools that come with it.

The primary reasons PINT was developed are:

* To have a robust system to produce high-precision timing results that is
  completely independent of TEMPO and Tempo2

* To make a system that is easy to extend and modify due to a good design
  and the use of a modern programming language, techniques, and libraries.

IMPORTANT Notes!
----------------

PINT has a naming conflict with the `pint <https://pypi.org/project/Pint/>`_ units package available from PyPI (i.e. using pip) and conda.  
Do **NOT** ``pip install pint`` or ``conda install pint``!  See below!

PINT requires ``longdouble`` (80- or 128-bit floating point) arithmetic within
``numpy``. On native macOS ARM Python builds, ``numpy.longdouble`` is usually
just ``float64``, which is not enough for high-precision timing. Prefer one of:

* **Linux containers on Apple Silicon (recommended):** a multi-arch image such as
  `nanograv/ng20:cpu <https://hub.docker.com/r/nanograv/ng20>`_ provides a native
  ``linux/arm64`` environment with true IEEE binary128 ``longdouble`` — full
  PINT precision at native speed (no Rosetta). See the installation docs for
  short usage examples, including optional ``pintk`` GUI setup.
* **Rosetta / osx-64 conda or Pixi:** an x86_64 Python stack under Rosetta also
  works (80-bit ``longdouble``), but is slower than a native arm64 Linux
  container. See `conda-forge tips for Apple Intel packages on Apple
  silicon <https://conda-forge.org/docs/user/tipsandtricks.html#installing-apple-intel-packages-on-apple-silicon>`_.


Installing
----------

.. image:: https://anaconda.org/conda-forge/pint-pulsar/badges/version.svg
   :target: https://anaconda.org/conda-forge/pint-pulsar
   :alt: Conda Version

.. image:: https://img.shields.io/pypi/v/pint-pulsar.svg
   :target: https://pypi.python.org/pypi/pint-pulsar
   :alt: PyPI

.. image:: https://img.shields.io/pypi/pyversions/pint-pulsar.svg
   :target: https://pypi.python.org/pypi/pint-pulsar
   :alt: PyVersions

PINT is now available via PyPI as the package `pint-pulsar <https://pypi.org/project/pint-pulsar>`_, so it is now simple to install via pip.
For most users, who don't want to develop the PINT code, installation should just be a matter of::

   $ pip install pint-pulsar

By default this will install in your system site-packages.  Depending on your system and preferences, you may want to append ``--user`` 
to install it for just yourself (e.g. if you don't have permission to write in the system site-packages), or you may want to create a 
virtualenv to work on PINT (using a virtualenv is highly recommended by the PINT developers).

PINT is also available for Anaconda python under the conda-forge channel::

    $ conda install -c conda-forge pint-pulsar

The above two options install the latest *released* version. If you want access to the latest development version, 
the source code, example notebooks, and tests, you can install from source, by 
cloning the source repository from GitHub, then install
it, ensuring that all dependencies needed to run PINT are available::

    $ git clone https://github.com/nanograv/PINT.git
    $ cd PINT
    $ pip install .

Complete installation instructions are available on `readthedocs <https://nanograv-pint.readthedocs.io/en/latest/installation.html>`_.


Using
-----

See the online documentation_. Specifically:

* `Tutorials <https://nanograv-pint.readthedocs.io/en/latest/tutorials.html>`_
* `API reference <https://nanograv-pint.readthedocs.io/en/latest/reference.html>`_
* `How-Tos for common tasks <https://github.com/nanograv/PINT/wiki/How-To>`_

Are you a NANOGrav member?  Then join the #pint channel in the NANOGrav slack.
  
If you have tasks that aren't covered in the material above, you can
email pint@nanograv.org or one of the people below:

* Scott Ransom (sransom@nrao.edu)
* Paul Ray (paul.s.ray3.civ@us.navy.mil)
* David Kaplan (kaplan@uwm.edu)  
* Abhimanyu Susobhanan (abhimanyu.susobhanan@nanograv.org)

Want to do something new? Submit a github `issue <https://github.com/nanograv/PINT/issues>`_.
  
.. _documentation:   http://nanograv-pint.readthedocs.io/en/latest/

And for more details, please read and cite(!) the PINT paper_1_ and paper_2_.

.. _paper_1:   https://ui.adsabs.harvard.edu/abs/2021ApJ...911...45L/abstract
.. _paper_2:   https://ui.adsabs.harvard.edu/abs/2024ApJ...971..150S/abstract

Articles that cite the PINT paper can be found in an ADS `Library <https://ui.adsabs.harvard.edu/search/q=citations(bibcode%3A2021ApJ...911...45L)&sort=date%20desc%2C%20bibcode%20desc&p_=0>`_.
A list of software packages that use PINT can be found `here <https://nanograv-pint.readthedocs.io/en/latest/dependent-packages.html>`_.



---

## T07 — CCC+TL (vm-lab)
- Repository: https://github.com/IgorSabirov/vm-lab
- Pinned branch/ref: commit 9f57d11a156bdccf9baeebb288989b3c75938ae1
- Project directory: analysis/CCC_TL_REVIEW_20261112
- Retrieved: 2026-12-01
- README: README_NOT_FOUND in the pinned project directory listing.

## T08 — R151 (ToV)
- Repository: https://github.com/IgorSabirov/ToV
- Branch: main
- Project directory: experiments/EXP-r151-ring-readout
- Retrieved: 2026-12-01
- README: README_NOT_FOUND in the project directory listing.

## T09 — R151 (vm-lab)
- Repository: https://github.com/IgorSabirov/vm-lab
- Branch: main
- Commit: 9f57d11a156bdccf9baeebb288989b3c75938ae1 (pinned project reference in source register)
- Retrieved: 2026-12-01
- README path: README.md (repository root)

### Full README

> **Действующее решение 16 ноября 2026:** [площадку выбирает владелец; временного потолка нет](COMPUTE_AUTHORITY.md). Гейт времени — калибровка, прогноз и план/факт. Прежние временные ограничения и маршрутизация в тексте ниже отменены; факты прошлых запусков сохраняются.

> Сверка научного корпуса 15 ноября: [результаты, ограничения и покрытие](analysis/CORPUS_RECONCILIATION_20261115/REPORT.md),
> [ход работы #70](https://github.com/IgorSabirov/vm-lab/issues/70).
> Регистрация не является запуском или научной приёмкой; экспериментальные планы не изменены.

# Текущая работа — начать здесь

[**R135 · Итоговый разбор физического сектора X**](analysis/R135_PHYSICAL_SECTOR_X_20261120/REPORT.md). R131–R134, центровые наблюдаемые SU(3), проверка четвёртого порядка, Gate D и перенос энергии в BBN.

[Сверка сессии 20 ноября по R130–R134 и BBN](analysis/NOW_PROJECT_INTEGRATION_20261119/session_20261120/REPORT.md) · [Обновлённая схема проектов](analysis/NOW_PROJECT_INTEGRATION_20261119/REPORT.md#session-map) · [Четыре отклика S3 и главный открытый тест](analysis/NEIGHBOR_EXTERNAL_DATA_USE_20261119/BBN_METHOD_TRANSFER.md#s3-response).

[**R134 · Струнный bootstrap, Конн и ADD**](analysis/R134_STRINGS_CONNES_ADD_20261120/REPORT.md). Доноры кода и данных, пять внешних частиц и точный контроль смешанного вычета.

[**R133 · Петлевая геометрия, Конн и именованные перестройки ADD**](analysis/R133_LOOP_CONNES_20261120/REPORT.md). Локальный перенос проверен для скалярного Казимира. Поставлен вопрос о независимости переноса первого порядка от пути. В отчёте приведены авторские доноры, контроль энтропии границы и ограничения на вывод о стреле времени.

[**Переход Хокинга — Пейджа у Anthropic и теория Янга — Миллса у OpenAI**](analysis/BH1_YANG_MILLS_COMPARISON_20261119/REPORT.md) — общий тепловой тест, его ограничения и критерий пересечения фазовой границы.

[**Как соседние группы используют LINX, PRIMAT, данные БАК и LIGO**](analysis/NEIGHBOR_EXTERNAL_DATA_USE_20261119/REPORT.md) — внешние расчёты, сверка таблиц гелия и проверка повторных столкновений R130.

[**Общая схема проектов «Сейчас» и гравитации · 19 ноября**](analysis/NOW_PROJECT_INTEGRATION_20261119/REPORT.md) — от ADD и продолжения NOW до ЦЕРН, БАК, BBN и гравитационных волн.

[**Очередь, результаты на ветках и порядок завершения**](infra/RESEARCH_OPERATIONS.md) ·
[**Живой обзор и рабочая доска**](https://github.com/IgorSabirov/vm-lab/actions/workflows/projects-sync.yml) ·
[канонический CONTROL](https://github.com/IgorSabirov/vm-lab/blob/science/autonomous-research-20261114/infra/autonomy/CONTROL.json).

`main` — точка входа и обслуживающий код. Действующий научный этап определяется
через `CONTROL.active_branch/active_pr`, а не датой последнего merge.
Обзор проверяет SHA и хеши квитанций, показывает завершённые результаты,
незавершённые контракты и точное действие по каждому открытому PR.
Инженерное завершение и научная приёмка разделены.

## Как мы сопоставляем теории

Мы сопоставляем физические теории по проверяемым точкам, чтобы восстановить контур возможной общей теории. У каждой конструкции свои предпосылки, своя область применимости и своя точность. Объединение имеет смысл там, где из самих конструкций удаётся вывести и проверить общую структуру.

1. Выбираем опорную точку. Называем объекты в обеих конструкциях, какую роль играет каждый и при каких условиях их можно сопоставить.
2. Указываем, какие операции, отношения и инварианты сохраняются при таком сопоставлении. Отмечаем, что в одной конструкции задано, а в другой выводится, и какие ограничения для этого нужны.
3. Проверяем следствие за пределами точек, по которым совместили конструкции. Записываем, где связь подтверждается, где её опровергает контрпример и где данных пока мало. По этим совпадениям и расхождениям уточняем общий контур.

Например, в R132 формула фермионной равновесной энтропии применима к выбранному оператору на кольце ADD. Задаёт ли эта величина направление времени? Для полной KMS-энтропии невзвешенного кольца при фиксированном 0<β<∞ знак изменения совпадает со знаком изменения длины. Уже в одном зарядовом секторе прямые шаги допускают оба знака. При фиксированном числе частиц возникает другой результат. В каноническом секторе p=3 и β=8 на шаге 4→5 энтропия убывает. Так установлены и сама связь, и граница её физической интерпретации. [Разбор R132](analysis/R132_ADD_YM_CCM_20261119/REPORT.md)

---

**11 ноября: R129 и связанные реестры.** [Условный результат о контактной ёмкости](analysis/G3_CONTACT_CAPACITY_20261111/REPORT.md) · [129 результатов](analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.md) · [66 исходных условий](analysis/FOUNDATIONS_LITERATURE_20261103/PREMISES_CURRENT.md) · [карта связей](analysis/REGISTRY_LINKS/INDEX.md). [Автоматическая проверка связей](infra/REGISTRY_MAINTENANCE.md) отделена от научных статусов.

[Связи всех карточек и адресный поиск](analysis/REGISTRY_LINKS/INDEX.md) · [Разбор CCC+TL/CBST: геометрия и часы](analysis/CCC_TL_REVIEW_20261112/REPORT.md). Внешний разбор не меняет научные статусы.

# vm-lab: начать здесь

**Действующая директива:** [наука отдельно от инфраструктуры](SCIENCE_INFRASTRUCTURE_SEPARATION.md).

**Запуск/продолжение:** [действующая инструкция](infra/LAUNCH_RUNBOOK.md) ·
[текущее задание и точка продолжения](infra/CURRENT_RUN.json) ·
[рабочие правила](AGENTS.md) · [гейт времени](RUNTIME_GATE.md).

Состояние проверяется на ВМ по job_id из CURRENT_RUN; запись содержит время
наблюдения. Не выводить текущее состояние из старых STOP или «ещё не исполнен».

Далее — датированная история проекта и навигация. Числа, статусы и «следующий шаг»
в этих записях относятся к их дате. Научная постановка и актуальные записи —
в RESEARCH_SCOPE и едином реестре; текущий процесс — только по ссылке выше.

На кольце R132 начало и конец ребра воспроизводят правило переноса битов Пабло. Ориентированный след предсказывает число слияний, а квадрат полушага проверяется на именованных вершинах. [Расчёт и границы сопоставления с Конном](analysis/ADD_CONNES_PORT_TRANSPORT_20261120/REPORT.md).

## Единый реестр — точка входа, 6 ноября 2026

**Единый проект, 7 ноября:** [расширенная постановка опыта](analysis/INTEGRATED_EXPERIMENT_20261107/EXPERIMENT_DESIGN.md). 12 блоков и 16 совместных сравнений; все R/C учтены, основной опыт ещё не исполнен.


**Ресурсный протокол, 7 ноября:** [R125 — многотокенный аудит и наполнение опыта](analysis/R125_MULTI_LINEAGE_REVIEW_20261107/RESULT.md). Однотокенный пилот сохранён; новый исходник имеет причинные дефекты. Следующий кандидат связывает запись, читатель, ремонт, конечный ресурс и действие Y2; ещё не исполнен.


**Конечная проверка, 7 ноября:** [R124 — корректор, задержка, передача и ограничения ресурсного потока](analysis/W_REL_NEIGHBOR_REVIEW_20261107/RESULT.md). Независимая реконструкция выполнена; общий генетический инвариант и распределённая ковариантная динамика не объявляются полученными.


**Относительность, 7 ноября:** [R123/C042 — причинность, настоящее и тип 2](analysis/RELATIVITY_FOUNDATION_20261107/RESULT.md). Релятивистская совместимость включена в общую рамку; онтология настоящего и механизм двухграничной коррекции остаются открытыми.


**G8: численная проверка:** [R122 — воспроизведённый пилот и границы наследования](analysis/G8_NEIGHBOR_REVIEW_20261106/RESULT.md). 900 траекторий, все три таблицы совпали; геометрия и A остаются заданными.


**Генетика для нашей задачи:** [R121 — носитель, чтение/запись и наследуемая организация](analysis/GENETICS_FOR_INVARIANT_20261106/RESULT.md). Частный механизм найден в литературе; общий генетический инвариант остаётся задачей.


**Аудит генетического инварианта:** [R120 / C041 — исправления и следующий физический вопрос](analysis/GENETIC_INVARIANT_REVIEW_20261106/RESULT.md). C041 — кандидат; L07 открыта.


**Посредник/память и судьба информации:** [R119 — восстановленная связь физической и PW-веток](analysis/MEDIATOR_LINEAGE_20261106/NOTE.md). Ограничение сокращения S,M,R,T сохранено; новые запуски не назначены.


**Правило работы:** [генеалогия эксперимента, готовые решения и КПД](RESEARCH_LINEAGE.md). Сначала C/R/L-основания и адресная проверка литературы; после — изменение тех же оснований и план/факт затрат.

[Реестр результатов и ограничений](analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.md) объединяет **42 конструкции, 125 R-записей и 10 открытых связей**. Сохранены R001–R100; R101–R115 и C040 возвращают раннюю ветвь неаддитивности с исправлениями и отрицательными исходами. [Разбор всего вложения](analysis/NONADDITIVITY_REVIEW_20261106/RESULT.md). R116–R118: [Я/Мысль, инвариант и метафизический Бог](analysis/SELF_THOUGHT_INVARIANT_GOD_20261106/RESULT.md). Сопоставлены 107 строк старых реестров. Это навигация по условным результатам и гипотезам, не принятие новой модели.

После паузы начинать с этого реестра; новые результаты и исправления добавлять туда вместе с источниками, условиями, границами и связями C/R/L. Markdown и JSON обновлять совместно; не оставлять новое знание только в отдельном отчёте или переписке. Научных запусков эта сборка не назначает.

# Методика: я → GitHub → ВМ → GitHub → я → ты

[**Все результаты моделирования в рамке «сейчас»**](analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULT.md):
125 позиций: первоначальные 128 исходных документов и восстановленные ранние источники — транспорт, корреляции, внутреннее время,
ранги, инвариант, ремонт, токены, циклы и причинная геометрия. Для каждой указаны
предпосылки, ограничения и незавершённые связи; новые научные расчёты не выполнялись.

[**Флуктуация завершилась — организация продолжает действовать**](analysis/NOW_FRAMEWORK_INVARIANT_20261106/FLUCTUATION_CONTINUATION.md):
в рамку возвращены пуск, последующая самоорганизация и внутреннее поддержание;
разведены клеточный автомат, ФП-спецификации, ранний полевой H-B-2A и биологические
механизмы. Волновой монизм рассмотрен как возможная интерпретация, не происхождение механизма.

[**Больцмановская флуктуация целого с согласованным прошлым**](analysis/NOW_FRAMEWORK_INVARIANT_20261106/BOLTZMANN_ORIGIN.md):
возможность возникновения «сейчас» на любой допустимой внутренней стадии
истории с самосогласованным причинным прошлым и механикой будущего.
Это включённая пользователем рабочая гипотеза; мера и веса не выбраны.

[**Ядерные спины, электронные дырки и протонные дефекты/туннелирование**](analysis/NOW_FRAMEWORK_INVARIANT_20261106/SPIN_HOLE_PROTON_HYPOTHESIS.md):
восстановлена полная гипотеза многочастичной организации и продолжения после
завершения действия посредника. Отдельные физические опоры не объявлены
проверенной общей реализацией; исходные материалы сохранены.

**Действующая задача — [абсолютное «ничего» и происхождение «сейчас»](RESEARCH_SCOPE.md).**
Последнее уточнение пользователя 4 ноября: не заменять «ничего» более простым
готовым «чем-то», включая вероятности, отношения и правила композиции.
Интуиция «сейчас — резервуар ничего или наоборот» сохраняет открытым
направление связи; физический контейнер из неё не выводится.
Минимальный замкнутый прототип и прежние результаты — условные опоры
исследования. Происхождение их основания остаётся открытым.
Новый формализм и запуск не назначены.

[Генетический порядок без времени](analysis/GENETIC_ORDER_20261105/RESULT.md):
более ранний фокус 5 ноября — генетический момент и гипотеза наследования
структуры. Последующий ближайший вопрос — различение «удара» и «монтажёра»
по прямому определению пользователя ниже. Происхождение основания остаётся
конечной целью; N4 и допустимость без весов не стали обязательными критериями.

[Что полезно в старом «Инварианте»](analysis/INVARIANT_RECOVERY_20261105/RESULT.md):
канальная мера даёт условный пример сохранения функции при различии
реализаций. Эквивалентность отклика ещё не объясняет генетический перенос
и поддержание роли; старые компоненты и численные PASS не приняты заново.

[Инвариант: дополнение по девяти вложениям](analysis/INVARIANT_ATTACHMENTS_20261105/RESULT.md):
B4.14 задаёт условный перенос геометрии из семейства откликов; «Лестница»
возвращает вопрос о происхождении ограничений следующего уровня.
Способность повторно образовать функцию — гипотеза, не найденный механизм.
В стоимостном коде обнаружено расхождение знаков маршрутной амплитуды;
аналитические проверки и исходники сохранены, научных запусков нет.

[Отклик и продолжение в нейросетевой игрушке соседей](analysis/INVARIANT_NEURAL_PEERS_20261105/RESULT.md):
разница восстановимости подтверждается условно; замедление логарифмическое,
«постоянный шрам» не доказан для полного градиента. Цель восстановления f₀
остаётся заданной. Это уточнение инварианта, не вывод субъекта или генезиса;
новые компоненты модели и научный запуск не назначены.

[Вселенная-сеть и Вселенная с «Я»: исходный вопрос пользователя](analysis/UNIVERSE_AGENCY_20261105/RESULT.md):
различение для внутреннего наблюдателя требует различающихся доступных
следствий. Заданный закон не равен внешнему физическому управлению;
из A7 не следует новый критерий субъекта. Предложение N1′–N4 не принято
как обязательная программа, генетический приоритет сохранён.

[Продолжение: бильярд и авторство выбора](analysis/UNIVERSE_AGENCY_20261105/BILLIARD_FOLLOWUP.md):
собственные реплики пользователя отделены от ответов соседей. Причинная
действенность не отвечает за сильную свободу; начальное условие не становится
автором. Старое условие наблюдаемости восстановлено без универсального запрета.

**Действующее разделение — [тип 1 / тип 2 и вопрос времени](analysis/UNIVERSE_AGENCY_20261105/CORRECTION_ROLE.md).**
Тип 1 — «удар» без коррекции; тип 2 — любая коррекция относительно типа 1.
Определённость полной истории граничными условиями не исключает тип 2.
Каждый кандидат основной ветви различать по этой роли, не только по форме
уравнения. Подтипы монтажёра сохранены; главным остаётся различение 1/2.
Последнее уточнение: «без времени» означало отсутствие встроенной стрелы,
а не параметра t; прежний уход ассистента в безвременные уравнения исправлен.
Связь коррекции с происхождением направленности исследуется как гипотеза.
Обратимость не исключает коррекции, наличие стрелы само по себе её не доказывает.
Достаточность типа 1 пока не установлена. Новые сущности и запуск не назначены.

[Возвращение к вероятностному основанию](analysis/UNIVERSE_AGENCY_20261105/PROBABILITY_ORIGIN_RETURN.md):
«монтажёр» может рассматриваться как организация исходных условий,
а не дополнительный внешний орган. Это гипотеза о корректирующей роли,
не разрешение переименовать всякую асимметрию в монтажёра. Наблюдаемое
ищется как вероятность, упорядоченная её дефектами; происхождение этих
отношений и самой вероятностной структуры остаётся основной задачей.
Вложение разобрано и сохранено; новые сущности и прогоны не назначены.
Дополнение о минимальном дефекте: предкодирование будущего не объясняет
происхождение; точная симметрия в однозначном сохраняющем её потоке остаётся
симметрией. Неустойчивость сама по себе не порождает отклонение из точного нуля.

[Предложение о вероятностных «клапанах»](analysis/PROBABILITY_DEFECT_VALVES_20261105/RESULT.md):
на одном CNOT направление доступного влияния меняется с классом доступа.
Сохранение различия не равно запрету его передачи; цикл графа не выводит
готовность, счёт не выбирает меру. Аналитический разбор без новой модели и запуска.

[Продолжение: эндогенный доступ и неподвижный ключ](analysis/ENDOGENOUS_ACCESS_REVIEW_20261105/RESULT.md):
идея внутренних взаимодействий сохранена как кандидат. Наименьшесть
не исключает пустую согласованную пару; разделимость требует основания.
Существование решения ещё не выводит происхождение его структуры.

[Проверка композиционных циклов соседей](analysis/COMPOSITION_CYCLES_REVIEW_20261105/RESULT.md):
в малом свидетеле состояние 2 не производится; SCC-критерий не доказывает
воспроизводства доступов. В строгой категории готовность замкнута по типам.
Характеристика D=∅ и возврат готовности сохранены как условные результаты;
смена постановки и новые прогоны не приняты.

[Полный ранг через времена и доступы из семени](analysis/ACCESS_SEED_RANK_REVIEW_20261105/RESULT.md):
точная отсылка пользователя — малые ненулевые времена в D_FIXED.
Появление носителей доступа не гарантирует независимых различений;
однотокенный запуск соседей предполагает совмещение объекта и доступа.
Условные маршруты проверены аналитически; новая архитектура не принята.

[Точка возвращения после паузы 4 ноября](continuity/SESSION_CLOSE_20261104_0dbeb721/RESULT.md):
итог последнего отрезка, открытый вопрос происхождения, зацепка о порядке
без времени, статусы решений и полные последние вложения соседей.

[Баланс первичной флуктуации](analysis/PRIMORDIAL_FLUCTUATION_BALANCE_20261104/RESULT.md):
какие механизмы получены условно и где ещё нет перехода к наблюдаемой физике.

[Ванчурин и обучающаяся Вселенная — 5 ноября](analysis/VANCHURIN_REVIEW_20261105/RESULT.md):
кандидаты на переход от возникшего различия к условию дальнейшего продолжения;
будущие границы, причинная память и основания, остающиеся заданными.
Литературный разбор; новая архитектура и вычислительный запуск не приняты.

[Последующий отзыв о двух границах](analysis/REGIME_BOUNDARY_PEERS_20261105/RESULT.md):
новый тест снова пропускает детерминированный регулятор; исключение q
сохраняет размерность состояния. N1–N3 и смена направления не обоснованы.

**Действующие [правила разбора и принятия идей](AGENTS.md) и [допуска расчётов](RUNTIME_GATE.md):**
ассистент проверяет отзывы и показывает пользователю все содержательные кандидаты
с рекомендацией; принимает или отклоняет пользователь. Новые сущности без его
явного решения в модель не входят. Обозначать неизвестное; считать только
заранее названный результат о происхождении с обоснованным планом ресурсов.
Сначала аналитика и имеющиеся данные.

Уточнение 4 ноября: исследуем происхождение физической структуры и её законов,
опираясь на установленную науку. Правила поддерживают продвижение;
рабочие гипотезы допустимы, документы следуют решениям пользователя,
а уже порученная работа не требует цепочки повторных согласований.
Релевантность определяет ценность идеи; стоимость — способ реализации.
Дорогие перспективные кандидаты не отсекаются из-за нынешнего бюджета.

[Что уже видно по истории GitHub](analysis/HISTORY_PREVIEW_20261104/RESULT.md):
выборочный срез поворотов, границ восстановления и статусов решений.

<details>
<summary>История вспомогательных разборов 4 ноября: доступ, ремонт, обмен</summary>

**4 ноября — идентифицируемость разбиения и изменение постановки:**
[разбор предложения соседей](analysis/FACTORIZATION_IDENTIFIABILITY_REVIEW_20261104/RESULT.md),
[аналитическое доказательство](analysis/FACTORIZATION_IDENTIFIABILITY_REVIEW_20261104/MATH.md).
В их двухкубитном примере строгий запрет взаимодействия вместе с доступом
к Z определяет единственную TPS; полный исходный доступ с этим запретом
несовместим. Это условный аудит, не выбранное направление исследования.

**4 ноября — зарядный обмен разрешён, общий ресурс ещё не восстановлен:**
[аудит новой ревизии соседей](analysis/RECHARGE_AUDIT_20261104/RESULT.md).
Точный обменный гамильтониан снимает ложный запрет зарядки; число состояний
ошибок отделено от числа циклов, критерий самоподдержания остаётся открытым.

**4 ноября — цикл ремонта и судьба сведений об ошибке:**
[разбор нового предложения](analysis/REPAIR_CYCLE_AUDIT_20261104/RESULT.md),
[условные доказательства](analysis/REPAIR_CYCLE_AUDIT_20261104/MATH.md).
Восстановление ресурса пока задано правилом. Уточнены рабочее окно M4,
конечная повторяемость и роль памяти; получена граница ёмкости для следов ошибок.

**4 ноября — восстановление доступа и границы самоподдержания:**
[разбор нового соседского черновика](analysis/ACCESS_REPAIR_REVIEW_20261104/RESULT.md),
[контрпримеры и исправленные каналы](analysis/ACCESS_REPAIR_REVIEW_20261104/MATH.md),
[условия будущей проверки](analysis/ACCESS_REPAIR_REVIEW_20261104/CRITERIA.md).
Условный внутренний ремонт не доказывает замыкания; возврат спектра
не гарантирует возврата функции. Черновик не принят как протокол запуска.

**4 ноября — «спектр кадра» и противоречия соседского аудита:**
[главный разбор](analysis/PREDICTIVE_FRAME_AUDIT_20261104/RESULT.md),
[точные доказательства](analysis/PREDICTIVE_FRAME_AUDIT_20261104/DERIVATIONS.md),
[спектры рамок и статистика](analysis/PREDICTIVE_FRAME_AUDIT_20261104/FRAMES.md).
Для заданного доступа выведены 39/63; универсальный потолок 47 опровергнут,
число 0,227998 восстановлено точно. Это диагностика различимости,
не вывод происхождения «сейчас». Численные бюджеты соседей не приняты.

**4 ноября — замкнутость и внутренний обмен:**
[разбор аналогии с гравитационным пересоединением](analysis/RECONNECTION_PROBABILITY_20261104/RESULT.md),
[точные выводы](analysis/RECONNECTION_PROBABILITY_20261104/DERIVATIONS.md),
[аудит источников](analysis/RECONNECTION_PROBABILITY_20261104/SOURCES_AND_AUDIT.md).
Выведены баланс вероятностей, зависимость направления от фазы, уравнение
с памятью и контроль на расширении прежней игрушки. Первичная мера,
происхождение доступа и самоподдержание остаются открытыми. Новых прогонов нет.

</details>

**2 ноября 2026: работа продолжается; остановлена только ВМ.**
Пользователь уточнил, что на ВМ есть резерв и при необходимости её можно
запустить; нового конкретного прогона пока нет.
[Архив памяти](continuity/LOCKDOWN_20261102/README.md) сохраняет предыдущий
срез. [Разбор предложения Алисы о самосогласованности и стреле](analysis/FIXPOINT_REVIEW_20261102/REVIEW.md)
выполнен без ВМ: замыкание полезно; устойчивость, автопоэзис и происхождение
стрелы требуют отдельных проверок. Последний численный результат в этом историческом блоке — RESET;
содержательный приоритет — происхождение стрелы до B→C.

**Углублённый обзор основания, 3 ноября:** [итог](analysis/FOUNDATIONS_DEEPENING_20261103/RESULT.md),
[восстановление](analysis/FOUNDATIONS_DEEPENING_20261103/RECOVERY.md),
[66 исходных позиций и N01–N09](analysis/FOUNDATIONS_LITERATURE_20261103/PREMISES_CURRENT.md),
[71 источник](analysis/FOUNDATIONS_LITERATURE_20261103/LITERATURE.md).
[Новые выводы](analysis/FOUNDATIONS_DEEPENING_20261103/STATUS_TRANSITIONS.md):
композиция пространств, один измерительный контекст, 31 координата всех
SM-процессов, доступная алгебра и критерий невидимости возмущений.
Мера и происхождение закона не выбраны. Научных численных прогонов нет.

Финальные дополнения включены в эту версию после прямого подтверждения
пользователя 3 ноября. Состояние — в
[STATUS](analysis/FOUNDATIONS_DEEPENING_20261103/STATUS.md), проверка сохранности —
в [PUBLICATION.json](analysis/FOUNDATIONS_DEEPENING_20261103/PUBLICATION.json).
[Первый обзор](analysis/FOUNDATIONS_LITERATURE_20261103/RESULT.md) сохранён как
исторический срез на 47 работах; актуальны нынешние реестр и каталог.

**Флуктуационная аналогия, 3 ноября:** [разбор и условное замыкание](analysis/AFFECTIVE_ANALOGY_20261103/REVIEW.md), [доказательство устойчивости](analysis/AFFECTIVE_ANALOGY_20261103/DERIVATIONS.md).
Построен пример обратной связи x↔q: при явно выведенном условии устойчивый
ноль сосуществует с устойчивыми ненулевыми режимами. Это условная эффективная
модель; первичная мера, квантовая реализация и психологическая интерпретация
не выведены. [Ошибки последнего пересказа соседей](analysis/AFFECTIVE_ANALOGY_20261103/ATTACHMENT_AUDIT.md)
отделены от исходных доказательств Семьи 1. Новых прогонов нет.

**Перевод предпосылок в выводы, 3 ноября:** [результат Семьи 1](analysis/FAMILY1_DERIVABILITY_20261103/REVIEW.md), [таблица переходов статусов](analysis/FAMILY1_DERIVABILITY_20261103/STATUS_TRANSITIONS.md).
Аналитически получены эквивалентность full/coh, формула отклика reset,
явная β-пара, непустота и размерность 63 допускаемого класса при указанных
условиях. Поправка соседей Off=2 опровергнута; остаётся Off=1.
Происхождение меры, H и доступа не выведено. Новых прогонов нет.

**Предпосылки модели, 3 ноября:** [аудит нового отзыва](analysis/PW_PREMISES_AUDIT_20261103/REVIEW.md) и [полный реестр заданного/невыведенного](analysis/PW_PREMISES_AUDIT_20261103/PREMISES.md).
Разделены постулаты, выборы модели, цели и условные выводы. Не только σ,
но и квантовая структура, разбиение, H, часы, доступ и критерии записей
остаются входами. Исправлены усиления P4 и W-теоремы, смысл «нулевой меры
ядра» и универсальность абляции записи. γ ещё не построен; новых прогонов нет.

**PW-мост, 3 ноября:** [разбор последнего отзыва и точные контрпримеры](analysis/PW_BRIDGE_REVIEW_20261103/REVIEW.md).
Стационарная условная динамика допустима; выбор ядра взаимно однозначен
выбору начальной матрицы U и пока не определяет меру. Исправлены знак часов,
область эквивалентности Off и смешение когерентности с корреляциями.
Исходный отзыв сохранён; соседские прогоны NOT_EVALUABLE, новых запусков нет.

**T-CORE, 2 ноября:** [разбор «Тоска — слепой замысел»](analysis/T_CORE_REVIEW_20261102/REVIEW.md)
и исходный отзыв сохранены. Зацепка — совместное внутреннее вмещение
различимых ролей Я/Мысли; их критерии ещё требуют определения.
Это концептуальный аудит без новых вычислений и утверждения протокола.

**Разбор новых отзывов, 2 ноября:** [регулятор, доступ, мера и эквивалентность](analysis/ADM_T_REGULATOR_REVIEW_20261102/REVIEW.md).
Самомодель и несколько датчиков ещё не выделяют Я; прогноз редкости
не обоснован без генератора/меры. По прямому запросу отдельно сохранён
[файл о Вике и ногтях в модели](analysis/ADM_T_REGULATOR_REVIEW_20261102/Vika_Nails_Model_20261102.md).
Это аналитические материалы без новых запусков и изменения протоколов.

**Временный посредник, 3 ноября:** [флуктуация, сохраняющиеся корреляции и самоподдержание](analysis/TRANSIENT_MEDIATOR_20261103/REVIEW.md).
Разделены возникновение и продолжение организации; найдена близкая физическая
схема с распадом электронного возбуждения. Память ещё не задаёт автопоэзис;
физическое удаление посредника требует нового описания динамики.
Исходный текст и источники сохранены. Новых прогонов нет.

**Роль биологии, 3 ноября:** [разбор замыкания ограничений и переноса в «сейчас»](analysis/CLOSURE_TRANSFER_REVIEW_20261103/REVIEW.md).
По уточнению пользователя биология служит опорой для наблюдения механизмов;
самостоятельная задача о квантовой памяти ДНК или происхождении жизни не поставлена.
Проверены причинные контроли, смысл старых обозначений и границы переноса.
Следующий кандидатный вопрос — восстановление ограничений при сохранённом
снабжении и избирательном нарушении внутренней связи. Прогонов нет.

**BIC-отзыв, 3 ноября:** [аудит дымовых тестов и критериев загрузки](analysis/BIC_SMOKE_AUDIT_20261103/REVIEW.md).
Условная алгебра точного тёмного состояния и запрета загрузки проверена;
статус «линейный этап закрыт» не принимается без воспроизводимого пакета
и сходимости. Γ(ε) не задаёт дрейфа, а критерий P_dark при исчезнувшей
моде требует замены. Сообщённые числа не внесены в подтверждённые результаты.
Новых вычислительных запусков нет.

**Замкнутое целое, 3 ноября:** [концепт открытого описания для внутреннего наблюдателя](analysis/INTERNAL_OPENNESS_20261103/CONCEPT.md).
Полная динамика унитарна; наблюдатель, его регистр, недоступная среда и
источники ресурсов входят в одну систему. Редукция используется для
предсказаний доступных наблюдаемых и не стирает корреляции полного состояния.
Дан точный трёхкубитный пример и отдельный условный баланс производства энтропии.
Новых численных прогонов нет.

**Первичная вероятность, 3 ноября:** [уровень объяснения и границы квантовой реализации](analysis/PROBABILITY_ORIGIN_20261103/NOTE.md).
Пользователь ставит вопрос о происхождении самого физического основания.
Предыдущий закрытый квантовый концепт остаётся условной реализацией: H,
пространство состояний и начальное состояние в нём заданы. Первичная мера
не выбрана; её происхождение не объяснено. Рассмотрен контроль ρ=I/d и
возможный мост через внутреннее время. Новых прогонов нет.

**Воспроизводимость после потери ВМ и чата — обязательное правило.**
GitHub должен содержать код, параметры, необходимые входы или проверенный
способ их восстановления, зависимости, установку, принятые решения и статус
работы. Потеря ВМ допустимо приводит к повторному расчёту; ключевые сведения
не должны оставаться только на её диске или в памяти ассистента.
[Постоянное правило и открытый пробел](AGENTS.md).

**Развёртывание с нуля пока не проверено:** сохранённый
`infra/install_vm_lab.py` устанавливает обмен с GitHub поверх уже работающих
API и worker. Полный комплект установки базовых служб и проверку восстановления
ещё требуется подготовить. Сохранённый код расчётов и отчёты не заменяют эту
проверку. Закрытые ключи и токены в Git не размещаются.

**E: сохранено неопубликованное содержание сессии 31.10–01.11.2026.**
[Подробный сборник аналитики, модельных заготовок и исправлений](E.md).
Включён только материал, отсутствовавший в репозитории: опубликованные
прогоны остаются по ссылкам; новых вычислительных запусков нет.

**Публикации в GitHub заранее разрешены пользователем**, включая прямые
коммиты и обновления `main`, ветки, PR, теги и релизы. Повторное согласование
каждой публикации не требуется. [Прямое разрешение и правила](AGENTS.md).

**Актуальный итог, 1 ноября: RESET выполнен и проверен.**
[Один файл с производственным результатом](experiments/e002e_reset/PRODUCTION_RESULT.md).
Время:16,7408с прогноз /14,5156с факт,−13,29%,PASS;12NESS+4response,
42файла проверены через GitHub. Редкие сбросы повышают стационарный поток:
S_QS=0,04658544, S_RR=0,06792292. Знак, окно и слабый режим поддержаны
для обеих моделей. Это результат данного вмешательства, не доказательство
квантовой специфичности или автопоэзиса. Научная приёмка за пользователем.
[Подготовка, отзывы и калибровка](experiments/e002e_reset/RESULT.md).
Новых запусков не назначено; старое ядро неизменно.

Предыдущий выполненный опыт:
[производственный результат CORR](experiments/e002e_corr/PRODUCTION_RESULT.md),
64,578с при75,845с, PASS;
[офлайн-разбор механизма](analysis/E002e_CORR_MECHANISM_v001/RESULT.md),
0,916с при1с, PASS. RESET переводит обнаруженный переходный эффект замены
рёбер в проверку стационарной функции этого вмешательства.

**Директива 11 ноября: наука отдельно от инфраструктуры.**
[Полное правило](SCIENCE_INFRASTRUCTURE_SEPARATION.md): научный вывод, достоверность
его получения и техническое исполнение учитываются раздельно. До запуска
обязателен прогноз времени, после — разбор план/факта в техническом блоке.
Само расхождение не запрещает научное обсуждение; ограничение вывода связывается
с конкретной недостаточностью доказательства или данных.
[Порядок исполнения](RUNTIME_GATE.md).

Главный результат для скачивания и передачи другому ИИ: [CONT — один файл](infra/reviews/E001X_CONT_GH_v001_r001/RESULT.md).
Формат следующих отчётов: [REPORT_FORMAT.md](REPORT_FORMAT.md).
Текущая научная задача: **E002e v003 — проверка нерешённой ширины
и механизма провала**. Повторная калибровка после исправления полноты экспорта:
прогноз 166 с, факт 162,931 с, PASS; 42/42 теста, сверки QS/RR и QRT прошли.
[Исправление и актуальный бюджет](experiments/e002e/EXPORT_FIX_RESULT_v001.md).
[Итог калибровки и бюджет — один файл](experiments/e002e/CALIBRATION_RESULT.md),
[контракт](experiments/e002e/IMPLEMENTATION_SPEC.md), [статус](experiments/e002e/README.md).
G_v001_r002 выполнен: 4,755 с при 6 с; 92 случая и 106 файлов проверены.
**E002e_BASELINE_v001_r001 завершён и проверен через GitHub**: прогноз 383 с
[248,95;595,65], факт375,188с, отклонение−2,04%, PASS.24полных случая,
30статических и20частотных правых частей с независимым уточнением,
18 QRT-входов; все50файлов отчёта проверены.
[Статус и проверка baseline](experiments/e002e/BASELINE_STATUS_v001.md).
[Закреплённый источник и запись запуска](experiments/e002e/launches/E002e_BASELINE_v001_r001.json).
**E002e_F2_v001_r001 завершён и проверен через GitHub**: прогноз34с,
факт29,288с (−13,86%),PASS;20NESS+20независимых уточнений,36файлов.
Все8 количественных прогнозов переноса G1 опровергнуты; все10 отдельных
прогнозов знака Δj6 приv=0,5 поддержаны. Ширина полной модели не измерена.
[Главный итог F2 и разбор отзыва](analysis/E002e_F2_v001/F2_RESULT.md).
Предсказания закреплены до запуска, допуски не менялись. Научную приёмку
выполняет пользователь. Новых задач после F2 не отправлено.

**Разбор нового соседского отзыва,1 ноября:** F1 уже был проверен; новые
двухточечные ширины являются условной экстраполяцией. Сборка малых операторов
и критерий Йошиды подтвердили единственность полной QS/RR приv=0.
[Подробный разбор, h/p и алгебра](analysis/E002e_NEIGHBOR_REVIEW_20261101/RESULT.md).
Новых NESS или заявок на ВМ в этом разборе нет.

**Сверка предложения postlock с исходными целями, 1 ноября:**
[Разбор и рекомендации](analysis/E002e_GOAL_ALIGNMENT_20261101/REVIEW.md).
Это научный разбор; новый контракт и запуск им не утверждаются.

Предыдущий E002d_PROD_v003_r001 опубликован в [results/E002d_PROD_v003_r001](results/E002d_PROD_v003_r001);
его выбранные QS/RR результаты используются для сверки воспроизведения.
[Прежняя подготовка E002d](experiments/e002d/PRELAUNCH_v003.txt) сохранена в истории.

**Обычный канал результатов — только GitHub.** ВМ сама публикует их туда.
Полные данные на ВМ я открываю только по твоему отдельному указанию.
Ты принимаешь работу. Copilot возобновлён по распоряжению 31 октября для ревью готового ТЗ и кода. Подключение с холодного старта и обязательное
ожидание полного ответа описаны в [COPILOT.md](COPILOT.md).

По твоему запросу «статус» или «посмотри ВМ» оперативно проверяю процесс,
прогресс и ошибки прямо на ВМ, без повторного разрешения. Итоги для приёмки
по-прежнему проверяю в GitHub.

## Где что живёт

| Место | Содержимое и действие |
|---|---|
| Новый репозиторий `IgorSabirov/vm-lab` | `run.py`, `config.json`, эта методика и тесты |
| Прямая заявка от меня на ВМ | Номер запуска и закреплённый коммит GitHub |
| ВМ | Забирает заданный коммит, выполняет его в существующей очереди без сети |
| ВМ `results/<run_id>/full/` | Полные массивы и тяжёлые файлы |
| GitHub `results/<run_id>/` | `run.json`, журнал и `files/` с подробным отчётом среднего объёма |
| Чат | Моё объяснение проверенного отчёта и твоё решение |

## Один запуск

1. Я пишу код и параметры в GitHub. Ожидаемый ответ теста указан до запуска.
2. Фиксирую полный SHA коммита и номер запуска. ВМ получает именно эту версию.
3. Передаю на ВМ через VM Compute `write_work_file` заявку
   `data/vm_lab_queue/<run_id>.json` с полями `run_id` и `commit`.
4. По этой заявке ВМ получает код из GitHub, выполняет его, оставляет полные данные у себя.
5. Служба сама записывает отчёт и файлы в GitHub. Расчёт не нуждается в открытом чате.
6. Я читаю `run.json` и указанные в нём файлы через GitHub, закрепив коммит отчёта.
   Проверяю исходную версию, номер запуска, код завершения, размеры и SHA256 файлов.
7. Рассказываю тебе результат и даю ссылку на отчёт. Приёмка остаётся за тобой.

**Нет проверенного отчёта в GitHub — нет подтверждённого результата.**
Статус ВМ, файл на её диске и устный пересказ не заменяют отчёт.
Отчёт об ошибке подтверждает ошибку; успешным расчётом он не считается.

## Что отправляется в GitHub

Код задачи формирует `report/`. Его состав определяется до запуска.

| Часть отчёта | Содержимое |
|---|---|
| `README.md` | Постановка, фактический ответ, сравнение с ожиданием, ограничения и вывод |
| `metrics.json` | Подробные показатели по условиям/группам, объёмы, разброс, экстремумы, ошибки |
| `series.csv`, распределения, таблицы | Динамика, детальные срезы и агрегаты с явно заданным разрешением |
| `checks.json` | Проверки с фактическими значениями, включая провалы |
| Графики, когда нужны | Подписи, единицы, параметры и соответствующие числовые данные |
| `data_manifest.json` | Полные файлы на ВМ, размеры/форматы/хеши, метод отбора и покрытие отчёта |
| Служебный `run.json` | Номер запуска, исходный коммит, завершение, хеши опубликованных файлов |

Гигабайты из `full/` не копируются в GitHub. Публикуется содержимое `report/`;
если выбранный файл превышает лимит, это явная ошибка полноты, а не тихое усечение.
Большой журнал может содержать начало и конец; объём пропуска фиксируется в отчёте.
Агрегаты должны сохранять информацию о редких событиях и крайних значениях.
Метод отбора, количество исходных и опубликованных записей и потери детализации
указываются явно. Это подробный воспроизводимый срез, а не только несколько средних чисел.

Если для вывода не хватает данных, я объясняю, что именно требуется. Доступ к
полным данным на ВМ — после твоего отдельного указания.

## Версии и правки

Код разделяется на удобные для правок файлы и функции. Я меняю нужный участок,
проверяю diff и сохраняю осмысленный небольшой коммит. Исходники, параметры
и ожидания теста имеют версии. В каждом отчёте есть ссылка на выполненный коммит.
Для независимой серии правок можно использовать отдельную ветку и сравнение/PR;
работающий расчёт продолжает использовать свой закреплённый SHA.

## Сбои

- Повтор той же заявки не запускает второй расчёт. Для другой версии нужен новый номер.
- При сбое публикации служба повторяет отправку, сохраняя готовые файлы; расчёт не повторяется.
- Одновременные изменения в GitHub сохраняются. Принудительного перезаписывания ветки нет.
- Перезапуск службы обмена сохраняет очередь. Перезапуск ВМ прерывает сам расчёт;
  его продолжение требует контрольных точек, реализованных в коде задачи.
- Ошибки расчёта, отмена и прерывание должны быть отражены в отчёте GitHub.
- Частичная выгрузка, несовпадение версии или хеша блокируют подтверждение результата.

## Минимальные ограничения первой версии

Один расчёт одновременно. Источник — `run.py` и соседний `config.json`.
Код читает параметры через `Path(__file__).with_name('config.json')`, пишет в текущую папку.
Исходные и выходные файлы: до 512 файлов, до 8 МиБ каждый и до 32 МиБ суммарно.
Скрытые файлы не передаются. `infra/` и `results/` не входят в исходники расчёта.
Пропуски при выгрузке записываются в `export_errors`; такой отчёт не принимается как полный.

## Проверки

Локальный стенд использует настоящий Git, отдельный временный удалённый репозиторий
и копию работающего worker 4.0. Приёмщик получает файлы только из удалённого репозитория.
Локальные проверки: 20 из 20 прошли. Два живых прогона GitHub ↔ ВМ выполнены;
успех и намеренная ошибка проверены по отчётам из GitHub.

Запуск: `python3 -m unittest discover -s infra -p 'test_*.py' -v`.
Состав и результаты проверок — `VALIDATION.md`.

## Гейт времени выполнения

До новых запусков фиксируем расчёт ожидаемого времени и допустимый диапазон.
Более быстрое или медленное выполнение за его пределами требует технического
разбора. Сверяем фактические шаги и сохранения; научные выводы ограничиваем по
конкретному влиянию обнаруженной проблемы на их достоверность.
Ожидание очереди и отправку отчёта учитываем отдельно.
Правило: [RUNTIME_GATE.md](RUNTIME_GATE.md).

## Постепенный переезд

ВМ не очищается. Старые проекты, данные, задания и результаты остаются на месте.
Содержимое существующих проектов переносится в GitHub отдельными согласованными этапами.
Новые расчёты получают уникальные номера и не заменяют старые задания.
Во время переезда GitHub постепенно становится интерфейсом к рабочим файлам ВМ.

## Подключение

Приватный `IgorSabirov/vm-lab` подключён. Для него установлена отдельная
служба `vm-lab-sync` с собственным состоянием и папками `data/vm_lab_*`.
Прежняя остановленная служба и её файлы сохраняются. Действующие API и worker
не заменяются и не перезапускаются. Ключ ограничивается новым репозиторием.
Связка проверена 28 октября 2026 года. Точные версии, отчёты и границы проверки —
в [VALIDATION.md](VALIDATION.md).


**Работа через GitHub:** [операционная карта](infra/GITHUB_OPERATING_MODEL.md) · [обслуживание типизированного реестра](infra/REGISTRY_MAINTENANCE.md) · [Project V2: схема рабочей доски](infra/GITHUB_PROJECT_SETUP.md) · [Issue Form](.github/ISSUE_TEMPLATE/research-task.yml) · [PR template](.github/pull_request_template.md).

## Разработка и непрерывность

[Текущее состояние](continuity/ACTIVE_STATE.json) · [Решения](decisions/README.md) · [Карта реестров](analysis/REGISTRY_LINKS/INDEX.md) · [Разбор и границы автоматизации](infra/reviews/GITHUB_20261112/REPORT.md) · [Контракт исполнения](infra/RUN_CONTRACT.md).



---

# T09 recursive README capture — batch 1/8



## Blob 6e210fd22dd56149f4f767077d8835b5957fa2a3

Paths:
- `analysis/ADD_CONNES_PORT_TRANSPORT_20261120/loop_test/README.md`

### Verbatim content

# Переход от кольца ADD к петлевым наблюдаемым

20 ноября 2026. Разбор отзыва и проверка осуществимости следующего исследования. Доказана граница температурных режимов, найден контрпример к общей монотонности канонической энтропии. На кольце проверен конкретный перенос связности через два именованных шага ADD. Для петлевой ветви предложен отдельный вопрос о дифференциальном операторе на пространстве связностей. [Предыдущий разбор](../critique/REPORT.md) · [Код](verify.py) · [Результаты](CHECKS.json)

## Что добавил отзыв

В отзыве автор отозвал три вывода: о несовместимых показателях роста при любом выборе ансамбля, потере нетривиальной голономии в элементарном слиянии и исключительной локализации предсказывающего бита в рёберном секторе. Это согласуется с опубликованными проверками R132. Он также исправил повторяющийся seed и нормировку числа спектральных ветвей. Вставка содержит метку execute error для общего блока о C2 и последующий вывод для тора. Поэтому числам разного происхождения нельзя приписывать один успешный прогон. Независимая проверка из предыдущего отчёта уже перебрала все C2-слова до длины 3. Отдельно введённые в отзыве утверждения имеют следующие границы.

**Холодное кольцо при фиксированном числе возбуждений.** На цикле длины $L$ имеется $2L$ одночастичных мод с энергиями $2|\sin(\pi k/L)|$ двойной кратности. При фиксированной $\beta$ и числе $p$ ранее получено $0\le \ln\binom{2L}{p}-S_{\beta,p}\le2\beta p$. Теперь возьмём $L,\beta\to\infty$, $x=L/\beta>0$ постоянно. Для канонического сектора предел статистической суммы равен

$$Z_{p,\infty}(x)=[z^p]\, (1+z)^2\prod_{k=1}^{\infty}(1+z e^{-2\pi k/x})^4.$$

Предел энтропии равен $(1+x\partial_x)\ln Z_{p,\infty}(x)$. Две нулевые моды сохраняются. Каждое фиксированное положительное волновое число и его отражение дают четыре моды в пределе. На половине зоны $\beta\varepsilon_k\ge4k/x$, поэтому хвосты произведения и его производной сходятся равномерно на компактных положительных интервалах $x$. Это доказывает насыщение при любом фиксированном конечном $p$. При $p=2,x=8$ предел 4.491667 нат. Для $L=100$ и 800 получено 4.501920 и 4.491823. Равномерный сектор ADD при этом продолжает расти как $p\ln L$. Коэффициент прироста дефицита на удвоение стремится к $p\ln2$. Физическое охлаждение ADD этим выбором масштабирования не выводится. Также фиксированная $\beta$ является достаточным условием совпадения ведущего коэффициента: оценка выше даёт такой же коэффициент и при $\beta=o(\ln L)$ для фиксированного $p$. [Фермионная равновесная энтропия](https://arxiv.org/abs/1809.02944)

**Контрпример к утверждению «все три энтропии строго возрастают по длине».** Для канонического сектора $p=3,\beta=8$ именованный прямой шаг C1 из слова 3100 делает одно расщепление и увеличивает длину с 4 до 5. При прямом суммировании по всем 56 и 120 состояниям получено $1.4128563420\to1.4091996844$ нат. Рекурсия по коэффициентам статистической суммы даёт те же значения. У равномерного сектора $\ln56\to\ln120$. Если требуется положительный канонический прирост при этой же температуре и составе, слово 12100 совершает одно слияние $5\to4$. Причина, по которой ограниченный дефицит не спасает пошаговую монотонность, проста: приращения ограниченной поправки тоже меняют знак результата. Асимптотики длин C1 вперёд и назад и вывод об энтропиях при фиксированном числе частиц сохраняются. [Теоремы ADD](https://arxiv.org/html/2306.07121v2)

**Кратности в C2.** Верна формула произведения двух мультиномиалов и число 516 макросекторов с учётом длины при $L=1,2,3$: это $4^2+10^2+20^2$. В секторе с одной частицей каждого типа первого канала и пустым вторым число размещений равно $L^2$. Для произвольных фиксированных шести зарядов ведущий коэффициент логарифма кратности равен числу непустых наборов портов, $m=p-q_{a_1a_2}-q_{b_1b_2}$. Это следует из произведения убывающих факториалов для ненулевых значений двухбитных наборов. Например, одна метка 5 среди нулей занимает два битовых места, но при сохранении совместной занятости даёт лишь $L$ размещений.

**Градуировка и вещественное сопряжение.** В приведённой соседом степени правильная формула границы Хохшильда имеет простой вид $\pi_D(b(a_0\otimes a_1\otimes a_2))=[\pi(a_2),\pi(a_0)[D,\pi(a_1)]]$. Она следует из правила Лейбница. Невязка 17.5 получилась при сравнении с другим выражением. След с $\gamma$ всё равно нулевой. В исходном графовом бимодуле $H_{ij}$ антиунитарное $J$ должно менять индексы местами. При знаке $J\gamma=-\gamma J$ каждой чётной вершине в $H_{ii}$ нужна нечётная копия в той же ячейке. Для $L\ge2$ естественное рёберное пространство такой копии не даёт.

Для проверки самого механизма достроим $H'=H\oplus\bar H^{\rm op}$. В координатах вещественных матриц кольца берём $D'=D\oplus D$, $\gamma'=\gamma\oplus(-\gamma)$, левое действие $L\oplus R$, правое $R\oplus L$ и $J'(u,v)=(\bar v,\bar u)$. Эти данные дают $J'^2=1$, $J'D'=D'J'$, $J'\gamma'=-\gamma'J'$ и условия нулевого и первого порядка. Для первого порядка каждый ненулевой элемент инцидентности либо имеет общий левый индекс, либо общий правый. Проверены матрицы на всех проекторах мест при $L=2,3,5$. При этом на паре вершин с одними и теми же индексами $(i,i)$ любое действие $A\otimes A^{\rm op}$ скалярно одинаково, а $\gamma'$ имеет разные знаки. Ориентируемость степени нуль с этим представлением поэтому не выполняется. Уже в общем виде сохранение ненулевой диагональной ячейки, обращение знака градуировки вещественной структурой и представление градуировки нуль-циклом одной лишь алгебры мест несовместимы. Удвоение демонстрирует выбор дополнительного модуля, который ADD физически не определяет. Это естественная точка остановки этой части R132.

## Что реально перенесли на петлю

Пусть задана дополнительная чистая связность $g_i\in SU(2)$ на ориентированных рёбрах. При соглашении о порядке множителей нормированная петля Вильсона равна $W=\frac12\operatorname{tr}(g_0\cdots g_{L-1})$. Невзвешенный графовый оператор R132 дополняется унитарным сдвигом $(T_gf)_i=g_i f_{i+1}$ и инцидентностью $d_g=T_g-I$. Блок $H_g=d_g^*d_g=2I-T_g-T_g^*$ действует на $2L$ вершинных компонентах. Спектр этого блока позволяет прочитать ту же петлю:

$$W=\frac{1}{2L}\operatorname{Tr}_V\!\left[\mathcal T_L(I-H_g/2)\right],\qquad \mathcal T_L(\cos t)=\cos(Lt).$$

Действительно, $\mathcal T_L((T_g+T_g^{-1})/2)=(T_g^L+T_g^{-L})/2$. Полный обход в каждой начальной вершине даёт сопряжённый групповой элемент. Характер фундаментального представления $SU(2)$ вещественен. Здесь $\mathcal T_L$ — полином Чебышёва. Истоки графового оператора и определения петлевых состояний известны. Новая для нашей линии проверка — совместимость этого чтения с выбранным продолжением правил ADD. [Графовая инцидентность у Реквардта](https://arxiv.org/abs/math-ph/0108007) · [Проективная конструкция для связностей](https://arxiv.org/abs/gr-qc/9411046)

Мы выбрали следующее соответствие путей на каждом шаге $F=QI_2$.

1. При слиянии двух узлов оставляем рамку первого узла, умножаем связь до второго на связь от второго к следующему блоку. При расщеплении заменяем исходящий линк $g$ парой $h,h^{-1}g$. Можно выбирать произвольное $h$. Одновременные взаимодействия обрабатываются на неперекрывающихся блоках исходного кольца.
2. При $Q$ новый узел ставим на каждое прежнее ребро. Разложим $g_i=a_i b_i$. Путь между двумя новыми узлами тогда имеет перенос $b_i a_{i+1}$. За полный обход множители дают исходную голономию с точностью до сопряжения. Имена и порядок выходных меток сверяются с опубликованным движком.
3. Для всех 4368 слов полного алфавита при $L=1,2,3$ и ещё 64 различных слов при $L=4,\ldots,12$ выполнены по два полных шага. Исходные, промежуточные и конечные петли проверены прямым произведением и независимо по собственным значениям $H_g$. Отклонения меньше $10^{-11}$. Отрицательный контроль с тремя линками $i\sigma_x,i\sigma_y,i\sigma_z$ имеет $W=+1$. Перестановка последних двух при сохранении их направлений даёт $-1$.

Заданный перенос сохраняет характер по конструкции. Опыт проверяет реализацию соответствия, порядок умножения и спектральное чтение. У чистой связности на единственном кольце остаётся один класс сопряжённости, для $SU(2)$ его определяет $W$. Поэтому сохранение $W$ на каком угодно числе шагов само по себе даёт постоянную физическую координату в калибровочном секторе. Возникающая в R130 динамика меток существенна для выбора перестроек. Обратное влияние связности на метки этим законом не вводилось.

## Что заслуживает отдельного вопроса R133

У Ааструпа, Гримструпа и Неста спектральная тройка построена на пространстве **связностей** над системой уточнений. Её дифференциальный оператор действует по групповым переменным. Оператор $d_g$ выше действует на полях в **вершинах заданного графа** при фиксированной связности. Предлагаемый вопрос R133 — можно ли для перестроек, реально выбранных полным именованным $F$, построить одно согласованное правило для петлевых наблюдаемых и их производных по связности? При разных способах разбить один и тот же путь на звенья результат должен совпадать. Здесь есть отдельный предмет проверки сверх R132. [AGN I](https://arxiv.org/abs/0802.1783) · [AGN II, конструкция совместимого оператора](https://arxiv.org/pdf/0802.1784)

В `casimir_control` возмущение умножается слева (`plus@a` или `plus@b`). В этой рамке на пути $ab$ первым слотом передаётся исходный генератор, а вторым — генератор, повёрнутый через $\mathrm{Ad}_a$. Символьный контроль R133 умножает справа и использует обратный суффикс. [Формулы для обоих реперов и точная проверка](../../R133_LOOP_CONNES_20261120/frame_review/REPORT.md).

**Контроль, который уже различает подходы.** При уточнении $m(a,b)=ab$ функция грубой связи переносится как $P f(a,b)=f(ab)$. Это изометрия по нормированной мере Хаара. Возьмём положительный оператор Казимира $C=-\sum_j X_j^2$ с генераторами $i\sigma_j/2$ и характер $f(g)=\tfrac12\operatorname{tr}g$. Получаем $Cf=\tfrac34 f$. На двух звеньях действие по первому и второму аргументам даёт по $\tfrac34 P f$, так что $(C_a+C_b)P f=\tfrac32 P f$. Обе схемы сохраняют значение петли, а наивная сумма операторов вдвое завышает отклик относительно $P C f$. Это аналитическое тождество и в коде независимый тест конечными разностями. Деление на два решает этот пример на цилиндрических функциях одного подразделения. Выбор одного совместимого оператора первого порядка, его клиффордовых вложений и весов для разных путей уточнения остаётся содержанием исследования. Результат не опровергает оператор AGN.

**Критерий результата.** Заранее определить класс графов и соответствия путей, общий уточняющий граф для перемещений и слияний, представление петлевых функций, вложение $P$ на цилиндрических состояниях и соответствующее клиффордово вложение. На общем гладком ядре сравнивать $\mathcal D_{\rm fine}P$ и $P\mathcal D_{\rm coarse}$, затем коммутаторы с наблюдаемыми и согласованность при композиции. Считать успехом единое правило, которое выдерживает оба порядка совместимых локальных перестроек, обращение и замкнутую композицию на кольцах, включая одновременное слияние и расщепление. Простое сохранение произведения — контроль нулевого порядка. Для прохождения теста на дифференциальный отклик требуется указать, на каком наборе состояний сравниваются операторы.

**Где физична рамка.** Спинор $\psi$ в удаляемой вершине и внешний эталон $\eta$ дают наблюдаемую $|\eta^*a\psi|^2$ с переносом $a$ к внешнему концу. При одинаковой концевой голономии $ab=I$, $\eta=\psi=(1,0)^T$ пары $(I,I)$ и $(i\sigma_x,-i\sigma_x)$ дают 1 и 0, если материальную ориентацию удержать. Если преобразовать также $\psi\mapsto c^{-1}\psi$ вместе с $(a,b)\mapsto(ac,c^{-1}b)$, значение восстанавливается. Пара $(ab,a\psi)$ полностью описывает орбиты промежуточной калибровки в этом локальном примере при фиксированных концевых рамках. Такой материальный спинор — дополнительная проверяемая гипотеза. В исходных битах ADD правило его преобразования не задано.

Дополнение завершает локальные контроли R132. [R133 зарегистрирована как постановка](../../R133_LOOP_CONNES_20261120/REPORT.md). Скалярное правило весов при подразделении решено. Для оператора первого порядка требуется клиффордово вложение и согласование рамок. Сравнение двух описаний одной перестройки допускает физическое изменение наблюдаемой в ходе самой динамики. Контрольные примеры, доноры, условия замыкания имён и границы энтропийной интерпретации собраны в карточке R133.

Повтор из корня репозитория: `OPENBLAS_NUM_THREADS=1 python analysis/ADD_CONNES_PORT_TRANSPORT_20261120/loop_test/verify.py`. SHA-256 исходного отзыва: 320c53288a071a8d1a10cfc7d37aa83274f410e2911d4e725ecfce25937be94f.



## Blob 706bd850761498e279fea4c4130b0398d5082299

Paths:
- `analysis/ADD_DICHOTOMY_AUDIT_20261108/README.md`

### Verbatim content

# Актуальная точка R126 — аудит продолжен и завершён

**Читать сначала [CONTINUATION_REPORT.md](CONTINUATION_REPORT.md).**
Пользователь возобновил работу: «А теперь возьми наработки и продолжи».
Для bits-only с обратными рёбрами доказано F⁴=id на словах при любом L;
для FIG2A_FULL доказана E0-дихотомия тишина/неограниченный рост.
Q²=τ проходит только FIG2A_FULL из рассматриваемых прямых вариантов;
два обратных варианта контракт нарушают. Точные имена отделены от слов.
11 итоговых проверок PASS; исходный FT10 транспорт — ожидаемый FAIL.
Полный пакет исполнился за 24,84 с в песочнице; ВМ не запускалась.
Код: `CONTINUATION_AUDIT.py`, повторение: `RUN_CONTINUATION.py`.
Данные: `results/`; принятые отчёты: `inputs/`; состояния: `CHECKPOINT.json`.

---

## Историческая точка остановки до нового разрешения

Ниже сохранён прежний отчёт. Его формулировки «не исполнено» относятся
к моменту STOP, а не к текущему состоянию. История исходников не переписана.

# R126: полный отчёт для продолжения аудита дихотомии

**8 ноября 2026. Состояние: STOPPED_BEFORE_EXECUTION.**

Пользователь остановил работу до запуска аудита, затем поручил сохранить полный
отчёт и явно подтвердил разрешение публиковать любые данные проекта в своём
репозитории GitHub. Этот пакет фиксирует полученные материалы, предварительный
разбор и точный остаток задачи. **Новых вычислительных результатов здесь нет.**

## 1. С чего продолжать

1. Прочитать этот файл и [CHECKPOINT.json](CHECKPOINT.json).
2. Для проверки конкретных утверждений обращаться к полному
   [тексту соседей](NEIGHBOR_SOURCE.txt), а не восстанавливать его из пересказа.
3. Использовать сохранённые [четыре определения транспорта](REFERENCE_MODES.json)
   и [предварительный алгебраический разбор](PAUSED_ANALYSIS.md).
4. Исходные код и тесты лежат в [source](source); их происхождение и хеши указаны
   в [SOURCE_INDEX.json](SOURCE_INDEX.json) и [MANIFEST.json](MANIFEST.json).
5. До возобновления вычислений получить соответствующее новое указание
   пользователя. Текущее поручение относится к сохранению отчёта, прежний STOP
   остаётся в силе.

**Не повторять поиск уже найденных источников и сборку старого FT-10 с нуля.**
Исполнитель для сравнительной переписи всех четырёх режимов ещё не написан.
Это первый недостающий код, а не потерянный готовый результат.

## 2. Что именно поручено и где работа остановилась

Последовательность указаний в этой сессии:

- Собрать весь необходимый код минимального прогона в один файл, не запускать.
- Затем: «Можешь прогнать аудит дихотомии? Резы в хаб.»
- До начала исполнения: «Стой.сохрани что получил из анализа и подожди. Стоп».
- Затем: «Я даю разрешение на публикацию любых данных в моем репозитории гитхаб.
  Сохрани полный отчет чтоб стартовать с него а не с нуля.»

Разрешение сохранять код, исследования, вложения и результаты, включая прямые
коммиты в `main`, дополнительно закреплено в корневом `AGENTS.md`.
Научная приёмка и возобновление остановленного прогона — отдельные действия.

База проекта: `107cca83c6369734c3d434e756a32377c249d89d`.
Первый сокращённый checkpoint: `1cef487bd45c722923156866d615d234ccb58edd`, ветка
`audit/r126-dichotomy-paused-20261108`. Настоящий полный пакет сохраняет эту историю.

## 3. Что действительно сделано

| Работа | Фактический результат |
|---|---|
| Восстановление контекста | Прочитаны актуальные исходники и документы из закреплённой базы GitHub |
| Сборка минимального файла | `source/ADD_FT10_MINIMAL.py`: 701 строка, 27 855 байт; отдельный готовый файл |
| Проверка этого файла при сборке | Только разбор синтаксиса через `ast.parse`; импорт и тесты не исполнялись |
| Разбор соседей | Полный исходный текст сохранён без сокращения |
| Первичная статья | Прочитаны Definition 4, Appendix A; визуально просмотрены Fig. 2 на странице 3 и Definition 4 на странице 5 PDF v2 |
| Анализ несогласованности | Замечена зависимость не только от источников битов, но и от направления соединения новых рёбер |
| Подготовка аудита | Зафиксированы вопрос, варианты, ожидаемые различия, область переписи, бюджет и критерии исходов |
| Исполнение моделей | **Не выполнялось** |
| ВМ, основной NOW, контакт с авторами | Действий не выполнялось |

SHA256 ранее выданного однофайлового FT-10:
`a71cc741535aa57fd22a13291c31262fe69240093fe546321bc5612030e09945`.

Два запрета автоматической проверки сохранения возникли до последнего прямого
подтверждения пользователя: сначала на полный пакет, затем на обновление `main`.
Сокращённый отчёт удалось сохранить в отдельной ветке. Это история операций,
а не ограничение пользователя на содержание текущего полного архива.

## 4. Какие утверждения соседей предстоит проверять

Все числа этой таблицы — **утверждения предоставленного разбора**. Они не были
получены новым исполнением в текущем аудите. Старые результаты сохранённой
реконструкции остаются в прежнем каталоге свидетельств R126.

| Утверждение | Приведённое значение | Текущий статус аудита |
|---|---:|---|
| E0, активные, тихие, C2 L=2 | 192 / 30 / 162 | Новый повтор не исполнен |
| E0, активные, тихие, C2 L=3 | 2 660 / 618 / 2 042 | Новый повтор не исполнен |
| E0, активные, тихие, C2 L=4 | 36 856 / 10 966 / 25 890 | Новый повтор не исполнен |
| Проверка старых орбит на L=3 | 18 620 переходов без нарушений | Новый повтор не исполнен |
| Новые мерджи из E0 при смене битового чтения, C2 L=3 | 48 из 2 660 | Требует фиксации точного оператора |
| Одновременные split/merge в том же разборе | 6 случаев | Требует отдельной проверки; вложенность в 48 не предполагать |
| «Дышащая» орбита из `[empty,B,empty,A]` | `4→4→3→3→4…` | Требует проверки рёбер, битов, имён и полного состояния |
| FT-10 | 14 групп PASS | Исполняемый источник именно этих 14 групп не предоставлен |
| Исправленный координатный транспорт | 500/500 против 0/500 | Отчёт другого стенда; не равен аттестации именованного графа |

Дополнительные контрольные числа секторного DP сохранены в исходном тексте:

| Подсчёт | E0 | Q |
|---|---:|---:|
| Следы при L=12 | 50 063 888 940 928 | 17 351 831 787 618 |
| Грубый сектор p=24, L=12 | 5 387 613 664 876 | 1 774 858 647 006 |
| Строгий сектор (4,6,7,7), L=12 | 33 483 953 832 | 7 971 639 792 |

Пересчёт L=12 и оптимизация DP не являются первой задачей остановленного аудита:
сначала нужно установить, какие отображения фактически сравниваются. Эти
секторные числа нельзя автоматически переносить на изменённый транспорт.

## 5. Главная предварительная находка

В исходном `add_backend_smoke_v1.py` уже существуют отдельный тип `Name`,
проекции `proj_left/proj_right`, упорядоченное слияние `merge_name` и сокращение
`merge_name(u.l,u.r)=u`. Поэтому заявление «в старом коде вообще нет алгебры
имён, там только четыре бита» фактически неверно. Неаттестованность реализации
и отсутствие структуры данных — разные утверждения.

Четыре бита старого кода записаны как **(a1,b1,a2,b2)**. Внешний порядок
**(a1,a2,b1,b2)** требует явного адаптера. Базовый C1 — два бита, в старом ядре
он вложен в C2 с нулевым вторым каналом.

Следующая проблема существеннее: **сохранённый BUGGY_UNIFORM и описанный соседями
LITERAL_DEF4 имеют одни и те же явные правила**. Для объявления их разными
моделями необходима конкретная дополнительная разница в коде. В предоставленном
тексте такого исходника нет.

На Fig. 2(a) показаны не только источники битов, но и новые рёбра. Подмена
только последнего пункта Definition 4 при сохранении прежних рёбер не
воспроизводит рисунок целиком.

Пусть старое ориентированное кольцо имеет рёбра
`u_i:b — u_(i+1):a`, а новая вершина `w_i=u_i.r vee u_(i+1).l`.

| Режим для будущего аудита | Новое ребро | Состояние w_i |
|---|---|---|
| LITERAL_DEF4 / BUGGY_UNIFORM | `w_i:b — w_(i-1):a` | `(a_i,b_(i+1))` |
| FIG2A_BITS_ONLY | `w_i:b — w_(i-1):a` | `(a_(i+1),b_i)` |
| FIG2A_FULL | `w_i:b — w_(i+1):a` | `(a_(i+1),b_i)` |
| PRESERVE_EDGES_LITERAL_BITS | `w_i:b — w_(i+1):a` | `(a_i,b_(i+1))` |

Здесь a,b применяются поканально; номер i — позиция вершины. Все четыре режима
используют ту же формулу имён. Название FIG2A_FULL обозначает нашу явную
реконструкцию всего показанного рисунка; оно не означает подтверждения авторами.

### Два полушага: статический разбор

При обратном соединении второй полушаг создаёт

`z_i=w_i.r vee w_(i-1).l=u_(i+1).l vee u_(i-1).r`.

При одинаковом битовом чтении на обоих шагах, как буквальном, так и переставленном,
состояние z_i равно исходному состоянию u_i. Циклическое слово восстанавливается,
но имена в общем случае другие; частичный перенос по старым именованным вершинам
из этого не следует.

При сохранённом соединении второй полушаг создаёт

`w_i.r vee w_(i+1).l=u_(i+1).l vee u_(i+1).r=u_(i+1)`.

Вместе с источниками битов рисунка получается на старых именах
`a'_i=a_(i+1), b'_i=b_(i-1)`, то есть следование соответствующим портам.
При буквальных источниках битов и сохранённых рёбрах получается обратный перенос.

Это предварительное алгебраическое наблюдение, сохранённое **до исполнения**.
Его надо включить в различающие тесты, а не заменять им результаты переписи.
Оно также показывает, почему утверждение «оба чтения дают один и тот же Q²=tau»
требует проверки полного определения оператора и эталона.

## 6. Конкретная привязка к Fig. 2(a)

На PDF-странице 3 исходные вершины слева направо обозначены t,u,v,w.
Их пары слева/справа — `(x0,x1)`, `(x2,x3)`, `(x4,x5)`, `(x6,x7)`.
Новые вершины и пары:

| Имя | a-бит | b-бит |
|---|---|---|
| `t.r vee u.l` | x2 | x1 |
| `u.r vee v.l` | x4 | x3 |
| `v.r vee w.l` | x6 | x5 |

В верхнем ряду b-порт левой новой вершины соединён с a-портом правой новой.
Именно эту часть рисунка пропускает исправление одних источников битов.
Печатные формулы на странице 5 сверены визуально: различие присутствует не
только в извлечённом HTML-тексте. Официальное исправление или ответ авторов
в текущей работе не получены; сообщений авторам не отправляли.

## 7. Какая дихотомия проверяется

Нужно разнести два утверждения:

1. Сильное: каждый старт E0 либо навсегда остаётся без мотивов, либо начиная
   со второго обновления расщепляется на каждом шаге без слияний.
2. Слабое: каждый старт E0 либо навсегда тихий, либо в конце концов растёт
   неограниченно.

Переходный участок способен опровергнуть первое и не опровергнуть второе.
Конечный рост не доказывает неограниченного роста. Период размеров не доказывает
периода полного состояния. Неограниченный класс конечных графов не является
конечным пространством состояний; обязательную периодичность всех орбит из
конечности каждого отдельного графа выводить нельзя.

Период по ориентированному циклическому слову разрешено использовать как
свидетельство для динамики размеров только после проверки, что проекция
автономна: будущие слова и события не зависят от отброшенных имён или скрытой
чётности шага. Точный именованный цикл учитывать отдельно. Зеркальное правило
по чётности, если оно будет исследоваться, требует включения этой чётности в
состояние и не может незаметно подменять один из четырёх операторов выше.

## 8. Подготовленный, но не исполненный план

Полная машинная запись — [PLAN.json](PLAN.json).

- C1 и C2, L=3,4; перечисление E0 с точными весами исходных размеченных колец.
- Горизонт 32 обновления, предел 256 вершин: проектные ограничения, не замер.
- Первичная ограниченная сверка графового и словесного исполнителей — предел
  30 секунд. Основная перепись — проектный предел 180 секунд после фактического
  замера первого этапа. Эти пределы не являются прогнозом скорости.
- Классы: QUIET_PERIODIC, BREATHING_PERIODIC, EXPANDING_WITHIN_HORIZON,
  MIXED_TRANSIENT, UNKNOWN_BUDGET_EXCEEDED.
- Для каждого режима сохранять исходное состояние, шаги, split/merge, первые
  события, основания классификации, тип периода, число незавершённых случаев.
- Контрольный пример `[empty,B,empty,A]` проверять для всех четырёх определений.
- Для C2 используется унаследованное I2; проверка такого автомата не означает
  автоматической аттестации всей авторской C2-таблицы.

Готовый старый `ADD_ORIENTATION_CHECK.py` содержит прежний исчерпывающий аудит;
его можно воспроизвести как исходную регрессию после возобновления работы.
Он **не** является уже готовым сравнительным классификатором четырёх режимов.

## 9. Граница достигнутого

| Объект | Состояние на момент сохранения |
|---|---|
| Исходные материалы и старый код | Сохранены полностью |
| Однофайловый минимальный FT-10 | Собран; синтаксис проверен; не исполнен |
| Причина расхождения описаний | Есть предварительная локализация: рёбра плюс источники битов |
| Дышащий контрпример | Сообщён соседями; нами в этом аудите ещё не воспроизведён |
| Классификация L=3,4 | Не запускалась |
| ADD source conformance | NOT_ATTESTED; новых оснований для PASS нет |
| R126 и прежние вычислительные статусы | Новыми результатами не обновлялись |
| NOW / L08 / L09 / L10 | Нового исполнения и закрытия связей нет |

Цель следующего разрешённого шага — установить, **для какого именно закона**
верны дихотомия и контрпример. Не переносить результаты синтетического варианта
на теорему статьи или на NOW без проверенного соответствия.

## 10. Источники и воспроизводимость

- [Статья HTML v2](https://arxiv.org/html/2306.07121v2).
- [Статья PDF v2](https://arxiv.org/pdf/2306.07121v2), 21 страница,
  визуально проверены страницы 3 и 5.
- [Исходное свидетельство R126](https://github.com/IgorSabirov/vm-lab/tree/107cca83c6369734c3d434e756a32377c249d89d/analysis/FOUR_CANDIDATE_INTEGRATION_20261108/evidence/add_reconstruction).
- [Полный исходный текст соседей](NEIGHBOR_SOURCE.txt).
- [Происхождение исходников](SOURCE_INDEX.json).
- [Машинная точка продолжения](CHECKPOINT.json).
- [Контрольные суммы всего пакета](MANIFEST.json).

Служебные данные доступа, адреса с временными токенами и инструменты передачи
файлов не входят в исследовательский пакет. Первичная статья зафиксирована
ссылками, версией, размером и хешем скачанного PDF в SOURCE_INDEX.json.
\n\n## Продолжение 16–17 ноября: авторские уточнения и место ADD в проекте\n\nR126 продолжен в [основном отчёте](CONTINUATION_REPORT.md#дополнение-16–17-ноября-2026-авторские-уточнения-пабло-и-новая-генеалогия-r126). Пабло 12.11 подтвердил поправку инцидентности, 16.11 разъяснил битовый перенос. Для авторской A на кольцевой C1 получено короткое доказательство Lemma 1; общая именованная область и Appendix B/Theorem 1 требуют продолжения. Контрпример 15.11 относится к T_b; зеркальная T_mT_b/S=QT остаётся гипотезой. ADD — кандидатный механизм для собственной задачи проекта о стреле времени в замкнутой системе, не конечная цель. Полная переписка: [Pablo](../ADD_PABLO_CORRESPONDENCE_20261116/REPORT.md).\n


## Blob 33d392721642b8c7c05a1e94be349395f5b0103c

Paths:
- `analysis/BILLIARD_AUTONOMY_20261031/README.md`

### Verbatim content

> **Действующее решение 16 ноября 2026:** [площадку выбирает владелец; временного потолка нет](../../COMPUTE_AUTHORITY.md). Гейт времени — калибровка, прогноз и план/факт. Прежние временные ограничения и маршрутизация в тексте ниже отменены; факты прошлых запусков сохраняются.

# Бильярд: от развёртывания формы к самостоятельному управлению

Дата: 31 октября 2026 года. Статус: уточнение исследовательской цели и математических условий. Новая модель обучения пока не реализована и не рассчитана.

## Главная мысль

> «Смысл партии не в лузах, а в том, чтоб бильярдистами стали шары… своим пониманием».

В этой постановке желаемый результат — появление у участников способности строить модель происходящего, предвидеть последствия своих действий и пересматривать собственные решения. Заранее заданная конечная расстановка эту задачу не решает. «Смысл партии» здесь означает выбранную исследовательскую цель, а не установленное намерение природы.

Слово «понимание» пока получает проверяемое, ограниченное значение: внутренняя модель позволяет предсказывать последствия альтернативных действий, исправлять ошибки и переносить освоенный способ действия в изменившиеся условия. Это рабочий критерий компетентности; вопрос субъективного переживания остаётся отдельным.

## Что уже построено, а что изменилось

Ранее построенная [модель v1](baseline_v1/model_ru.txt) задаёт детерминированную систему частиц с внутренними состояниями и обменом по общему графу. При фиксированных законах и фоне начальный код одной частицы выбирает всю дальнейшую историю и предельную форму:

$$
Z(0)=I_\Omega(a),\qquad Z(t)=\Phi_t^\Omega(I_\Omega(a)),\qquad q_i(\infty)=B_i a.
$$

Здесь $\Omega$ содержит законы, среду и фон, $a$ — меняющийся начальный код, $B_i$ — заданное правило его чтения. Сам по себе первый шар без этих условий историю не определяет.

| Уровень | Содержание | Статус |
|---|---|---|
| Развёртывание | Код начального состояния задаёт конечную структуру при фиксированном фоне | Аналитическая конструкция и сохранённая численная иллюстрация v1 |
| Саморегуляция | Частицы меняют движение в ответ на текущее состояние и соседей | Есть в v1; правило и способ чтения цели заданы заранее |
| Обучение действию | Частица строит и исправляет прогноз последствий своего действия | Новая цель; в v1 отсутствует |
| Пересмотр целей | Участник способен менять собственные критерии выбора, учитывая последствия и других участников | Открытый вопрос; механизм и проверки предстоит определить |

В v1 «автономная система» означает отсутствие внешней команды после запуска. Это математический смысл автономности уравнений. Он ещё не означает самостоятельного выбора целей. В полной записи v1 желаемые координаты прямо записаны в код, а удаление механического толчка не меняет предела.

## Формат следующей модели

Обозначим через $s_t$ общее физическое состояние среды и участников, через $o_{i,t}=h_i(s_t)$ доступное участнику наблюдение, через $z_{i,t}=(m_{i,t},g_{i,t},\theta_{i,t})$ его внутреннее состояние: модель последствий, текущие критерии выбора и параметры политики.

$$
u_{i,t}=\pi_i(o_{i,t},z_{i,t}),\qquad
s_{t+1}=F(s_t,u_{1,t},\ldots,u_{N,t}),
$$

$$
z_{i,t+1}=U_i(z_{i,t},o_{i,t},u_{i,t},o_{i,t+1}).
$$

Это схема постановки, а не готовый алгоритм. Требуется явно определить $F,h_i,\pi_i,U_i$, доступные действия, память и обмен. В модели $m_i$ должны присутствовать проверяемые прогнозы вида «при таком действии ожидается такое следствие», включая влияние других участников. Ошибки прогноза должны менять дальнейшее поведение.

Для замкнутой детерминированной версии совокупное состояние $S_t=(s_t,z_{1,t},\ldots,z_{N,t})$ удовлетворяет $S_{t+1}=\Psi(S_t)$. Поэтому причинная обусловленность всей партии совместима с наличием внутри неё обучающихся регуляторов. При фиксированных $\Psi$ и фоне можно снова записать $S_t=\Psi^t(I_\Omega(a))$. Эта запись сама по себе не доказывает, что выбранная динамика обучит участников: соответствующий механизм и результат ещё нужны.

## Где возникает вопрос «диктатуры»

Нужно различать заданный извне конечный пункт, заданную извне оценку успеха и формирование/пересмотр оценок самим участником. Обучение оптимизировать навсегда заданную награду ещё не отвечает на вопрос, откуда взялось «что мне нужно».

Введение переменной $g_i$ не решает вопрос автоматически. Надо показать, что меняется, при каких последствиях и в каких пределах. Если её обновление лишь восстанавливает предписанную цель, получился более сложный регулятор этой цели. Если цели пересматриваются, остаётся вопрос, какие правила пересмотра заданы разработчиком. Совершенно свободный от исходных предпосылок механизм здесь не заявляется.

Учитывать других саморегулирующихся участников также недостаточно для вывода о сотрудничестве: один и тот же прогноз может использоваться для помощи, конкуренции или управления соседом. Это различие должно проявляться в наблюдаемом выборе и последствиях, а не только в названии переменной.

## Первый удар и локальная история

Детерминированность прямого хода не гарантирует однозначности обратной задачи. Для доступной участнику истории определим

$$
\mathcal O_{i,T}(Z_0)=\{h_i(\Phi_t(Z_0)):0\leq t\leq T\}.
$$

Если два допустимых начала $Z_0\ne Z'_0$ дают одинаковую локальную историю, то по этой истории нельзя однозначно выбрать между ними. Чтобы утверждать невосстановимость именно первого удара, у этих начал должны различаться параметры первого удара, а не только посторонние ненаблюдаемые величины.

**Строгое утверждение — о неоднозначности конкретного отображения наблюдений. Универсальное «из любых локальных траекторий первый удар не вычислить» не следует из локальности.** При известных законах некоторые локальные истории позволяют восстановить начальные параметры. При неизвестном фоне, ограниченной памяти, дискретных измерениях и шуме задача может стать неоднозначной или практически неустойчивой. Эти случаи разобраны с формулами и контрпримером в [OBSERVABILITY.md](OBSERVABILITY.md).

Для v1 ранг наблюдаемости локальной временной истории в этом пакете не вычислялся. Он не объявляется ни полным, ни неполным. Для наблюдения только конечного положения полный код уже неоднозначен: в основной версии $q_i(\infty)=P_i a$ даёт две координаты из шестнадцати. Напротив, доступ к полному предельному внутреннему состоянию $c_i(\infty)=a$ раскрывает весь код. Состав наблюдения принципиален.

## Проверки, которые потребуются для новой цели

1. Сравнить обучающегося участника с воспроизведением заранее записанной траектории и с регулятором фиксированной цели. Сопоставить доступную память, наблюдения и вычислительный бюджет.
2. Изменить условия, отсутствовавшие при обучении: проверить перенос прогноза и адаптацию действий по заранее выбранным метрикам.
3. Отключить механизм предсказания последствий, сохранив сопоставимые ресурсы. Если результат не меняется, заявленная роль этого механизма не подтверждена.
4. Отдельно проверить пересмотр критериев выбора: какое наблюдаемое условие его вызывает и чем он отличается от заранее запрограммированной смены задания.
5. Изменить поведение соседей: проверить точность их моделирования и последствия решений для всех участников. Предсказание соседа само по себе не считать сотрудничеством.
6. Для обратной задачи заранее определить доступные величины, окно наблюдений, точность, известный фон и множество допустимых начальных ударов; затем проверить различимость начал.

Это перечень направлений проверки, а не утверждённый протокол запуска. Размер среды, архитектура памяти, число условий и повторов ещё не выбраны. Численная стоимость и бюджет времени новой модели пока не оценены; перед расчётом потребуются конкретный протокол и калибровка. Вопросы для обсуждения: достаточно ли указанного критерия «понимания»; что считать содержательным пересмотром цели; какие наблюдения доступны шару; какой контроль способен опровергнуть предполагаемый механизм.

## Сохранённый расчёт v1: происхождение и границы

**Время прежнего локального расчёта:** сохранённый факт — 3.5067112 с. Предварительный прогноз и допустимый диапазон в исходном пакете отсутствуют; отклонение определить нельзя, статус временного гейта — `NOT_EVALUABLE`. Прогноз задним числом не восстанавливался. Это архив иллюстрации, а не отчёт принятого производственного запуска ВМ.

Архивируемые числа: 8 частиц, 160 переменных, безразмерный горизонт 100; ошибка конечного положения $5.025\cdot10^{-13}$, расхождение с независимым DOP853 на $[0,10]$ — $2.587\cdot10^{-12}$. В сохранённом `checks.json` 13 проверок имеют значение `true`. Они относятся к прежним уравнениям и не проверяют обучение, выбор целей или сознание.

Среда зафиксированного расчёта: Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, Linux x86_64, float64. Точные числа, параметры и известные сведения о среде — [metrics.json](baseline_v1/results/metrics.json); исходные проверки — [checks.json](baseline_v1/results/checks.json). Тип процессора, фактическое число потоков BLAS и нагрузка хоста в исходном пакете не зафиксированы. Повторного численного запуска при этой публикации не было.

Состав исходного пакета сохранён побайтно в [baseline_v1/](baseline_v1/): код, вывод уравнений, HTML-отчёт, массивы, CSV, график, метрики, проверки и исходные SHA256. [MANIFEST.json](MANIFEST.json) содержит размеры и контрольные суммы всех файлов публикации, кроме самого манифеста. Проверка целостности файлов не заменяет научную приёмку.

## Граница интерпретации

Рабочая постановка: исследовать, при каких законах общего мира участники приобретают внутренние модели последствий и способность пересматривать действия и цели. Возможность такого описания не устанавливает намерение первого источника, число субъектов или отсутствие опыта у других людей. Предположения о происхождении и смысле мира сохраняются как философские гипотезы, отдельно от уравнений и проверок.



## Blob c0b207c3cd8ead3ee61a6b91a85d761f61aeba75

Paths:
- `analysis/E002d_PROD_v003_r001/README.md`

### Verbatim content

# E002d: independent audit

Start with RESULT.md. The production report is immutable at
`071e15ebc37227b1549e660121bc735a1d86cb13`, under
`results/E002d_PROD_v003_r001/`. Production source is
`1f12d2f56145a30d2066f4b9f53592ebdc8a96e9`.

Download run.json and every file listed in its files mapping from that same GitHub ref, preserving exact bytes and paths under CACHE. For files exceeding the Contents API inline limit, resolve their blob SHA at the pinned ref and fetch that blob. No VM fallback is used for report verification.

From repository root, with NumPy and SciPy installed:

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/E002d_PROD_v003_r001/verify_report.py CACHE
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/E002d_PROD_v003_r001/analyze.py CACHE
```

The second command writes analysis.json and its lossless analysis.json.gz. The compressed version is committed. Hashes of both representations are in provenance.json. All A/B/C tables and arithmetic decompositions use the GitHub export.

For the separately authorized full-state check, fetch exactly the ten VM files listed in full_data_manifest.json and verify SHA256/size. Store each as FULL_CACHE/ID.npz. Do not substitute these files for missing GitHub report artifacts.

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/E002d_PROD_v003_r001/full_state_check.py CACHE FULL_CACHE
```

This builds the pinned generators and checks saved states, not time evolution or a fresh steady-state solve. It verifies the particle-hole/reflection covariance on the complete sparse generators and its relation to stationary currents.

The full archive remains on the VM. This directory contains audit scripts, evidence and conclusions, not a replacement production report. Scientific acceptance remains with the user. The 10-state sample does not certify every full history; reported full-grid quality gates are not all independently rerun. Error bands are the protocol's engineering tolerances, not statistical confidence intervals.



## Blob 535adc94c7498e74f71164232a75c93c1e0b6ccb

Paths:
- `analysis/E002e_FANO_REVIEW_v001/README.md`

### Verbatim content

# Разбор рецензии и поиск Фано — E002e

Для чтения и пересылки соседям:

- [RESULT.md](RESULT.md) — выводы из рецензии, новые проверки, границы выводов.
- [CONCEPT.md](CONCEPT.md) — самостоятельный подробный концепт для рецензирования.
- [checks.json](checks.json) — полные числа 20 пар, кривизн, операторных симметрий и вспомогательного контроля Фано.
- [checks.py](checks.py) — воспроизводимые офлайн-проверки; [PLAN.md](PLAN.md) — заранее записанный план.
- [provenance.json](provenance.json) — версии, источники и контрольные суммы.

Новых производственных запусков нет. Точный Фано q=0 подтверждён в явно вспомогательной одноэкситационной двухпортовой задаче с замороженной геометрией m6. Поиск в полном Lindblad-генераторе и связь с условным стационарным током — задачи концепта, а не уже полученные результаты.

## Воспроизведение

Используются Python, NumPy, SciPy и код моделей в этом репозитории, совпадающий по SHA256 с исходниками отчёта. Нужен локальный кэш отчёта E002d_PROD_v003_r001, полученный и проверенный через `infra/github_result_reader.py` при ref `071e15ebc37227b1549e660121bc735a1d86cb13`: `run.json`, `files/metrics.json`, `files/analysis.json.gz`, `files/case_registry.json`. Скрипт дополнительно проверяет их размеры/хеши и хеши четырёх модулей модели.

Из корня репозитория:

```bash
python analysis/E002e_FANO_REVIEW_v001/checks.py /path/to/verified_report_cache
```

Скрипт заново записывает `checks.json`, включая новый замер времени. Его исходный опубликованный результат нужно сравнивать на закреплённом коммите. Проверяется алгебра генераторов, а не проводится новая эволюция.



## Blob 679afa7c21717e20aed1cf109d682f5be89f5458

Paths:
- `analysis/NOW_COMPLEX_v0_1/README.md`

### Verbatim content

# «Сейчас»: общий рабочий комплекс v0.1

2026-11-09. Концепт, контракт существующей ветви и сохранение материалов. Новых научных прогонов, переоценки приёмки и закрытия связей нет.

## Общая модель

Одно полное состояние z имеет согласованные представления геометрии, корреляций, памяти, аппаратов, ресурсов и контроллера. Они не являются независимыми подсистемами. Состояния отказа и нехватки ресурсов допустимы физически; они могут не принадлежать множеству жизнеспособности V.

Внутреннее управление порождается доступной контроллеру информацией и оплачивается внутри z. Оно может менять траекторию при неизменном законе K. NOW, U008 и X26 пока имеют разные исполнители: общего физического генератора нет. ADD задаёт исследуемые операторы и конструкции; соответствие авторской семантике не аттестовано.

Общий предмет следующего шага: действие → физический след → причинное использование следа → восстановление аппаратов, каналов и ресурсов следующего действия. Совпадение выходов недостаточно: профиль продолжения включает сроки, отказы, затраты, ресурсный остаток, отходы и сообщения. Эквивалентность относится только к объявленным вмешательствам, наблюдаемым и горизонту.

## Состав и происхождение

| Материал | Что используется | Граница |
|---|---|---|
| [Общая модель](../COMMON_MODEL_20261109/MODEL.md) | Полное состояние, профиль продолжения, цикл и V | Концептуальное сопряжение, не единая физика |
| [Проводка X26 по родителям](../X26_PUBLICATION_PARENT_LINKS_20261109/REPORT.md) | R034, R040–R042, R064, R105, R115, R120–R122, R126–R127 | Родительские результаты не складываются в доказательство целого |
| NOW RAW: `results/NOW_LONG_da72a3a_20261108_RAW/` | 3083 задачи, трассы, геометрия, расходы и расписание | REVIEW_REQUIRED сохраняется |
| [U008, закреплённый источник](https://github.com/IgorSabirov/vm-lab/blob/b919e64ad89a5afe2c395a0218895c856088c57d/experiments/now_integrated_v1/u008/u008_run.py) | Производство, ремонт, обмен, функция и ещё одно сообщение | Не воспроизводство полного аппарата |
| X26 RAW: `results/X26_V3_MAIN_54f8e7d6_20261109_RAW/` | 417 исходных файлов, включая 156 NPZ | Внешние загрузчики и резервуар; нет вывода из ADD |
| [Контракт U008](CYCLE_CONTRACT_U008_v0.1.md) | Уточнение по фактическому коду и недостающее звено | Спецификация и статическое чтение, без нового численного результата |
| [Публикация ВМ](PUBLICATION.md) | Исходники, входы, результаты, журналы и квитанции | Только научная рабочая область, полный перечень пропусков |

Опорные коммиты: общая модель `771b71a85473aeeeb99a37e57d3c78091dcde1e9`; расширенная проводка `e8f7aa30bcb57e432d414c282f1c3e9d19fbf9a7`; NOW RAW `b85fca0252c74effdce4a2adfa7a8cf5adde01b0`; X26 RAW `bce1383e2e3e2abb1c3cf362a28353e2a4670918`; U008 `b919e64ad89a5afe2c395a0218895c856088c57d`.

## Следующий научный шаг

1. Сохранить имеющиеся материалы ВМ, без повторного расчёта.
2. Доработать единственный контракт U008: физическое происхождение и чтение шаблона, постфункциональное состояние аппаратов, подготовка следующего носителя. Недостающие переходы должны стать явными изменениями модели перед запуском.
3. Сначала проверить причинное влияние конкретного следа при сопоставимых исходных ресурсах. Затем отдельно проверять восстановление условий следующего цикла. Успешная передача сама по себе последнего не доказывает.
4. X26 D01–D03 остаются анализом уже сохранённых матриц, загрузочного спада и движущегося проектора. Внутри загрузки полные временные ряды матриц не сохранены: не достраивать их из нескольких конечных состояний.

L04 получает конкретную проверяемую связь «шаблон → разрешение ремонта»; L06 — явный разрыв воспроизводства условий; L07 — различение передачи значения и передачи способности. Все три открыты. L01/L02/L09 о происхождении основания и пространства-времени остаются самостоятельными задачами; L10 не закрыта. U001 — RESOLVED_WITHIN_DECLARED_FIXTURE; U008 — ANSWERED_WITHIN_DECLARED_CLASS; U009 — открытый вопрос о спонтанном нарушении симметрии ADD. Ограничение авторской семантики ADD учитывается отдельно от U009. Связь с Я/Мыслью — исследовательская постановка, не результат о субъекте.



## Blob cd342b3c89b414f9be156624729dc336b8f24307

Paths:
- `analysis/NOW_U008_NEIGHBOR_SYNTHESIS_20261109/README.md`

### Verbatim content

# Синтез отзывов NOW / U008, 9 ноября 2026

Основной документ: [SYNTHESIS.md](SYNTHESIS.md).

Исходные отзывы: [S1](sources/S1.md), [S2](sources/S2.md), [S3](sources/S3.txt).
[Источники](SOURCE_INDEX.json), [арифметическая проверка](CHECKS.json),
[скрипт](verify_neighbor_synthesis.py). Новые вычислительные опыты не запускались.

## Воспроизведение арифметики

В локальном clone vm-lab получить refs, указанные в SOURCE_INDEX.json, затем:

```bash
mkdir -p /tmp/now-neighbor-inputs
git show b85fca0252c74effdce4a2adfa7a8cf5adde01b0:results/NOW_LONG_da72a3a_20261108_RAW/main_output/FOUR_CANDIDATE_RETURN.json > /tmp/now-neighbor-inputs/four.json
git show b85fca0252c74effdce4a2adfa7a8cf5adde01b0:results/NOW_LONG_da72a3a_20261108_RAW/main_output/rows/001318.json > /tmp/now-neighbor-inputs/row1318.json
git show b919e64ad89a5afe2c395a0218895c856088c57d:analysis/U008_CAUSAL_20261109/SUMMARY.json > /tmp/now-neighbor-inputs/SUMMARY.json
git show b919e64ad89a5afe2c395a0218895c856088c57d:experiments/now_integrated_v1/u008/PROTOCOL.json > /tmp/now-neighbor-inputs/PROTOCOL.json
python3 analysis/NOW_U008_NEIGHBOR_SYNTHESIS_20261109/verify_neighbor_synthesis.py --inputs /tmp/now-neighbor-inputs --output /tmp/now-neighbor-checks.json
```

Скрипт импортирует только стандартную библиотеку, читает JSON и пересчитывает агрегаты.
Локальные байтовые хеши в CHECKS отражают полученные через подключение текстовые
копии; канонические JSON-хеши в SOURCE_INDEX позволяют проверить входы независимо
от конечного перевода строки. Численные результаты должны совпасть.



## Blob 2d79d2360b4d71f9e81b8ada2859fa0a75a54fda

Paths:
- `analysis/R131_CONNES_ADD_20261119/neighbor_review/README.md`

### Verbatim content

# R131. Что геометрия кольца позволяет предсказать о его продолжении

Разбор отзывов от 19 ноября 2026 г. Соседи поставили проверяемый вопрос к нашему выбору наблюдаемых. Если в кольце известны все занятые вершины и все парные корреляции сортов частиц, определяют ли эти данные длину через два шага R130? **Ответ отрицательный даже при одновременном знании обоих наборов данных.** Ни один из отзывов не даёт опровержения спектральной геометрии Конна. Выбор наблюдаемых и закона движения кольца сделан в R130/R131. [Исходная карточка и первый свидетель](../REPORT.md) · [Исполняемый разбор](verify.py) · [Данные всех четырёх пар](CHECKS.json)

## Два отзыва и проверка на именованном операторе

Первый автор независимо восстановил статические числа R131 и предложил пару длины 6, на которой совпадает вся геометрия занятости. Второй автор пересчитал для неё динамику вручную и получил другие конечные длины. Мы применили к обеим парам опубликованный шаг $F=QI_2$ при $\varepsilon=(+1,-1)$, с обходом кольца b→a и начальным возбуждением только первого канала. Для каждого перехода проверены баланс длины и восстановление **именованного** состояния обратным шагом. Ниже $V$ указывает занятые вершины, $\Delta$ — лапласиан однородного кольца. Столбец «след» даёт $\operatorname{Tr}(V\Delta V\Delta V\Delta^2)$ в момент 0. [Правила R130](../../ADD_NEIGHBOR_SYNTHESIS_20261117/REPORT.md) · [Движок](../../ADD_NEIGHBOR_SYNTHESIS_20261117/verify.py)

| Начальные слова в порядке A / B | Заняты те же вершины | Расхождений среди парных счётчиков | След A / B | Длины A | Длины B |
|---|---|---:|---:|---|---|
| Исходный R131 · `00012021` / `00100212` | Нет | 0 из 72 | 184 / 186 | 8 → 7 → 7 | 8 → 7 → 8 |
| Предложение соседей · `001122` / `001221` | Да | 27 из 54 | 232 / 232 | 6 → 5 → 4 | 6 → 5 → 5 |
| Более короткая пара · `01122` / `01221` | Да | 16 из 45 | 232 / 232 | 5 → 4 → 3 | 5 → 4 → 4 |
| Совместная проверка · `01110212` / `01120211` | Да | 0 из 72 | 324 / 324 | 8 → 7 → 8 | 8 → 7 → 7 |

**Что поправил второй автор.** Траектории шестизначных слов имеют вид `001122 → 01122 → 1122` и `001221 → 01230 → 13020`. Перед вторым шагом у обоих колец есть одно слияние. Расщепление есть только у второго. Отсюда получаются 4 и 5. Первый автор предполагал 5 или 6, засчитав расщепление и первому слову. Обе геометрии занятости совпадают по каждой вершине, поэтому одинаковы следы *всех* слов в $V,\Delta$. Порядок сортов уже виден на соседних вершинах через $C_{11}(1)=1,0$ или через одну вершину по $C_{12}(2)=2,1$. Утверждение о минимальности длины 6 зависит от ограничения на пустые места. При одном обязательном пустом месте и хотя бы двух частицах каждого сорта уже годится длина 5, наименьшая по числу требуемых мест. При двух обязательных пустых местах наименьшая длина равна 6.

**Что добавляет четвёртая строка.** В обоих словах заняты в точности вершины $1,2,3,5,6,7$ при нумерации с нуля. Любое измерение только занятости одинаково даже при фиксированном начале отсчёта. Все ориентированные парные числа для трёх меток на каждом из восьми сдвигов тоже совпадают. В обоих словах по две занятые тройки подряд. Однако блок из трёх меток `111` встречается один раз в A и ни разу в B. После первого шага получаются `1110032` и `1120310`. В каждом доступно по одному расщеплению, во втором дополнительно доступно слияние. Различие длин на следующем шаге следует прямо из этого баланса. Поворот или отражение одного слова в другое невозможны.

Для этой **совместной** проверки установлен минимум 8 в объявленной области. Перебраны все слова из $\{0,1,2\}$ с хотя бы одним нулём и хотя бы двумя единицами и хотя бы двумя двойками. На длинах 5, 6 и 7 это соответственно 30, 210 и 980 слов. В каждой группе с одинаковой занятостью по вершинам и одинаковыми парными числами значение $L(2)$ единственно. При длинах меньше 5 подходящих слов нет. На длине 8 предъявлена конкретная пара. Этот результат относится к указанному алфавиту и прогнозу на два шага. Общая достаточность троек остаётся открытой. Её можно проверить без выбора физической интерпретации. Для выбранного набора наблюдаемых $O$ необходимо и достаточно, чтобы из $O(x)=O(y)$ во всей объявленной области следовало $L(F^2x)=L(F^2y)$. Одной пары с разными длинами достаточно, чтобы исключить этот $O$.

## Какие операторы в предложении соседей действительно работают

На начальном кольце положим $P_s(i,i)=1_{w_i=s}$ и выберем пространственный сдвиг $S_{ij}=1$ при $j=i+1\pmod L$. Тогда

$$
C_{st}(d)=\sum_i 1_{w_i=s}1_{w_{i+d}=t}
=\operatorname{Tr}(P_s S^dP_t S^{-d}).
$$

Для тройки на позициях $i,i+d,i+d+e$ след равен $\operatorname{Tr}(P_s S^dP_t S^e P_u S^{-(d+e)})$. В проверке все парные следы посчитаны целочисленными матрицами и отдельно прямым счётом. След с тремя $P_1$ при $d=e=1$ различает четвёртую пару. Стирание сортов и все циклические сдвиги и отражения сохраняют исходный след занятости каждого слова. Формулировка «любой якорь снимет неразличимость» слишком сильна. Знание занятости любой выбранной вершины обеих конфигураций четвёртой пары даёт один и тот же ответ. Знание сорта в конкретном месте может их различить, например в вершине 3.

* **Проекторы сортов.** На входных словах $P_0+P_1+P_2=I$. После взаимодействия появляется метка 3 с двумя битами первого канала. Для всего C1 нужны четыре локальные метки, для C2 — шестнадцать. При фиксированном слове представление $f(i,s)\mapsto f(i,w_i)$ алгебры функций на «вершина × метка» имеет ядро. Его образ — диагональные функции на вершинах. Чтобы представлять независимые внутренние степени свободы, требуется задать большее пространство и представление на нём.
* **Направленные рёбра.** Возьмём базис реальных рёбер $i\to i+1$ вдоль b→a. Левый проектор $P_s^L$ выбирает сорт в начале ребра, правый $P_t^R$ в конце. По следу их произведения получаем ровно $C_{st}(1)$. Уже этот оператор различает шестизначную пару при $s=t=1$. На совместной паре все такие следы равны. Перенумерация четырёх битов $R$ сохраняет имена вершин и меняет метки концов известных рёбер по одной перестановке. Это проверка рёберного бимодуля функций. Для отождествления его с исчислением $\Omega^1_D$, задания вещественной структуры $J$ и связи портов с $D$ нужна дополнительная конструкция. В двунаправленном пополнении матрица инцидентности даёт $B^*B=2\Delta$ при единичных весах. [Маджид, §§2–3](https://doi.org/10.4171/JNCG/570)
* **Обращение шага.** Для четырёхбитного кода $R$ читает биты в обратном порядке, в частности $1\leftrightarrow8$, $2\leftrightarrow4$ и $3\leftrightarrow12$. Для полного $F$ при объявленной хиральности обращение задаёт $T=I_2R$. На одном узле с меткой 3 получаются $RFR(3)=(3,0)$ и $TFT(3)=F^{-1}(3)=(1,2)$. Следовательно, предложенное в отзыве $U_R U_F U_R=U_F^*$ нарушается уже здесь. Изменение длины допускает унитарную перестановку на общем пространстве конфигураций. Между мгновенными пространствами вершин разных размерностей унитарной биекции нет. Пространственный сдвиг $S$, полный шаг $F$ и оператор Дирака $D$ выполняют три разные операции. [Алгебра R130](../../ADD_NEIGHBOR_SYNTHESIS_20261117/REPORT.md)

## Возврат, энтропия и внутренний наблюдатель

Для биекции на счётном пространстве конфигураций $\Gamma$ с мерой счёта оператор $U_F\delta_x=\delta_{Fx}$ даёт $\langle\delta_x,U_F^t\delta_x\rangle=1_{F^tx=x}$. На цикле периода $p$ спектральная мера такого вектора равномерно распределена на корнях степени $p$ из единицы. На бесконечной орбите действует двусторонний сдвиг, у базисного вектора равномерная мера на единичной окружности. Во всей модели могут одновременно присутствовать орбиты обоих типов. Для утверждения о конкретном старте нужны его орбита или его спектральная мера. В R057 аналогичную роль играет выбор входа и измерения для сжатой спектральной меры другого оператора. [R057](../../NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.md#r057)

Число **194** в прежнем расчёте — размер парной матрицы с 2424 переходами, считающей тихие **слова разной длины** в варианте FIG2A_BITS_ONLY. Приписывать R130 конечное инвариантное множество из 194 физических состояний оснований нет. Для активного кольца $L=3$ установлена периодичность слова. Точный возврат имён требует собственной проверки. На конечной орбите всякая неубывающая функция постоянна. При неограниченном росте размера этот аргумент отпадает, но из одного факта ухода с прежнего размера производство энтропии не следует. [Расчёт тихих слов](../../ADD_DICHOTOMY_AUDIT_20261108/CONTINUATION_REPORT.md#quiet-class) · [Активное кольцо](../../ADD_NEIGHBOR_SYNTHESIS_20261117/REPORT.md)

Для конкретного ответа на вопрос об алгебре и мере возьмём классические диагональные наблюдаемые на конфигурациях и выберем до эволюции равновероятную смесь двух слов четвёртой пары. Энтропия Шеннона полного распределения равна $\ln 2$ на каждом шаге благодаря обратимости. Наблюдатель, измеряющий только длину, видит распределения $\{8:1\}$, $\{7:1\}$, затем $\{7:1/2,8:1/2\}$. Его энтропия равна $0,0,\ln 2$. Это пример для одной меры и трёх моментов. Для типичной стрелы C2 нужны мера и закон вдоль семейства траекторий. Для R128/X27 и U008 возникает отдельный вопрос, какой внутренний аппарат считывает тройку и меняет следующее действие при замене её содержания. Здесь тройку считывает внешний вычислитель. [Контракт причинного чтения](../../../decisions/D003.md)

## Кто из авторов пяти направлений действительно обращался к Конну

| Направление | Что устанавливает первоисточник | Что переносится в наш проект |
|---|---|---|
| ADD · Арриги, Довек, Дюрбек | В статье о стреле времени задан обратимый графовый шаг. У Арриги, Несме и Форе есть отдельная работа о квантовом блуждании и уравнении Дирака. Прямое применение метода Конна к этой ADD в этих работах не обнаружено. [ADD](https://arxiv.org/abs/2306.07121) · [Квантовое блуждание](https://arxiv.org/abs/1307.3524) | Наш вклад состоит в проверке того, какие равновременные данные позволяют прогнозировать шаг собственного оператора R130. |
| CCC Пенроуза | Пенроуз и Матильда Марколли **сами применяют** θ-деформацию Конна–Ланди к твисторному пространству в предложении 2.8. В предложении 4.4 построена совместимая деформация склейки. В этой конструкции лоренцево пространство-время остаётся классическим. Отдельная работа Манина и Марколли рассматривает алгебро-геометрические модели перехода между эонами. [Твисторы, препринт 2020, журнал 2021](https://doi.org/10.1093/qmath/haab024) · [Манин–Марколли](https://arxiv.org/abs/1402.2158) | Это прямой авторский контакт с методом Конна. Переход от склейки твисторов к физическим данным на границе эонов CCC остаётся отдельной задачей. |
| CCC+TL · Гупта, Самарас | Авторы считают нуклеосинтез при совместном масштабировании расширения и скоростей реакций. В проверенной статье применение геометрии Конна не обнаружено. [Статья о BBN](https://doi.org/10.3390/universe12070193) | Для PRIMAT/LINX нужны история температуры, темп расширения и физические скорости реакций. Спектральное число кольца их пока не задаёт. |
| BH1 · Claude / Anthropic | В рукописи исследован фазовый переход слабосвязанной $\mathcal N=4$ суперсимметричной калибровочной теории на сфере. Исследователь Хунбинь Чэнь инициировал поиск задач и организовал работу агентов. Прямое применение Конна в исследованном расчёте не обнаружено. [Рукопись](https://hexagonmath.org/pdf/2611.00175v1) · [Описание исследования](https://www.anthropic.com/research/claude-black-hole-physics) | Фон $S^1_\beta\times S^3_R$ позволяет сравнивать конкретные тепловые операторы. При заданной статистической сумме $S=(1-\beta\partial_\beta)\ln Z$ при фиксированном $R$. Спектральное действие уже считали на таком фоне. Отождествление с энтропией фаз BH1 или на переходе эонов требует своего состояния и действия. [Действие на сфере](https://arxiv.org/abs/0812.0165) · [Энтропия фермионного KMS-состояния](https://arxiv.org/abs/1809.02944) |
| Чистая теория Янга–Миллса · пакет OpenAI | В пакете 28 октября 2026 г. исходная конструкция — решётка Вильсона. По заключению группы проверки этот пакет оставляет открытыми массовую щель и единственность предела бесконечного объёма. Применение Конна авторами пакета не установлено. У Чамседдина и Конна член Янга–Миллса получается в разложении спектрального действия. [Пакет](https://github.com/yang-mills-group/OpenAI-YM-20261028) · [Заключение группы](https://github.com/yang-mills-group/YM) · [Спектральное действие](https://arxiv.org/abs/hep-th/9606001) | Общий объект для сопоставления — калибровочное действие. В нашем контроле на малой сфере $v_c=d\ln(T_cR)/d\ln R\simeq11\lambda_{\rm std}^2/(576\pi^4)>0$. Схема вычитания и предел Венециано задают разные условия. Согласованная замена нормировки связи сохраняет этот знак. Здесь $\beta_{\rm RG}$ описывает бег связи, а $\beta=1/T$ — обратную температуру. [Вывод и соглашения](../../BH1_YANG_MILLS_COMPARISON_20261119/ENTROPY_REVIEW.md) |

**Где появляется Стандартная модель.** У Стандартной модели физики частиц нет единого руководителя. В спектральной программе исходная линия связана с Конном и Лоттом, принцип спектрального действия — с Чамседдином и Конном, а модель с нейтринным смешиванием и гравитацией — с Чамседдином, Конном и Марколли. На произведении четырёхмерной спиновой геометрии и конечной внутренней геометрии задаются алгебра $\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)$, её представление на фермионах и конечный оператор Дирака с матрицами смешивания. Внутренние флуктуации порождают калибровочные поля и поле Хиггса. Бозонное спектральное действие вместе с фермионным членом даёт лагранжиан при условиях модели. Авторы явно вводят число поколений $N=3$ как исходное данное в замечании 2.10. У R130 пока нет вывода такой алгебры, представления, зарядов или матриц масс из динамики кольца. [Конн–Лотт](https://doi.org/10.1016/0920-5632(91)90120-4) · [Чамседдин–Конн–Марколли, §§2–4](https://www.math.fsu.edu/~marcolli/SMpaper.pdf)

Есть и конкретная физическая критика. Ранний расчёт спектральной модели давал массу Хиггса около 170 ГэВ, измеренное значение около 125 ГэВ. Чамседдин и Конн в 2012 г. учли ранее опущенное вещественное скалярное поле и показали, как оно меняет эволюцию связей и это предсказание. Именно здесь можно указать проверку конкретной версии экспериментом. Свидетели R131 проверяют другой прогноз — длину кольца через два шага. Для дальнейшего сопоставления космологии имеется работа Марколли и Пьерпаоли о космологических следствиях спектральной модели. Само соавторство Марколли с Конном в арифметической статье *Fun with F1* несёт меньше информации о физике этих связей. [Измерение ATLAS и CMS](https://home.cern/lhc-experiments-join-forces-to-zoom-in-on-the-higgs-boson/) · [Пересмотр предсказания Хиггса](https://arxiv.org/abs/1208.1030) · [Космология спектральной модели](https://arxiv.org/abs/0908.3683) · [Карта пяти направлений проекта](../../ADD_BH1_CCC_PENROSE_20261119/FIVE_DIRECTIONS.md)

## Проверка публикации и воспроизведение

Первый отзыв заметил повреждённые подчёркивания в текстовой копии кода. Опубликованный в R131 файл исполняется. Повтор его расчёта побайтно воспроизвёл исходный CHECKS.json. База первоначального изменения — `7ee2f7c1b3528a2ad9f7ae4b362268c96e5518c6`, коммит с результатом — `ef879cf27c92efc1eb48c847e9fa25d43f06d4d4`, слияние в main — `a5df1a4f26e127b6bbbe4dcdf1f9ef7ca1552533`. Заголовок отчёта и обеих версий карточки R131 согласованы. У исходного PR зарегистрированы успешные GitHub Checks. Они подтверждают техническое прохождение проверок. Научная приёмка остаётся за владельцем. SHA-256 присланного текста от 19 ноября — `140bf49d458339d24cb6758fb1a8fb414f77dd1c0f37765f6ee5db17483a6992`. Хеши исходного верификатора, его данных и движка записаны в новом CHECKS.json. [Исходный PR #105](https://github.com/IgorSabirov/vm-lab/pull/105) · [Проверки GitHub](https://github.com/IgorSabirov/vm-lab/actions/runs/44571320141)

Команда из корня репозитория требует Python и NumPy. Успешный `cmp` означает побайтное совпадение расчёта и сохранённых данных.

```sh
python analysis/R131_CONNES_ADD_20261119/neighbor_review/verify.py | cmp - analysis/R131_CONNES_ADD_20261119/neighbor_review/CHECKS.json
```

<a id="two-steps"></a>

## Два шага и граница исходного алфавита

В двух версиях независимого блочного шага из отзыва все 29 523 слова длины 1–9 на {0,1,2} дали ноль расхождений с формулой для длин. При сверке с именованным R130 совпали также последовательности меток после каждого из двух шагов с точностью до циклического сдвига. Третий фрагмент даёт для пары длины 24 счётчики (5,5,3,3,2) и (5,5,3,3,1), итоговые длины 23 и 24. В первичном тексте три области кода заканчиваются строкой `# Result` и исходной отметкой `execute error`; при повторе каждая область исполнялась отдельно. [Исходные три фрагмента](TWO_STEP_REVIEW.txt) · [вывод формулы и именованные свидетели](../../R132_ADD_YM_CCM_20261119/neighbor_review/DUALITY_AND_PREDICTION.md)

При известной начальной длине достаточно пяти чисел $N_{12},N_{21},N_{212},N_{121},N_{2121}$. Равенство всех сортовых троек у свидетеля даёт нижнюю границу порядка; верхнюю даёт вывод формулы. При старте из одной метки 3 длина проходит 1 → 2 → 3, а подстановка этого старта в тернарную формулу дала бы 1 → 1 → 1. Порядок шесть для горизонта в три шага остаётся гипотезой. Проекторы и циклический сдвиг считывают пять чисел. Динамический выбор внутреннего $D_F$ остаётся открытым.



---

# T09 recursive README capture — batch 2/8



## Blob 18231f9c35aa5932112dfbf00f5d634b86f6ca08

Paths:
- `analysis/R132_ADD_YM_CCM_20261119/neighbor_review/README.md`

### Verbatim content

# R132. Что сохраняется при переносе спектральной конструкции на метки ADD

20 ноября 2026 г. Повтор исходного R132 дал побайтовое совпадение с опубликованным расчётом. Новое утверждение из отзыва о невозможности вещественной структуры на 16 состояниях выдержало проверку. Другая часть отзыва, где регулярное представление размерности 28 названо минимальным исправлением, опровергается явными матрицами размерности 24. Обе размерности относятся к комплексным пространствам представления алгебры меток. [Исходный R132](../REPORT.md) · [Проверка этого разбора](check.py)

## Что именно запрещено на одной метке

Обозначим через $A$ комплексную алгебру, порождённую всеми проекторами меток $P_s$ и инволюцией обращения четырёх битов $U_R$ из R130. Обращение имеет четыре неподвижные метки и шесть пар. На каждой паре проекторы и обращение порождают матричные единицы $M_2$. Поэтому $A=\mathbb C^4\oplus M_2(\mathbb C)^{\oplus6}$. Число 28 здесь означает комплексную размерность. У исходной лево-правой алгебры Чамседдина, Конна и Марколли (CCM) размерность 28 над **вещественными** числами, у выделенной ими $A_F$ — 24 над вещественными. Эти совпадения чисел сами по себе не дают отображения алгебр.

На исходном $H=\mathbb C^{16}$ каждая простая компонента действует с кратностью один. Любая матрица, коммутирующая со всеми $P_s$, диагональна. Чтобы коммутировать и с $U_R$, её элементы должны быть постоянны на каждой из десяти орбит. Значит, коммутант совпадает с центром и равен $\mathbb C^{10}$. Условие нулевого порядка требует, чтобы $R(b)=J\pi(b)^*J^{-1}$ представляло противоположную алгебру внутри этого коммутанта. Верность исходного действия и обратимость $J$ дают верность правого действия. Коммутативный коммутант не вмещает даже одну копию $M_2$. Запрет относится к **этому представлению и полному набору проекторов**. Обычное комплексное сопряжение на $\mathbb C^{16}$, конечно, существует.

## Почему минимум равен 24 и что происходит на регулярном модуле

Используем комплексно-линейное унитальное верное представление $A$ и обычное условие нулевого порядка для вещественной структуры. Пусть $d_i=1,1,1,1,2,2,2,2,2,2$. Простой бимодуль $H_{ij}=\operatorname{Hom}(\mathbb C^{d_j},\mathbb C^{d_i})$ имеет размерность $d_i d_j$. Вещественная структура обменивает $H_{ij}$ и $H_{ji}$, поэтому их кратности совпадают. Верность требует, чтобы каждая компонента встретилась. Это стандартное бимодульное описание конечной геометрии. [Ван Сёйлеком, гл. 3](https://www.waltervansuijlekom.nl/wp-content/uploads/2024/02/ncgphysics2nd.pdf)

| Как встретилась компонента $M_2$ | Занятая размерность | Сколько разных $M_2$ покрыто |
|---|---:|---:|
| Диагональный бимодуль $(i,i)$ | 4 | 1 |
| Пара $M_2$ со скалярной компонентой в двух порядках | 4 | 1 |
| Пара двух разных $M_2$ в двух порядках | 8 | 2 |

На каждую из шести компонент $M_2$ приходится минимум четыре измерения. Нижняя граница 24 достижима даже с нетривиальным оператором Дирака. Обозначим скалярные компоненты $s_1,\ldots,s_4$, матричные $b_1,\ldots,b_6$. Выберем шесть пар $(b_1,s_1),(b_2,s_1),(b_3,s_2),(b_4,s_2),(b_5,s_3),(b_6,s_4)$ и все обратные. Двенадцать прямоугольных блоков имеют по два комплексных измерения. На них $J$ действует эрмитовым сопряжением. Каждой паре с обращёнными индексами присваиваем противоположные знаки градуировки $\gamma$. У блоков $(b_1,s_1),(b_2,s_1)$ тоже выбираем противоположные знаки.

Оба последних блока имеют одно и то же правое скалярное действие. Между ними ставим тождественную матрицу $2\times2$ в выбранных базисах, добавляем сопряжённый переход и их образы под $J$. Так получаем самосопряжённый $D\ne0$ с $[D,\pi(A)]\ne0$. Выполняются $J^2=1$, $JD=DJ$, $J\gamma=-\gamma J$, $\gamma D=-D\gamma$, $[\gamma,\pi(a)]=0$ и $[[D,\pi(a)],R(b)]=0$. В коде оба условия порядка проверены целочисленно на всех $28^2=784$ парах матричных единиц. Весовой перебор покрытий независимо даёт минимум 24. Расстановка блоков и матрица перехода здесь заданы нами. Чтобы приписать этому оператору физический смысл в ADD, нужно вывести выбор из перехода R130 или проверить предсказание, которое этим выбором определяется. У предъявленного примера форма пересечений на десяти минимальных проекторах имеет ранг 8. Её скалярно-матричный блок имеет четыре ненулевые строки с непересекающимися носителями, остальные ненулевые элементы задаются косой симметрией. Следовательно, пример не удовлетворяет требованию невырожденной двойственности Пуанкаре. Граница 24 относится к перечисленным выше условиям.

**Предложенная соседями задача на $H_F=A$ допускает точный ответ.** Если левое действие регулярное, левые кратности равны $m_i=d_i$. У каждой скалярной строки бюджета хватает ровно на один скалярный столбец. По симметрии прямоугольные скалярно-матричные пары исключены. Каждая матричная строка тогда имеет ровно один матричный столбец с кратностью один. Получается перестановка компонент внутри каждого размера, обратная самой себе. На одиночном простом бимодуле градуировка, коммутирующая с обеими сторонами, скалярна. Условие $J\gamma=-\gamma J$ тем самым исключает неподвижные точки перестановки. Остальные компоненты можно спарить, и с $D=0$ все перечисленные знаки достижимы. У разных занятых ячеек теперь различаются **оба** индекса. Условие первого порядка на левых и правых центральных проекторах зануляет все переходы между ними. Внутри ячейки нечётность зануляет $D$, поскольку градуировка там скалярна. Следовательно, для регулярного левого представления при этих условиях **непременно $D=0$**. Для канонического правого умножения заняты только диагональные ячейки, и сама противоположная градуировка невозможна. Это объясняет, почему выбор большего пространства может оставить меньше возможностей для взаимодействия.

## Сверка физических выводов

| Тезис отзыва | Результат проверки и область применимости |
|---|---|
| Что выводит CCM | Предложение 2.11 выделяет $A_F$ с точностью до автоморфизма как подалгебру максимальной размерности при требовании допустимого внедиагонального оператора между фермионным сектором и его сопряжённым в заданном бимодуле. Число поколений $N=3$ вводится отдельно. 31 вещественный параметр относится к пространству модулей, описанному в замечании 2.28. |
| Связь с Янгом–Миллсом | Флуктуации выбранного оператора дают калибровочные поля и дублет Хиггса. Член Янга–Миллса появляется в коэффициенте $a_4$ действия в четырёх измерениях. Условия получения квантового предела решётки Вильсона и массовой щели этим выводом не проверены. Шесть глобальных аддитивных инвариантов R130 сами по себе не задают локальную калибровочную симметрию или закон Гаусса. |
| Функция энтропии $h$ | Для указанного фермионного KMS-состояния равенство $S=\operatorname{Tr}h(\beta D)$ точно. В соглашениях численного примера CCM при буквальном $f=h$ получается $f_0=\ln2$ и $\alpha_2=\pi/(8\ln2)=0.5665450$. В §5.5 статьи $f_0\simeq18.45$, что даёт $\alpha_2\simeq0.0213$ на масштабе объединения. Нормировка $f=c h$ с $c\simeq26.62$ согласует это одно число. Остальные отношения моментов сохраняют проверяемое содержание. Это расхождение с конкретной нормировкой уже было в R132. |
| Масштабирование кольца | При фиксированном шаге решётки $S_L/L\to 2\int_0^1 h(2\beta\sin\pi x)\,dx$. При $\beta=1$ предел равен $1.02314227617$ нат, а значение при $L=8$ выше примерно на $1.68\cdot10^{-8}$. Поэтому на конкретной растущей орбите $L(t)\sim\sqrt{2t}$ энтропия наследует этот тренд. При $\beta\to\infty$ и фиксированном $L$ остаются две нулевые моды и $2\ln2$. Для семейства $D_0/R$ с фиксированным спектром $D_0$, включая кратности, энтропия зависит только от $TR$ при $\beta=1/T$. При изменении числа мод это предположение надо проверить заново. |
| «В каждом секторе» | В R132 доказано существование обоих знаков на прямых шагах **в одном и том же указанном секторе** $(1,1,0,0,0,0)$ при каждой фиксированной конечной $\beta\ge0$. В секторе нулевого заряда все метки пусты, длина кольца постоянна. Это контрпример к усилению. |
| Чувствительность к меткам | $D_L$ зависит только от длины. В R131 для двух начальных состояний совпали все парные счётчики и занятые позиции, но $L(2)$ составила 8 и 7. След с тремя проекторами сорта различил их с исходным сдвигом $S$. Поэтому геометрический оператор можно сохранить и обогатить **наблюдаемую**. Для самой энтропии при фиксированных $h,\beta$ чувствительность к сорту требует различающихся спектров. Общая достаточность троек для прогноза остаётся открытой. |

Числа $6$ и $12$ для нижнего блока и полного пространства представленных одноформ на ориентированном $C_6$ совпали с R132. В присланном коде цикл по 4096 состояниям складывает заглушку в переменную, которая затем не используется. Напечатанная сверка через $\ln Z+\beta\langle E\rangle$ использует ту же факторизацию по модам. В нашем контроле каждое из 4096 состояний получает собственную вероятность Гиббса из суммы **знаковых** одночастичных энергий. Прямой подсчёт $-\sum p\ln p$ даёт $6.1388672798523$ нат при $\beta=1$. [Состояния и наблюдаемые R131](../../R131_CONNES_ADD_20261119/neighbor_review/README.md) · [CCM, §§2.4, 2.7, 3.5, 4.2, 5.5](https://www.math.fsu.edu/~marcolli/SMpaper.pdf) · [Теорема о фермионной энтропии](https://arxiv.org/abs/1809.02944)

## Другие связи проекта

В BH1 $v_c\simeq1.96\cdot10^{-6}$ — локальный логарифмический наклон **линии сосуществования** в слабосвязанном примере при $\lambda_{\rm std}=0.1$. Его обратная величина даёт масштаб линейной экстраполяции при постоянном наклоне. Чтобы определить пересечение фазовой границы, нужны также наклон адиабаты $v_S$, начальное смещение и их изменение вдоль траектории. Для L09 ещё требуется сопоставить время KMS-эволюции с физическим шагом $F$ кольца. Для R076 тип 2 требует показать корректирующее действие относительно базового режима. Само расширение пространства состояний такого действия не устанавливает. R077/R078 полезны как разграничение направленной траектории, ансамбля и требования вечной монотонности. Число поколений из сокращения аномалий при тиражировании одного и того же поколения также не выводится. [Контроль BH1](../../BH1_YANG_MILLS_COMPARISON_20261119/ENTROPY_REVIEW.md) · [Реестр и критерий R076](../../NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.md#r076)

**Открытая физическая проверка.** На одних лишь 16 метках препятствие известно точно. На других бимодулях той же алгебры имеется пространство для взаимодействия уже в размерности 24. Что выбирает бимодуль или наблюдаемую в самом R130? Проверяемая связь возникнет, если правило этого выбора удастся сформулировать до просмотра следующего шага и оно предскажет, какие конфигурации разойдутся. До этого результат о 24 измерениях характеризует конкретную математическую возможность.

## Воспроизведение

Из каталога этого разбора выполнить `python check.py` с NumPy и SciPy. Первые две строки вывода дают 24 и (24, 784, 8). Вторая проверка использует только целочисленные матрицы. Из родительского каталога R132 команда `python verify.py` воспроизводит исходный `CHECKS.json` с SHA-256 `950d318bcf6dcbe24aeceeb9468a8a71173d1f2a55715bcdd600235bc2fd4620`.



## Blob c8e478456e14608054187b9fc3b6307f61058b4c

Paths:
- `analysis/R135_PHYSICAL_SECTOR_X_20261120/full_run/README.md`

### Verbatim content

# R135. Проект полного физического прогона сектора X

**Редакция 1.0 от 20 ноября 2026. Статус — проект к разработке. Физический запуск по этой редакции не производился.** Основной трекер остаётся открытым до рассмотрения научного результата. [Задача #155](https://github.com/IgorSabirov/vm-lab/issues/155) · [рабочие пакеты и зависимости](PLAN.json) · [технические задания на разработку](DEVELOPMENT.md) · [исполнение, ресурсы и приёмка](EXECUTION.md).

[Программные компоненты P0–P10 и исполнимый реестр P0](software/README.md).

## Что должен установить полный прогон

Для каждой заранее определённой реализации X провести одну и ту же физическую историю от начального состояния через конфайнмент, теплообмен и распад остатка до D/H, гелия и CMB. На этой истории проверить четыре утверждения.

1. Графовый порядок, обнаруженный в R131–R134, предсказывает измеримый отклик в независимо приготовленных состояниях. Указать носитель, наблюдаемую, единицы, подготовку и независимое предсказание.
2. Около перехода конкретная мода имеет измеримое физическое время релаксации. Определить, связано ли её запаздывание с движением фазовой границы и превращением объёма. Для каждого из этих утверждений нужен свой результат.
3. За одно и за десять начальных хаббловских времён вычислить новую фазовую долю, объём и размеры старых карманов, подписанные потоки энергии и то, куда попал остаток энергии.
4. Передать полученную историю и неопределённости в PRIMAT, LINX и CLASS. Сопоставить рассчитанные наблюдаемые с независимо замороженными данными. Обозначить область совместимости, исключения и предел разрешения.

Конечный объект — один ряд на гипотезу, тепловую ветвь и физическую точку с идентификаторами входов, временем события, прогнозом, ошибкой, наблюдательной оценкой и областью вывода. К ряду приложены сырые данные либо проверяемый архив, временная история и код. Полнота устанавливается по покрытию матрицы и наличию этих свидетельств. Прохождение CI, выполнение одного solver или совпадение четырёхконтактного числа имеют собственные значения в отчёте.

## Что проверяется совместно

| Линия | Что она поставляет | Отдельный тест |
|---|---|---|
| R130 / R131 | Именованные траектории и пары с известным расхождением будущих длин | Зарегистрированный закон предсказывает ответ на новых подготовках с совпадающими простыми статистиками |
| R132 / Конн | Концевые действия на ребре, ориентированные проекторы и спектральные наблюдаемые | Предсказание переносится на другую реализацию с явным отображением операторов и физических единиц |
| R133 | Независимость голономии от согласованной смены промежуточной рамки | Проверить базис, подразделение звена, объём и дискретизацию до интерпретации различий |
| R134 | Неопределённость совместного ответа по двум одиночным каналам | Сравнить полное взаимодействие и сумму одиночных операторов на одинаковом состоянии, затем вычислить оба космологических отклика |
| Независимая SU(3) и BH1 | Реальные пространственные поля, уравнение состояния, фазовая кинетика и тепловые истории | Проверить перенос графового предсказания, реальное время, переход и допустимость истории по BBN/CMB |

**Две реализации.** В X-A граф претендует на роль физического носителя. Эта гипотеза требует энергии, меры, реальных часов и сопряжения с излучением. В X-B собственной микрофизикой служит чистая скрытая SU(3), а графовая величина проверяется как кандидат в наблюдаемый маркер. Измерение и космология SU(3) могут выполняться независимо от успеха графовой гипотезы. Даже точное совпадение маркеров не определяет размерную энергию контакта. [Генеалогия и исходные свидетельства](../REPORT.md#lineage) · [что уже измерено на словах](../run_design/preflight/README.md).

**Две истории теплообмена для каждой реализации.** В изолированной ветви во время перехода $Q_{X\to j}=0$, а после него возможны распады. В обменной ветви источники включены с начала эволюции. Обратимое сохранение $s_Xa^3$ — специальный предел изолированной ветви. Для диссипации ведётся баланс произведённой энтропии. Энергия и температурные отношения из одной ветви не служат начальными условиями другой без независимого основания.

## Порядок работ

| № | Работа | Что передаётся дальше |
|---|---|---|
| P0 | Заморозить гипотезы, независимые подготовки, критерии, выборки и наблюдательные данные | Паспорт версий модели, осей сетки, независимых данных и правил решения |
| P1 · G3/G6a | Получить абсолютный масштаб либо объявить внешний диапазон. Собрать EOS, выбрать начало истории и область её применимости | Таблицы термодинамики с ковариациями или огибающими систематик, паспорт размерной калибровки |
| P2 · T1/T2 | Разработать физическое отображение графа, закон энергии, меру и наблюдаемую | Оператор, предсказание на отложенной подготовке или обоснованный отрицательный результат для конкретного кандидата |
| P3 · G4 | Получить или сгенерировать независимые Wilson SU(3)-цепи, охарактеризовать ошибки, выполнить основное отложенное измерение | Ансамбли и измеренный четырёхточечный кумулянт с полным статистическим отчётом |
| P4 · T1/G4 | Сопоставить подготовки, получить реальновременной отклик и часы для каждой применимой реализации | Тест отображения, $H\tau_q(T)$, погрешность и протокол влияния $q$ на фазовую границу |
| P5 · G5 | Получить барьер, префактор, трение стенок, перенос тепла и эволюцию старофазных карманов | Функции для общего интегратора с областью температур и оценкой ошибок |
| P6 · T3 | Разработать порталы, операторы столкновений, спектр и каналы распада остатка | Консервативные источники, обратные реакции, ширины и матричные элементы с происхождением коэффициентов |
| P7 · G5/G6b | Решить расширение, превращение, перенос и остаток совместно в обеих тепловых ветвях | $f(t),H(t),T_X,T_\gamma$, спектры, $Q_j(t)$, остаток, окна перколяции и запаздывания |
| P8 · T3/G6b | Построить входы обоих BBN-решателей для четырёх углов и аддитивного сравнения. Согласовать нейтринные спектры и слабые скорости | Пять самосогласованных историй и таблицы ставок с индивидуальными хешами |
| P9 · G6b | Провести PRIMAT/LINX, CLASS и оценку правдоподобия для объявленных данных | D/H, $Y_p$, $\eta$, $N_{\rm eff}$, спектры, ошибки, остаток смешанного отклика и область параметров |
| P10 | Свести строки обеих реализаций, обеих тепловых ветвей и графово-физического сопоставления | Итоговая матрица, научный вывод по каждой гипотезе, архив и независимое воспроизведение |

Разработка P1, P2 и P3 может идти параллельно. Проектирование портала можно начать сразу после выбора кандидатов в P0. Кинетика P5 и портальные источники P6 входят **в одну** задачу P7: например, отвод теплоты меняет температуру у стенки и скорость пузыря, а скорость пузыря меняет площадь источника. Отдельное последовательное интегрирование допустимо после численной проверки малости обратного влияния. Для утверждения о роли $q$ в застревании входом P7 становится и результат P4. [Точные зависимости по типу утверждения](PLAN.json).

## Что считается исходом

- Измеренная различимость, её отсутствие в заранее объявленной полосе и результат с недостаточной точностью получают разные записи. Оценка при принятом внешнем масштабе или портале считается условной для этой модели.
- Отрицательный исход конкретной реализации может завершить её ветвь досрочно. Нужны зарегистрированный необходимый признак, проверяемое доказательство либо данные с достаточной мощностью и независимое воспроизведение. Указать потомкам, какое необходимое условие опровергнуто. Другие реализации продолжаются.
- Недостающая EOS, некалиброванные часы, недоступный ансамбль, неподтверждённая возможность backend или нехватка разрешения возвращают работу в разработку либо оставляют явно ограниченный вывод. Прочерк, нулевой поток из-за отсутствующего кода и технический сбой физического исключения не дают.
- К приемке **полного прогона** представляются все заранее включённые области. У каждой есть физическая цепочка до наблюдений либо доказанное применимое основание досрочного отрицательного завершения. Пока отдельная обязательная область имеет статус открытого входа, сдаётся частичный результат с названием этой области. Решение о научной приёмке принадлежит владельцу проекта.



## Blob 28a33719d2cf5fde59e7d8cf6470cfcba824e038

Paths:
- `analysis/R135_PHYSICAL_SECTOR_X_20261120/full_run/software/README.md`

### Verbatim content

# R135. Программная реализация полного прогона

[Постановка опыта](../README.md) · [физические задания](../DEVELOPMENT.md) · [научная приёмка](../EXECUTION.md) · [имена 37 конечных файлов и зависимости P0–P10](../PLAN.json) · [трекер #155](https://github.com/IgorSabirov/vm-lab/issues/155).

Проверен код основной ветви на [987667fb](https://github.com/IgorSabirov/vm-lab/tree/987667fb5d5f054c4881af4bf091c45c4755f98f) и фактический исполнитель BBN на [d503ee0f](https://github.com/IgorSabirov/vm-lab/tree/d503ee0f1f89c99c8560803dc46277d544ef15ba/reproductions/BBN_COSMO_20261120/runtime). У этапа две независимые отметки готовности. Первая говорит, умеет ли программа решать задачу и проверен ли её численный результат. Вторая фиксирует происхождение и достаточность физических входов. Расчёт на произвольно назначенной скорости может пройти первую проверку и остаться условной моделью по второй.

## Ведомость для разработки

| Этап и компонент | Что переиспользовать | Какое ПО сдать | Испытание при передаче следующему этапу |
|---|---|---|---|
| **P0. Реестр моделей, точек, данных** | Перечни ветвей и утверждений из PLAN, общие конвенции проекта для хешей | [Поставлен CLI заморозки](p0_register.py), исходные записи и проверяемый снимок. Добавлены четыре опубликованные подготовки X-B с расчётом координат и проверенный пакет Planck PR3 | Повтор даёт те же SHA. Дубликат ID, неизвестная модель, некорректная физическая точка или изменённый файл отклоняются. Две опубликованные BBN-статистики и пакет Planck зафиксированы. Три компонента Planck и общий контроль ΛCDM воспроизведены |
| **P1. Сборщик EOS и валидатор** | [Контроли тепловых ветвей](../../../BH1_YANG_MILLS_COMPARISON_20261119/check_thermal_sectors.py) и [две нормировки](../../run_design/preflight/README.md). Они дают проверочные точки для нового импортёра | Импорт таблиц и единиц, provenance, согласование перекрывающихся температурных интервалов, фаз и нуля давления. Согласованные интерполянты $p,s,\rho$ с ошибками и режимом за пределами таблицы. Отдельно сборка начальных данных и шкалы для каждой модели | На гладком участке $dp/dT$ совместимо с $s$ в перенесённой ошибке, $\rho=Ts-p$ и $s>0$. У перехода сравнить давления и скачок с ошибками, не дифференцировать через скачок. Несогласованная склейка, смешение латентной теплоты и абсолютной плотности разных ветвей или выход за диапазон дают диагностируемый отказ |
| **P2. Исполнитель графовой модели** | [Именованный движок R130](../../../ADD_NEIGHBOR_SYNTHESIS_20261117/verify.py), [конечная модель энергии](../../../HX_ADD_CONTACT_MODEL_20261120/verify.py), [орбиты и спектры](../../run_design/preflight/measure.py) | Загрузчик версии закона и операторов, код применения к именованным состояниям, матрица наблюдаемых для всех достижимых меток, независимая калибровка единиц, расчёт прогноза до раскрытия проверки | На конечном пространстве проверить энергию/баланс, устойчивость к допустимой смене представления, полноту карты включая 3. Неполная карта возвращает потерю покрытия. Указывать физическое основание и ошибку прогноза для новых подготовок |
| **P3. Независимые SU(3)-цепи и анализ** | [Подсчёт 81 типа окон](../../run_design/measure_field.py) из готового комплексного поля и [точечная оценка кумулянта](../../run_design/cumulants.py) по одной страте | Два входа данных — импорт пригодного архива или интеграция проверенного Wilson-генератора. Нужны I/O связей, тепловая петля и плакетка, состояния PRNG, сохранение и возобновление, контроль единиц выборки. Анализатор цепей выполняет прогрев, оценку автокорреляции, ESS, стратификацию, блочный bootstrap и учёт покрытия | Gauge-тест на исходных связях, совпадение плакетки с независимым ориентиром в ошибке, горячие/холодные старты и воспроизводимый checkpoint. На отложенных физических цепях показать пригодность статистики, ошибки, влияние объёма, шага и масок. Несмешанную цепь сохранять с явной пометкой |
| **P4. Реальное время и релаксация** | Функция glauber_relaxation из конечной модели проверяет спектр заданного генератора в модельных единицах | Интерфейс физического генератора/измеренной спектральной функции; подготовка и малое возмущение; расчёт коррелятора, времён и доверительного интервала по фазам. Отдельный режим двухвременного отклика для нестационарной истории | Восстановить известное затухание и отличить его от объёмного переключения. На физических данных проверить амплитуду возмущения, размер, окно fit и хвост. Для $H\tau$ требовать физическую единицу и перекрытие с указанной модой |
| **P5. Нуклеация, стенки, теплоотвод** | [Равновесный эталон](../../REPORT.md#thermal) и [Gate C](../../../BH1_SU3_RELAXATION_GATE_20261120/verify.py) дают отдельные пределы сравнения | Решатель критического профиля и действия либо импорт независимого результата; отдельный модуль префактора; интерфейс стенки с трением, перенос тепла, стадии роста и сжатия карманов. Поставить функции, которые P7 может повторно вызывать при текущем состоянии | В тонкостенном пределе воспроизвести аналитические $S_3,R_c$, проверить шаг и радиус области. Проверить потоки энергии/импульса по обе стороны стенки. При отсутствии динамического множителя табулировать область неопределённости скорости |
| **P6. Амплитуды, столкновения и распады** | [Паспорт нейтринного сопряжения](../../../NEUTRINO_GW_ARCHITECTURE_20261118/NEUTRINO_KINETIC_BRIDGE.json) задаёт нужные выходы. Модель пяти углов проверяет только арифметику смешанного эффекта | Модельные реализации матричных элементов по фазам, фазовые интегралы прямых и обратных процессов, энергетические моменты $Q_j$, таблица ширин и разветвлений, столкновения продуктов распада и обработка стабильного остатка | При общем равновесии чистый перенос исчезает. Проверить пороги, симметрии, знаки, законы сохранения и сумму ветвлений открытых каналов. Для полной и аддитивной моделей применять операторы к одному состоянию, предъявлять происхождение размерных коэффициентов |
| **P7. Совместный интегратор** | Изолированная обратимая смешанная фаза проверяет один предел, предшествующий BBN-прогон — пример внешнего источника | Вектор состояния для расширения, фаз, карманов, температур, распределений и остатка; сопряжение P5/P6, обработка событий и повторного нагрева, независимые истории пяти углов, перенос неопределённостей. Интегрировать по времени при немонотонном $T_\gamma$ | Восстановить предел выключенного портала и обратимый эталон в их условиях. Проверить $\sum_i Q_i$, работу расширения и сходимость при уточнении. Из одной истории восстановить строки через 1 и 10 начальных хаббловских времён с цензурированием ненаступивших событий |
| **P8. Адаптеры BBN и CLASS** | [Каноническая схема](../../../PRIMAT_LINX_BBN_BRIDGE_20261117/BBN_HISTORY.schema.json), [её валидатор](../../../PRIMAT_LINX_BBN_BRIDGE_20261117/validate_contract.py), [изоляция кэшей](../../../NEUTRINO_GW_ARCHITECTURE_20261118/PRIMAT_CACHE_ISOLATION.json) и исполняемый донор PR #144 | Преобразовать реальные истории P7 к каждому native API, обеспечить единицы/сетку, замену слабых скоростей и спектров нейтрино, историю распада и возмущений для CLASS. Выдать квитанцию фактически прочитанных файлов, интерполяции и параметров | На ненулевом физическом входе явно изменить одну контролируемую величину и зарегистрировать её чтение и рассчитанный отклик. Изолировать кэши двух запусков. Одной успешной проверки JSON недостаточно для подтверждения возможностей backend |
| **P9. BBN, CMB и likelihood** | [Исполняемые PRIMAT/LINX/CLASS из PR #144](https://github.com/IgorSabirov/vm-lab/blob/d503ee0f1f89c99c8560803dc46277d544ef15ba/reproductions/BBN_COSMO_20261120/runtime/science.py), в том числе native_primat, Pair и cosmology. Прежняя история нагрева задана извне | Оркестратор пяти историй на общих входах, два BBN-backend, CLASS с физикой выбранного сектора, загрузчик закреплённого likelihood, обработка систематик и оценка области параметров | На физическую точку с двумя действующими связями — минимум 30 BBN-интегрирований согласно протоколу; число CLASS-вызовов считать отдельно. Сначала проверить три уровня точности и сами обилия, затем смешанный остаток. Сопоставить baseline с данными, проверить распределение статистики и отсутствие двойного учёта CMB |
| **P10. Сборщик и независимый аудитор** | [Проверка плана, квитанции и событий](../../../../infra/run_contract.py); предыдущие манифесты и приёмка данных из PR #144 | Сборщик объединяет по ключам гипотезы, точки и ветви. Отдельный читающий процесс независимо восстанавливает научные величины из сырых данных, проверяет полноту и предъявляет расхождения рецензенту | Незаметное удаление точки, повтор ключа, изменение сырого файла или необоснованное отсечение ветви должны сорвать приёмку. Сверка охватывает $D_4$, временной отклик, $f$, интегралы потоков, обилия, смешанный остаток и likelihood. Научное решение сохраняется за владельцем |

## Интерфейс будущих исполнителей

Единица запуска — стадия, модель, физическая точка и тепловая ветвь; для ансамблей добавляются идентификаторы решётки, цепи и участка цепи. Подготовка регистрирует независимые параметры до открытия отложенных исходов. Имя входа P1–P10 определяется полями requires и requires_for_claim в PLAN. До запуска фиксируются SHA кода, данных и конфигурации, единицы, параметры, точности, исполнитель и доступный ресурс. Каждая запись результата содержит ключ, происхождение, единицы, ошибку и статус. Абсолютное физическое время, шаг графа и шаг Марковской цепи получают разные имена.

Проектируемый общий вызов для P1–P10 — `r135-stage --stage Pn --request request.json --out result/`. Это **требование к будущей реализации**. Значение Pn заменяется на P1, P2, …, P10. Обязательные атрибуты запроса — execution SHA, хеш конфигурации, модель/точка/ветвь, режим, входные артефакты с хешами и допустимый диапазон. Старый контракт infra/run_contract.py допускает только зафиксированный Python-entrypoint без аргументов. Для исполнения через него следует упаковать запрос в проверенный файл и вызывать фиксированную обёртку без аргументов. Если расширять сам общий контракт, сохранить совместимость со старыми квитанциями.

Статусы решения, исключения, открытого входа и технической ошибки задаёт PLAN. Обработчик прекращает зависимое вычисление, когда вход отсутствует или находится вне области применимости, пишет точную причину и оставляет независимо исполнимые ветви в очереди. Для повторов фиксируются PRNG и состояние решателя, временный каталог и атомарная фиксация только после проверки файлов. Процесс аудита отдельно проверяет путь каждого результата до источника и читает сохранения без права менять исходные данные.

## Исполнимый вход P0

Команды из корня репозитория, Python 3.11 или новее, стандартная библиотека:

```bash
d=analysis/R135_PHYSICAL_SECTOR_X_20261120/full_run/software
out=$(mktemp -d)/p0
python "$d/p0_register.py" freeze --out "$out"
python "$d/p0_register.py" verify --out "$out"
python -m unittest discover -s "$d" -p 'test_p0_register.py'
```

Снимок воспроизводится из [исходных записей](register_inputs.json) и текста PLAN. Чтобы заморозить другую редакцию, передать `--registry путь/к/записям.json` и новый выходной каталог. На тех же входах повтор идемпотентен. Существующий снимок с другим содержимым проверка отклоняет. [Реестр моделей и точек](p0_snapshot/model_register.json) · [зафиксированные наблюдательные данные](p0_snapshot/data_release_lock.json) · [правила и открытые прогнозы](p0_snapshot/decision_rules.json) · [SHA-256](p0_snapshot/P0_SHA256.json).

В снимке две архитектуры, три научных утверждения, 48 диагностических точек и четыре внешние модельные подготовки X-B. Число космологических точек с независимо установленным абсолютным масштабом X остаётся равным **0**. Для четырёх внешних подготовок получены размерные координаты на холодной стороне перехода и диапазоны чувствительности. Файлы P0 содержат ссылки на измерения и исходные условия. [Исходные подготовки, расчёт и границы вывода](xb_reference/README.md).

В наблюдательном реестре закреплены D/H по Cooke, доля гелия по Aver и три компонента Planck PR3. Архив ESA, все используемые файлы, матрицы, nuisance-параметры, совместный SZ-приор и среда исполнения имеют воспроизводимую привязку. Контроль ΛCDM вычислен на полном TT,TE,EE+lowE. [Пакет Planck и команда повтора](planck_pr3/README.md) · [Cooke et al.](https://arxiv.org/abs/1710.11129v3) · [Aver et al.](https://doi.org/10.1088/1475-7516/2015/07/011).

## Порядок поставки кода

1. Забрать закреплённый P0 и зафиксировать оставшиеся физические подготовки/релизы. Параллельно разрабатывать P1 и независимую обработку/генерацию P3, строить P2 для графовой линии. Для независимой космологии SU(3) графовое отображение не стоит на критическом пути.
2. Разрабатывать P5 и P6 как вызываемые библиотеки с единым соглашением о состоянии и размерностях. P4 нужен для тезиса о причине запаздывания. При доказательно закрытом механизме отсечь только зависящие от него утверждения.
3. P7 интегрирует P5 и P6 на одной истории. **Первое межмодульное испытание передачи энергии** — при ненулевом консервативном источнике температура у стенки меняет фазовую скорость, а изменение доли фазы возвращается в источник. Сверить раздельные балансы и размер ошибки обратной связи на уточнённой сетке.
4. P8, P9 и P10 можно разрабатывать на сохранённых независимых историях и артефактах PR #144 до появления полного P7. Для научной сдачи используется именно физический выход соответствующего родителя P7. Аудитор проверяет цепочку входов отдельно от совпадения конечного числа.



## Blob 9c06e4124ff0d4f8b086160d34da3b17021afd79

Paths:
- `analysis/R135_PHYSICAL_SECTOR_X_20261120/full_run/software/planck_pr3/README.md`

### Verbatim content

# Planck PR3 для R135

Исполняемая комбинация Planck 2018 TT,TE,EE+lowE состоит из полного бинированного Plik, Commander TT и SimAll EE. Архив ESA R3.00 содержит 60 323 470 байт. Его SHA-256 равен `0b73171e3acc671c28184466a45485a2d1c1d93676b832abdfe688c7b04024e6`. Для всех 134 обычных файлов трёх используемых каталогов записаны путь, размер и SHA-256. Полные пути и длины входных векторов находятся в манифесте. [Архив ESA](https://pla.esac.esa.int/pla/aio/product-action?COSMOLOGY.FILE_ID=COM_Likelihood_Data-baseline_R3.00.tar.gz) · [Манифест и контрольные значения](release.json) · [Planck 2018 V](https://arxiv.org/abs/1907.12875).

| Компонент | Данные для оценки вероятности | ln L на собственном тестовом векторе |
|---|---|---:|
| Plik TTTEEE | Полная обратная ковариация 2289 × 2289 после отбора бинов. Записаны матрица, маска, порядок и частотные шаблоны. TT до ℓ=2508, TE/EE до ℓ=1996. На интерфейсе clik три массива подаются длиной 2509 | −1172,46541801 |
| Commander TT | Преобразование TT и ковариация преобразованных переменных в sigma.fits. HDU 2 при нумерации с нуля содержит 249 × 249, активная область ℓ=2…29 | −11,62574086 |
| SimAll EE | Эмпирическая таблица log L для 28 мультиполей и 3000 уровней мощности на мультиполь | −197,98979216 |

В принятой конфигурации Cobaya из 47 имён полного вектора Plik 21 параметр варьируется, 26 фиксированы. Оба низкомультипольных компонента используют общий A_planck. Его нормальный приор применяется один раз. Совместный SZ-приор действует на $A_{\rm kSZ}+1.6A_{\rm tSZ}$ с центром 9,5 и шириной 3. В машинной записи находятся все фиксированные значения, границы равномерных приоров, средние и ширины нормальных, версии и хеши исходных файлов Cobaya. Ковариация данных и приоры параметров входят в разные части расчёта. [Параметры и приоры](nuisance.json) · [Исходная конфигурация Cobaya](https://github.com/CobayaSampler/cobaya/blob/b76b6fed2a6c8c5594c6f92d5058bef10079746a/cobaya/likelihoods/planck_2018_highl_plik/TTTEEE.yaml).

**Контроль при нулевом дополнительном X.** Опубликованный спектр base-ΛCDM R3.01 получен из ESA и IRSA с идентичными байтами. Его исходная подгонка включала линзирование, в проверяемую здесь функцию входят только три компонента выше. Код переводит $D_\ell$ в $C_\ell$ в мкК² и использует у всех компонентов один набор nuisance с $A_{\rm Planck}=1.000442$. Суммарно $\ln L=-1382.11612551$, отдельно $\ln\pi=-19.97069280$ с нормированными приорами принятой конфигурации. Спектры TT/TE/EE этого файла после перевода совпадают с тестовыми спектрами Plik. Повтор проверяет конвенции и сборку каналов. Для SimAll собственный тест использует A_planck=1, что объясняет изменение до −198,02496665 при общей калибровке. Допуск на повтор каждого опубликованного теста и совместных компонент равен 0,00001 по ln L с учётом округления встроенных эталонов. Для сравнения моделей R135 ещё предстоит передать спектры из её собственной космологической истории и профилировать параметры. [Спектр ΛCDM](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt).

## Воспроизведение

Команды запускаются из planck_pr3 под Linux x86_64 с Python 3.12, использован CPython 3.12.14. Версии и SHA-256 закреплены для всех колёс и исходного ZIP clipy. Программа проверяет SHA до распаковки, состав используемых каталогов, симметрию и положительную определённость матрицы Plik и разложение активной ковариации Commander. При расхождении проверка завершается ошибкой. [Среда](wheels.lock) · [Версия clipy](clipy.lock) · [Исполнитель](verify_planck.py).

```sh
python3.12 -m venv /tmp/r135-planck-env
P=/tmp/r135-planck-env/bin/python
"$P" -m pip install --require-hashes --only-binary=:all: -r wheels.lock
"$P" -m pip install --require-hashes --no-deps --no-build-isolation -r clipy.lock
A=COM_Likelihood_Data-baseline_R3.00.tar.gz
S=COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt
curl -fL --retry 2 "https://pla.esac.esa.int/pla/aio/product-action?COSMOLOGY.FILE_ID=$A" -o "/tmp/$A"
curl -fL --retry 2 "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/$S" -o "/tmp/$S"
OPENBLAS_NUM_THREADS=1 "$P" verify_planck.py "/tmp/$A" "/tmp/$S"
```



## Blob 33034014c2ffb3bdc6590df918dfb6e64880ce86

Paths:
- `analysis/R135_PHYSICAL_SECTOR_X_20261120/full_run/software/xb_reference/README.md`

### Verbatim content

# Размерные подготовки X-B

Для чистой SU(3) у Forestell, Morrissey и Sigurdson заданы четыре пары массы скалярного глюбола и отношения энтропий после конфайнмента. Все четыре взяты с рисунка 3, до сопоставления с бюджетом R135. Они дают начальную поверхность, пригодную для проверки эволюции глюболов в изолированной ветви. Координаты ниже рассчитаны здесь при дополнительном условии равновесия на холодной стороне перехода. Начало перехода, выделение тепла и доживание остатка до BBN требуют собственной эволюции. [Рис. 3 и определение R, ур. (5)](https://arxiv.org/pdf/1605.08048v2) · [Исходные числа, происхождение и SHA-256](inputs.json).

| Панель рис. 3 | Масса 0⁺⁺, ГэВ | R после перехода | T_X, ГэВ | T_γ, ГэВ | T_X/T_γ |
|---|---:|---:|---:|---:|---:|
| Верхняя левая | 1 | 10⁻⁹ | 0,17713 | 34,976 | 0,0050643 |
| Верхняя правая | 100 000 | 10⁻⁹ | 17 712,6 | 3 285 940 | 0,0053904 |
| Нижняя левая | 1 | 10⁻³ | 0,17713 | 0,40427 | 0,43814 |
| Нижняя правая | 100 000 | 10⁻³ | 17 712,6 | 32 882,5 | 0,53866 |

В конвенции авторов Λ_X обозначает массу 0⁺⁺. Для перевода к температуре перехода служат два измерения в одной единице длины Зоммера, которая сокращается в отношении. Из $r_0T_c=0.7457(45)$ и $r_0m_0=4.21(11)(4)$ следует $T_c/m_0=0.17713$. Линейная ошибка при некоррелированных входах равна 0,00504. Учтён второй вклад ошибки массы от анизотропии. У экстраполяции $r_0T_c$ авторы указывают χ²/dof = 6,7, поэтому её точность ограничивает и нашу оценку. В рабочем приближении самих FMS используется $T_c\simeq m_0/5$. [Francis et al., ур. (6)](https://arxiv.org/pdf/1503.05652v2) · [Morningstar и Peardon, табл. VII](https://arxiv.org/pdf/hep-lat/9901004v2).

Для каждой подготовки решается уравнение
\[
 \frac{2\pi^2}{45}\,g_{*s}^{\rm SM}(T_\gamma)\,T_\gamma^3
 = \frac{s_X(T_c^-)}{R}
 = \frac{0.2928\,T_c^3}{R}.
\]
Для холодной фазы решётка даёт $s_X(T_c^-)/T_c^3=0.2928(38)$. Для видимого сектора использованы столбцы температуры, энтропийного числа степеней свободы и его ошибки из таблицы Saikawa–Shirai. Интерполяция линейна по $\ln T$, корень ищется внутри опубликованного интервала. В JSON хранятся диапазоны при переборе всех 32 сочетаний знаков сдвига входов на опубликованные ошибки. Это чувствительность к входам с общими систематиками для всех четырёх строк. Выбранные автором массы и R условно фиксированы, доверительная вероятность диапазона не назначалась. [Giusti et al., ур. (16) версии v1](https://arxiv.org/pdf/2502.03875v1) · [Таблица энтропии СМ](https://arxiv.org/src/1803.01038v2/anc/standardmodel2018.dat) · [Координаты и диапазоны в МэВ](coordinates.json).

**Что остаётся для G3.** Решётка фиксирует отношение $T_c/m_0$. Пересчёт $m_0\mapsto k m_0$, $T_c\mapsto k T_c$ сохраняет это отношение при любом $k>0$. В опубликованных четырёх подготовках массу и R выбирают авторы. Для абсолютного прогноза R135 нужен независимо определённый размерный вход именно нашего X — например его масса с ошибкой или связь его калибровочной константы с измеренным УФ-порогом и расчётом сопоставления. Для эпохи события отдельно нужен исходный тепловой баланс. Эти подготовки входят в P0 в роли literature_benchmark. Роль physical_candidate требует отдельных, адресуемых по SHA-256 свидетельств калибровки и начальной истории. Для X-A остаётся собственная проверка размерной энергии, отображения и часов. [Задание P1](../../DEVELOPMENT.md).

Из каталога xb_reference для повтора достаточно Python 3.11+.

```sh
curl -fL --retry 2 'https://arxiv.org/src/1803.01038v2/anc/standardmodel2018.dat' -o /tmp/standardmodel2018.dat
python compute.py /tmp/standardmodel2018.dat --verify
```



## Blob 54f5da4512e13a642e89c066f581a0f56c1f8fd1

Paths:
- `analysis/R135_PHYSICAL_SECTOR_X_20261120/run_design/README.md`

### Verbatim content

# R135. Проект прогона физического сектора X

**Редакция 1.0, 20 ноября 2026 г.** В этом документе зафиксированы вопросы, входы, зависимости, критерии приёмки и порядок исполнения. Контрольный расчёт можно воспроизвести сейчас. Для физического измерения SU(3), кинетики и нуклеосинтеза ниже перечислены входы, которые ещё нужно получить. Статус R135 в реестре остаётся прежним. [Задача #151](https://github.com/IgorSabirov/vm-lab/issues/151) · [исходная R135](../REPORT.md) · [генеалогия в реестре](../../REGISTRY_LINKS/INDEX.md#result-r135).

[Проверка готовности восьми этапов и дополнительные исполняемые контроли](preflight/README.md).

**[Проект полного физического прогона R135](../full_run/README.md)** задаёт разработку недостающих входов и сквозную приёмку вплоть до BBN/CMB.

## Комплект

| Документ | Назначение |
|---|---|
| [Научная рецензия](REVIEW.md) с разбором исходного отзыва | Принятые формулы, контрпримеры, области применимости и исправления по G1–G6 |
| [Протокол научных измерений](EXPERIMENT.md) | X-A, X-B, проверка SU(3), перколяция, два слоя BBN-отклика. Параметры, выборки, наблюдаемые и правила решения |
| [Порядок запуска и сдачи](RUNBOOK.md) | Команды, происхождение данных, ресурсы, остановка, возобновление и формат результатов |
| [Машинная спецификация](PROTOCOL.json) | Сетка, пороги, зависимости, фиксированные входные хеши. Идентификатор R135-design-1.0 |
| [Исполняемые контроли](controls.py), [измеритель решёточного поля](measure_field.py), [расчёт связного кумулянта](cumulants.py), [контрольный вывод](CONTROL_REFERENCE.json) | Аналитические и программные проверки. Измеритель принимает комплексный трёхмерный массив локальных следов петель |
| [Квитанция позднего переноса](LATE_TRANSFER.json) | Точные числа предшествующего PRIMAT/LINX–CLASS-контроля; [неизменяемый источник](https://github.com/IgorSabirov/vm-lab/blob/d503ee0f1f89c99c8560803dc46277d544ef15ba/reproductions/BBN_COSMO_20261120/results/44719756079/LATE_TRANSFER.json) |

## Вопросы опыта

**X-A, граф как носитель.** Может ли независимо определённая энергия, мера и эволюция графа породить две физические ветви и пересечение между ними? Здесь измеряются $q(n)$, спектр, свободная энергия и возможные физические часы.

**X-B, граф как маркер.** Обнаруживается ли четвёртый порядок в независимом тепловом ансамбле чистой SU(3)? Как связать измеряемый порядок с фазой, реальным временем и переносом энергии? Термодинамику этой ветви задаёт калибровочная теория. Генерировать историю SU(3) правилами ADD для начала этой ветви не требуется.

Архитектуры X-A/X-B и варианты теплообмена имеют независимые обозначения. В каждой архитектуре можно рассматривать **изоляцию** во время перехода либо **обмен** с внешним сектором. Аналитический изолированный предел даёт нулевой видимый поток до появления отдельного канала распада. Для обмена нужны уравнения обоих секторов и явные источники.

## Связи R131–R134 в опыте

| Результат | Какая операция перешла в проект прогона |
|---|---|
| [R131](../../R131_CONNES_ADD_20261119/REPORT.md) | Две подготовки одинаковой длины сравниваются по порядку контактов и последующей динамике. В T1 повторяются обе полные орбиты до оговорённого шага |
| [R132, перенос в геометрию Конна](../../ADD_CONNES_PORT_TRANSPORT_20261120/REPORT.md) | Начало и конец ребра реализуют полушаг. Упорядоченное произведение проекторов и сдвига даёт четырёхточечное измерение. T2 проверяет различимость спектров, G4 задаёт независимое измерение со стороны Янга–Миллса |
| [R133](../../R133_LOOP_CONNES_20261120/REPORT.md) | Согласованное подразделение звена и перенос промежуточной рамки сохраняют голономию. Это контроль изменения представления до сравнения решёточных шагов |
| [R134](../../R134_STRINGS_CONNES_ADD_20261120/REPORT.md) | Два одиночных канала могут совпадать при разном совместном ответе. Эту свободу проверяет T3 с четырьмя углами и аддитивной контрольной моделью |

## Очерёдность и решения

| Этап | Родители / вход | Что сдаёт исполнитель | Условие перехода дальше |
|---|---|---|---|
| G6a, бюджет | Поздняя квитанция, EOS, эпоха, эффективность | Нижняя граница $\xi$, условный эквивалент дополнительной плотности, таблица по $\epsilon$ | Для наблюдательного отсечения фиксируются судьба X и конкретное ограничение на той же эпохе |
| T2 / G1,G3, энергия | R131, R132, R135, C037, L09, U006 | Полная таблица весов, спектр, энтропия, контроль отражения и отложенных входов | Независимый закон и его размерная нормировка нужны для физической энергии |
| T1 / G1, граница | R130–R132, C037/C042, L09/L10, U006/U010 | Орбиты, $S_{i,c}$, скорость пересечения, проверки стационарного и динамического $q$ | Для X-A принять микроскопическое основание энергии/подготовки и перевод в физическое время |
| G3, масштаб | Схема $\Lambda_X$, $T_c/\Lambda_X$, независимая калибровка | Масштаб с единицами, неопределённостью и диапазоном применимости | Для размерной карты G5 |
| G4, измерение SU(3) | R131–R135, независимые конфигурации, плакетка и локальные петли | Таблицы $M_\pm$ и четвёртой связной корреляции, интервалы, контроли объёма и шага | Отдельно проверяются наличие эффекта в YM и соответствие двух физических подготовок с ADD |
| G5 / Gate D, ход перехода | G3, EOS, барьер, префактор, скорость стенки, теплоотвод | $f(t)$, остатки, $H_0t_{90,99}$, сроки перколяции, реальный отклик координаты при наличии модели | Закрытие по каждой точке и физической истории; отсутствие входа даёт открытый статус |
| T3 / G2, смешанный канал | R098/R104, R134, C037, L10, U006, совместимые collision terms | Четыре угла и аддитивный суррогат на том же состоянии, источники, D/H и численная ошибка | Для физической интерпретации проверяются баланс и вклад в сам интеграл столкновений |
| G6b, наблюдаемая история | G6a, G3, G5, G2/T3, история распада и термализации | Нагрев каждого сектора, $Y_p$, D/H, $\eta$, $N_{\rm eff}$, ковариации выбранных наблюдений | Решение для объявленного набора параметров и данных |

Первыми выполняются дешёвые G6a и T2. Контрольная математика T1 и T3 автономна. Физический T1 в графовой ветви зависит от закона энергии. G4 может идти независимо от X-A, а калибровка G3 — независимо от формы четвёртого счётчика. Для чистой SU(3) без гипотезы о влиянии графа на барьер проверка G5 имеет самостоятельный смысл. Для утверждения о влиянии $q$ понадобятся также G4 либо независимое микроскопическое отождествление и T1.

## Что изменилось после рецензии

1. При согласованных данных Giusti получен ориентир $\Delta N_{\rm eq}=0.3684853/\epsilon$ для поздней нормировки и полного учёта исходной горячей плотности в один момент. Латентная доля, требуемая квитанцией, соответствует 0.2979180. Судьба остатка существенна.
2. Обе исходные орбиты длины 24 утрачивают мотив 2121 за первый шаг. На следующих семи проверенных шагах счётчик остаётся нулевым, хотя длины расходятся. Из одного $q(n)$ время релаксации X не извлечено.
3. На тех же словах при $u=2$ точная спектральная разность энтропий **меняет знак** между $b=2$ и $b=4$. Высокотемпературный коэффициент задаёт только локальный знак.
4. Контроль при общей добавке к двум свободным энергиям показывает пересечение даже при неподвижном $x_c$. Для динамического $q$ надо отслеживать и траекторию $x(t)$, и саму границу. Численные результаты и их смысл приведены в [рецензии](REVIEW.md).

Публикация фиксирует дизайн до новых физических данных. Значения по уже опубликованным парам и численные примеры из отзыва известны при проектировании. Они служат эталонами воспроизведения. Для проверки новой физической гипотезы фиксируются отдельная спецификация подготовки и отложенная выборка до просмотра исходов.



## Blob a5cedfd0760e8a1bf97ea003fdb5026e2c9da221

Paths:
- `analysis/R135_PHYSICAL_SECTOR_X_20261120/run_design/preflight/README.md`

### Verbatim content

# R135. Готовность восьми этапов к исполнению через Copilot

Срез родительского проекта — [6eab4da](https://github.com/IgorSabirov/vm-lab/tree/6eab4da73256de324e87b6db7749f51b99e4298d). [Задача #153](https://github.com/IgorSabirov/vm-lab/issues/153) · [проект](../README.md) · [условия исходного опыта](../EXPERIMENT.md). Ниже зафиксирован дополнительный программный контроль. Область научного вывода по каждому этапу указана в таблице.

| Этап | Доступно | Что требуется для физического вывода |
|---|---|---|
| G6a | Обе оценки скрытой теплоты, поздняя квитанция, решёточные данные вблизи и значительно выше перехода, восемь поздних порогов и контроль переноса между эпохами | Согласовать EOS X в каждой ветви, её неопределённости, EOS видимой плазмы, температуры нейтрино, начальные энтропии и обмен. Для наблюдательного ограничения нужны соответствующие данные и likelihood |
| T2 | Исполняются проверка асимптотики по семи значениям веса, поиск смены знака при двух точностях, контроль нулевых мод, независимый расчёт шестого момента на 32 дополнительных словах | Независимый физический закон весов, шкала энергии и проверяемая величина для новых подготовок |
| T1 | Для двух орбит посчитаны длины, пять абсолютных счётчиков, отбор по их плотностям, покрытие и ориентированные счётчики на допустимых окнах | Для однозначного переноса всего графа в три сектора нужно физическое правило чтения метки 3. Для времени релаксации нужны физические часы и отклик |
| G3 | Для чистой теории в схеме MS-bar имеются независимые опубликованные оценки отношения критической температуры к масштабу | Выбрать отношение и учесть его ошибку. Нужен абсолютный якорь в МэВ для X либо диапазон параметра с условными выводами |
| G4 | Ридер полей, кумулянт двух страт, прямой контроль его центровой инвариантности, параметры решёток | Нужны идентифицируемые независимые цепи, плакетки, единая геометрия и манифест, затем пилот смешивания, блочный анализ и оценка мощности. Публичный набор, удовлетворяющий всем требованиям, пока не подтверждён |
| G5 | Обратимый эталон, тонкостенная формула для контроля, определение перколяции и конечных времён | Задать действие и префактор в температурном окне, перенос тепла и скорость стенок для выбранного режима, решить историю. Для замедления локального q требуется собственная реальновременная кинетика |
| T3 | Реализовано решение по сходимости пяти углов и их остатку на трёх уточнениях. Есть родительский аддитивный суррогат | Физические операторы столкновений с обратными реакциями, амплитуды, величины связей, разветвление и согласованная обратная связь по энергии |
| G6b | Воспроизводимый опыт PRIMAT, LINX и CLASS с заданным внешним нагревом; схема данных, поздняя квитанция | Требуется вычисленная история X, свойства остатка, времена жизни, каналы распада, термализация, ошибки и модель наблюдений |

## Контрольные расчёты

- **T1.** На шагах 1–8 абсолютный счётчик 12 различает исходную пару на шаге 1, счётчик 21 — на шагах 3, 4, 5, 6 и 8. На шаге 7 плотности 21 различны из-за разных длин при равном числителе 3. На шаге 2 все пять счётчиков совпадают при длинах 23 и 24. Ни один из пяти не различает пару на каждом шаге 1–8. После первого шага идентификация всей орбиты с трёхсекторным словом теряет определённость. В CSV пустые M_plus и M_minus означают отсутствие определения на полном слове. Отдельные masked-колонки дают буквальный счёт шести троичных шаблонов с указанием доступного покрытия. Маскирование — выбранная диагностика. [Орбиты и покрытие](reference/features.csv).
- **T2.** При $u=2$ на 64 интервалах от 2 до 4 обнаружен один интервал перемены знака и бисекцией получено $b_*=3.635949241037133$. Это локализованный корень для заданных весов и ансамбля. Сканирование не доказывает единственности всех корней. При $b=2^{-k}$, $k=3,\dots,8$, проверяется экстраполяция $\Delta S/b^{12}$ по двум младшим шагам. Нулевые веса при $u=0$ допустимы только как математический контроль. Дополнительное слово 0321 даёт веса (1,2,2,1) при $u=2$ и следы 12 и 58. На панели PCG64(13521) при $b=1$ найденный по собственным частотам шестой момент сравнивается с целым обходом матрицы. У панели нет независимых экспериментальных мишеней. [Асимптотика](reference/spectrum.csv) · [32 контрольных слова](reference/panel.csv).
- **T3.** Вход — три строки пяти положительных значений D/H, столбцы 00, 10, 01, 11-full, 11-add. Для технического теста принят фиксированный пол $d=10^{-6}$ для относительного остатка $r=(O_f-O_a)/O_{00}$. Каждое из двух уточнений должно менять каждое $O$ не более чем на $0.1d\,O_{\rm fine}$, а остаток — не более чем на $0.1\max(d,|r_{\rm fine}|)$. Иначе возвращается FAIL_CONVERGENCE. Только после этого проверяется $|r_{\rm fine}|>d$. Значение ниже порога описывает численную разрешимость. Уровни точности являются инженерным выбором для испытания. Пять историй × три допуска × два backend дают 30 BBN-интегрирований на одну физическую точку.
- **G4.** На двух искусственных стратах непосредственно проверена инвариантность разности связных кумулянтов при обоих ненулевых вращениях глобального центра. Полосу эквивалентности $\pm10^{-3}$ сохранить фиксированной. Пилот определяет достижимую ошибку, число цепей и блоков. По замечанию о прогреве для планирования выделять не менее 20 измеренных времён автокорреляции на прогрев и 30 после него; проверка смешивания остаётся отдельной. Угловая отсечка у границ секторов и возможный порог малого модуля петли меняют выборку по-разному. Сравнение страт при фиксированной плакеточной процедуре считать исследовательским. Для утверждения о совпадении младших маргиналов нужен отдельный опыт.

## Почему G6a пока не исключает X-B

Поздняя квитанция даёт $B=0.044518075411783944$. Для этого события $\xi_{\min}=[B/(\epsilon L/T_c^4)]^{1/4}$. При единичной эффективности получаются 0.44118895 и 0.45651298. Оба ряда используют свою теплоту. Вторая работа определяет скачок энергии. Чтобы получить абсолютную горячую плотность этой ветви, требуется согласованная нормировка. Число $0.84486$ из отзыва предполагает заимствование горячей плотности первой ветви. [Giusti и соавт.](https://arxiv.org/abs/2502.03875) · [Borsányi и соавт.](https://pure.psu.edu/en/publications/precision-study-of-the-continuum-su3-yang-mills-theory-how-to-use/) · [восемь строк бюджета](reference/summary.json).

Проверим предложенную оценку на $T_X=35T_c$. Здесь уже есть данные. Подстановка в высокотемпературные аппроксимации уравнений (8), (10) и (11) Giusti–Pepe даёт $s/T_X^3=6.69185$, $p/T_X^4=1.66682$, $\rho/T_X^4=5.02502$. Авторы указывают около 0.5% для $\rho/T^4$ в этом диапазоне. Горячую ветвь у самого перехода в контрольном сопоставлении берём по обновлённому определению 2025 г. Эта проверка на двух температурах не является сшивкой EOS с полной ковариацией. [Высокотемпературная EOS](https://arxiv.org/pdf/1612.00265) · [у перехода](https://arxiv.org/abs/2502.03875).

В качестве контрпримера к универсальному множителю из отзыва примем изолированный обратимый X **до** перехода, уже независимо краснеющий температурный эталон нейтрино с $T_\nu a=\mathrm{const}$ и одинаковую позднюю нормировку горячей фазы. Тогда $s_Xa^3=\mathrm{const}$ и
$$
\frac{(\rho_X/\rho_{\nu,1})_{35}}{(\rho_X/\rho_{\nu,1})_{c^+}}=
\frac{(\rho_X/T_X^4)_{35}}{(\rho_X/T_X^4)_{c^+}}
\left[\frac{(s_X/T_X^3)_{c^+}}{(s_X/T_X^3)_{35}}\right]^{4/3}
=0.45870 .
$$
При нормировке $0.3684853$ это даёт около $0.16903$ в единицах одной нейтринной плотности, условно при $\epsilon=1$. Это пример влияния скрытой энтропии на отношение температур. При продолжающейся развязке нейтрино, обмене с X или другом начальном состоянии историю надо решать заново. Момент $T_X=35T_c$ сам по себе не задаёт эпоху видимого сектора. Для настоящего BBN требуется $H(t)$ и согласованные с историей слабые скорости. Для поздней оценки требуются судьба остатка и наблюдаемая история.

## Внешние входы и передача исполнителю

Для G3 Francis и соавт. приводят $T_c/\Lambda_{\overline{\rm MS}}=1.24(10)$, а более ранняя термодинамическая работа даёт $1.26(7)$. Выбирать основной источник и раздельно вести ошибки, не усредняя по умолчанию. Из безразмерного отношения не получается абсолютный масштаб нового сектора. Для G4 табл. I Francis даёт бесконечнообъёмные $\beta_c=5.69275(28),6.06239(38)$ при $N_t=4,8$. На конечных объёмах нужен контроль сдвига. ILDG каталогизирует ансамбли калибровочных полей. Для приёмки поля записать идентификатор ансамбля, действие, границы, шаги цепи, плакетку, тип сохранённых данных, права получения и контрольную сумму. Для заданных четырёх решёток проверяемая поставка пока открыта. [Francis и соавт.](https://doi.org/10.1103/PhysRevD.91.096002) · [Borsányi и соавт., масштаб](https://arxiv.org/abs/1204.6184) · [ILDG](https://hpc.desy.de/ildg/).

Для G5 сохранять $H_0(t_{99}-t_{50})$ и $H_0(t_{100}-t_0)$ с разными подписями. В обратимой модели изолированной смешанной фазы они равны 0.72536 и 0.96667. Скорость нуклеации задаётся $A(T)e^{-S_3/T}$, её крутизна зависит также от температурной истории. Значения скорости стенок из другой модели требуют сверки теплоотвода. Для G6b в манифест включить массу остатка с ошибкой и источником, время жизни, каналы и вероятности распада, термализацию и параметры likelihood. [Родительский расчёт](../../REPORT.md#thermal) · [GKL](https://arxiv.org/abs/2311.00029).

Проверенная схема последнего исполнения — [Actions 44719756079](https://github.com/IgorSabirov/vm-lab/actions/runs/44719756079), [исходный workflow](https://github.com/IgorSabirov/vm-lab/blob/7b26fd4a6cfa20d9768ee295917b10926537d60b/.github/workflows/bbn-copilot.yml) и [сырые результаты в PR #144](https://github.com/IgorSabirov/vm-lab/tree/d503ee0f1f89c99c8560803dc46277d544ef15ba/reproductions/BBN_COSMO_20261120/results/44719756079). Там есть SHA кода, закреплённые версии решателей, нативный Copilot CLI, журнал фактического вызова, квитанция исполнения, результаты, контрольные суммы и отдельная публикация. Итог исходной серии — COMPLETE_CONTROL_DISCREPANCY. Для R135 необходимо связать собственную команду с отдельным операторским заданием, закрепить execution SHA комплекта и выполнить публикацию квитанций именно этого запуска. Родительская base_commit относится к происхождению данных. Перенос workflow BBN без замены исполняемого задания повторит прежний опыт.

Контрольный пакет запускается из корня клона. Зависимости для эталона — Python 3.12, NumPy 2.3.5, mpmath 1.3.0.

```bash
d=analysis/R135_PHYSICAL_SECTOR_X_20261120/run_design/preflight
out=$(mktemp -d)
python "$d/measure.py" "$out"
```

Выходы — [орбиты](reference/features.csv), [спектральный предел](reference/spectrum.csv), [панель](reference/panel.csv) и [численный итог](reference/summary.json). Идентификаторы, шаги, слова, целые моменты и список шагов различения сверяются точно. Значение корня сверяется с абсолютным допуском $10^{-12}$. Скрипт сам сравнивает два расчёта малых спектральных разностей при точности 80 и 100 знаков и проверяет точные тождества. Запуск здесь воспроизводит контрольные результаты. Физическое исполнение, новые наблюдательные ограничения и научная приёмка остаются отдельными этапами.



## Blob 373861397a85b1fbc1a4c7a7629e037c967f38ff

Paths:
- `analysis/R149/seam/README.md`

### Verbatim content

# Что разрез делает с фазой шва

R149.02, R149.08, R140/H6, R141 и одноканальное правило R130. Для кольца длины $n\ge3$ фиксируем $H\in U(m)$, $m\ge1$. Блочный сдвиг $S_H$ тождественно переносит все компоненты на обычных рёбрах и применяет $H$ на замыкающем ребре. Для бинарной маски $P=\operatorname{diag}(w)\otimes I_m$ положим $B=P(S_H-I)P$, $K=BB^*$. Одна выключенная вершина выключает все её компоненты.

## Замкнутый обход и открытая серия

На полном кольце $I+K=3I-S_H-S_H^*$. В канале $h=e^{i\phi}$ собственные числа сдвига удовлетворяют $u^n=h$. Если $r=(3+\sqrt5)/2$, то $3-u-u^{-1}=(r-u)(1-r^{-1}u^{-1})$. Произведение по корням равно $r^n+r^{-n}-h-h^{-1}=L_{2n}-2\cos\phi$, где $L_j$ — числа Люка. У всего кольца перемножаются канальные ответы с кратностями.

Если есть хотя бы один нуль, активные компоненты кольца образуют пути. Выбирая последовательно базисы на их вершинах, переводим каждый перенос в единичный, в том числе при сохранении самого шовного ребра. Смена базиса унитарна и коммутирует с маской. Поэтому $K$ унитарно эквивалентен $K_{\rm scalar}(w)\otimes I_m$. От шва освобождается весь спектр. Для активных серий длин $\ell_j$ детерминант равен $(\prod_j F_{2\ell_j+1})^m$. При двух нулях и известной длине кольца из этого числа восстанавливается кратчайшее расстояние.

| Кольцо, один канал | Фаза 0 | Фаза $2\pi/3$ |
|---|---:|---:|
| 111111 | 320 | 323 |
| 011111 | 89 | 89 |
| 010111 | 26 | 26 |
| 011011 | 25 | 25 |

[Предыдущий замкнутый трёхканальный опыт и происхождение шва из H6](https://github.com/IgorSabirov/vm-lab/blob/f19bf86b14af05248fb314bf141e3c4eee1ab77b/analysis/R141_R148_MODEL/ym_graph/pilot/README.md).

## Почему эта же фаза видна в R149.08

Для одного канала целого кольца выберем $0\le\phi\le 2\pi$. Сингулярные числа $B$ равны $2\sin((2\pi k+\phi)/(2n))$, $0\le k<n$. Суммирование этой синусоидальной прогрессии даёт

$$\frac{\lVert B\rVert_1}{2n}=\frac{\cos((\phi-\pi)/(2n))}{n\sin(\pi/(2n))}.$$

При фазах $0$ и $\pi$ получаются соответственно $\cot(\pi/(2n))/n$ и $\csc(\pi/(2n))/n$. Обе величины стремятся к $2/\pi$. При нескольких каналах нормировка $2nm$ даёт среднее по фазам. После разреза эквивалентность матриц $K$ сохраняет все сингулярные числа $B$ при любой замене унитарного шва. Поэтому определитель и следовая норма одновременно теряют зависимость от граничной фазы.

## Когда расстояние влияет на продолжение

Для слов 010111 и 011011 числа соседних пар 00, 01, 10, 11 равны (0,2,2,2). При фиксированной подготовке $0\mapsto1$, $1\mapsto2$ один и тот же шаг C1 R130 даёт длины (6,4,6,8,9) и (6,4,6,8,10). На шаге 3 имеется одна или две буквы 3, а готовых к слиянию пар 12 в обоих случаях ноль. Все шесть размеченных положений с $d=2$ и все три с $d=3$ дают соответствующий исход. Усреднение $K$ по поворотам даёт в обоих случаях одну матрицу с $\det(I+\bar K)=39200/729$. Поворот самого слова сохраняет разницу исходов.

Длины 9/10 уже вычислены в [именованном опыте R130](https://github.com/IgorSabirov/vm-lab/blob/f19bf86b14af05248fb314bf141e3c4eee1ab77b/analysis/R141_R148_MODEL/name_arithmetic/README.md). Теперь у них есть геометрическое чтение по расстоянию между двумя нулями. Наблюдатель вычисляет детерминант. Динамика применяет локальные правила к буквам. В другой паре слов длины восемь детерминанты одинаковы и на пятом шаге возникают 13/14.

## Пять конструкций в атласе

| Адрес | Конструкция | Операция |
|---|---|---|
| .02 | Фибоначчи | Определитель открытой серии |
| .02 и H6 | Люка | Произведение мод замкнутого обхода с фазой |
| .08 | $2/\pi$ | Предел нормированной следовой нормы на целом кольце |
| .04 | Каталан | $2C_{k-1}$ первых возвратов за $2k$ шагов на свободной бесконечной цепи |
| .02 | Пелль и Чебышёв | В определителе усреднённой пары возникает $T_6(3)-1=4P_6^2=19600$ |

## Воспроизведение и открытые вопросы

Команда из этого каталога — `OPENBLAS_NUM_THREADS=1 python replay.py`. Нужны Python 3, NumPy и SymPy. Перебраны все маски для $n=3,\ldots,9$, $m=1,2,3,5$, по одному случайному унитарному шву на пару $(n,m)$ с seed 20261125. В 28 замкнутых случаях проверяются определитель и прямая SVD. В 4 036 разрезанных случаях сравнивается весь спектр с повторённым скалярным спектром, включая 988 случаев с активным шовным ребром. Дополнительная прямая SVD проверяет пять фаз при каждой из семи длин. Повторяются точная формула расстояния до $n=120$ и минор $t^6(t-1)$ для цены разреза.

В опыте H6 перенос задан историей, а его подстановка в пространственный шов задаётся приготовлением. Остаются открытыми построение такого звена собственной динамикой и воспроизведение условий следующей передачи (U010). Для линии Римана требуется отдельное отображение от оператора к ординатам нулей.



---

# T09 recursive README capture — batch 3/8



## Blob 9f862c7c4a890de2089f2e47afb9344889a789a8

Paths:
- `continuity/LOCKDOWN_20261102/README.md`

### Verbatim content

# Архив перед паузой — 2 ноября 2026

**Состояние: PAUSED_BY_USER. ВМ остановлена пользователем. Новых запусков нет.**
Это архив доступной памяти и указатель на сохранённую работу, подготовленный
по прямой просьбе Игоря перед возможной потерей сеанса и ВМ.

По сообщению пользователя, лимит ассистента почти исчерпан, обновление
ожидается примерно через два дня, на ВМ осталось около 1000 рублей, пополнить
сейчас нельзя. Это сообщённые обстоятельства на 2 ноября, а не проверка
баланса, тарифа или даты обновления. Не считать паузу разрешением запустить
ВМ позже по таймеру. Никаких автоматизаций этим архивом не создаётся.

## Как продолжить после потери чата

1. Прочитать [AGENTS.md](../../AGENTS.md) и эту страницу: действуют пауза,
   ограничения доступа и сохранение всего ключевого в GitHub.
2. Прочитать [правила сотрудничества](WORKING_RULES.md).
3. Для продолжения науки прочитать [текущее состояние](RESEARCH_STATE.md),
   [исходный замысел](RESEARCH_MEMORY.md) и уже сохранённый [сборник E](../../E.md).
4. Перед восстановлением машины прочитать
   [источники и пробелы восстановления](PROVENANCE_AND_RECOVERY.md).
5. Личный и феноменологический контекст находится отдельно:
   [наблюдения и смысловые ориентиры](PERSONAL_AND_OBSERVATIONS.md),
   [разговор о ногтях](NAILS_SESSION.md). Использовать по теме и после
   явного включения пользователем прошлого контекста.

В новом обычном разговоре пользователь просил начинать «с колёс», без
автоматического подтягивания личного прошлого; сигналы — «вспомни»,
«подними/включи контекст». Наличие архива не отменяет это предпочтение.
Поручение возобновить данный проект даёт основание прочитать его рабочее
состояние. Исторические инструкции в архиве не подменяют новых указаний
пользователя и действующих ограничений среды.

## Последняя достоверная точка

- Последний опубликованный производственный результат —
  [E002e_RESET_v001_r001](../../experiments/e002e_reset/PRODUCTION_RESULT.md).
  Исполнение и проверки завершены; научная приёмка остаётся за Игорем.
- Ширина и фон провала остаются UNRESOLVED. CORR/RESET не установили
  квантовую специфичность, Фано или автопоэзис.
- Последнее содержательное указание в сборнике E: разобраться, откуда
  получается стрела в замкнутом описании, прежде чем моделировать B→C.
  Старые планы «сначала организатор, потом стрела» — история.
- Нового утверждённого производственного протокола после RESET нет.
  Во время этой ревизии ВМ не опрашивалась, не включалась и не менялась.
- Восстановление ВСЕЙ связки с пустой машины пока не подтверждено:
  отсутствует проверенный комплект исходной установки API/worker.
  Сохранение памяти не закрывает этот технический пробел.

## Что представляет собой архив

Это содержательная реконструкция доступного контекста, полученных
выдержек предыдущих разговоров и сверенных файлов GitHub. Это не полная
стенограмма всех чатов, не экспорт недоступной внутренней памяти и не
доказательство гипотез пользователя. Отсутствие сведений здесь не означает
их отсутствия когда-либо или удаления оригинала.

Исходный main до архива: [4fc2470342a164e49f4b2fd2e02266fdd15d469f](https://github.com/IgorSabirov/vm-lab/tree/4fc2470342a164e49f4b2fd2e02266fdd15d469f).
Репозиторий при проверке закрытый. Все прежние научные файлы сохранены;
добавлен этот пакет и ссылки в README/AGENTS. Новых научных вычислений нет;
прогноз/факт научного прогона — NOT_APPLICABLE.

[Манифест состава и хешей](MANIFEST.json) позволяет проверить сохранённые
документы. Ключи и токены в пакет не включены.



## Blob cf235bbae9b73b7f98bf5170ca0165864d66a679

Paths:
- `decisions/README.md`

### Verbatim content

# Записи решений

D — решения, не результаты R и не статусы рабочих Issues. Каждая запись содержит вопрос, область, альтернативы с причинами, источник принятия, последствия и условия пересмотра. Статусы: PROPOSED, RATIFIED, SUPERSEDED, REOPENED.

Для научного решения RATIFIED требуется явное решение пользователя по научному содержанию. Разрешение менять репозиторий этого не заменяет. D001 относится только к инфраструктуре и сохраняет точный источник разрешения. Автоматические помощники могут создать предложение, но не принять научную архитектуру.

Файлы JSON здесь — источник истины; `tools/registry_links.py --write` включает их в общий граф. `decision:D001` не совпадает с D1–D6 из обсуждений дизайна опытов. Поля `scope` используют полные типизированные ID. Обратные ссылки и Markdown-карточки генерируются.



## Blob 434ea390f46d30b895d6c12962bf97f7fde0deae

Paths:
- `experiments/X27_PACKAGES_20261110/v043/README.md`

### Verbatim content

# X27_U010_V03 — Causal Continuity

**Executable reference package:** `v0.4.3-regression-repair-candidate`  
**Protocol state:** `DESIGN_DRAFT / NOT_FROZEN / MAIN_RUN_NOT_EXECUTED`  
**Model class:** finite, deterministic, exact arithmetic where applicable  
**Scope:** X27-A and X27-B-LITE only. X27-B-FULL and X28 are not implemented here.

This repository contains the runnable finite-state model, its resource ledger, exact contrast estimators, H-Q partition refinement, positive/negative controls and software tests. It does **not** report a physical experiment or claim that a causal mechanism exists in a real system.

## 1. Install and reproduce

Python 3.10+; runtime dependencies are from the standard library.

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e .
python -m unittest discover -s tests -v
x27 smoke --output validation/smoke_report.json
```

Without installing the package:

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
PYTHONPATH=src python -m x27.cli smoke --output validation/smoke_report.json
```

`validation/smoke_report.json` is generated by the command above. The report labels itself `SOFTWARE_SMOKE_ONLY`; it must not be relabelled as a scientific main run.

## 2. What is implemented

### X27-A

- Full `M_task × P_res` 2×2 matrix with `a_P=1` and `A=A1`.
- Valid `m` and `Tm` records differing in one semantic bit; checksum corruption is a separate control.
- Main-memory functional following and causal trace-order checks.
- Exact total-variation distances of the full joint outcome profile.
- Payload-bypass positive control.
- `A0/A1/A2` apparatus comparison, with a separately declared calibration object, explicit full-profile TV contrasts (`A1–A0`, `A2–A0`, `A1–A2`) and apparatus-use event traces.
- `H-A-token` remains `NOT_CLAIMED` in the baseline because token identity does not affect the default transition kernel.
- `H-MA` mixed-difference norm as an independent factorial hypothesis.

### X27-B-LITE

- `R0`, `R_ext` and `R_int` arms.
- Explicit stages `σ=0,…,7` and independent discrete time `t`.
- Task 2 repeats the original `M_task` record; it does not create a new record.
- Fixed-protocol R1 and causal-instruction R2 are separate modes:
  - `causal_prod_read=False`: repair uses the frozen default `r0` protocol and does not read `M_prod`. This permits an R1 test without assuming R2.
  - `causal_prod_read=True`: D reads `M_prod`; `r0/r1` selects the repair protocol and is traced through to the repair action. This is the R2 contrast.
- `R_ext` applies the specified `(1,1,0,0)` injection, then the frozen default `r0` repair; the external-donor flag is retained.
- Nominal readiness is calculated under `ω₀`; robust readiness separately evaluates `ω_delay`, `ω_loss_E`, and `ω_loss_M` from independent copies of the same stage-4 snapshot.
- Task 2 execution is run separately from readiness estimation. The predictor cannot mutate the physical state because the state and resource structures are immutable; a state digest is also checked before and after prediction.

### Exact finite analyses

- `G0`: exact controlled reachable closure for the declared intervention family, with a two-intervention depth limit. X27-B-LITE closure includes all three restoration arms and all four disturbance contexts. The report stores the exact closure count and a SHA-256 digest of sorted state hashes, rather than embedding thousands of raw hashes; closure is deterministically regenerated from the committed kernel.
- `H-Q`: exact partition refinement on the finite controlled state graph. Stages outside the decision region remain operational helper states; the reported equivalence classes are restricted to decision stages `σ∈{1,2,5,6}`. Terminal states are outcome leaves, not members of the partition domain. In B-LITE, the pre-execution `(V_nom,V_rob)` diagnostic output is included in the future signature. The legacy B-LITE graph is explicitly labelled `LEGACY_R2_LIKE_CAUSAL_M_PROD_READ`: `continue` evaluates readiness with `causal_prod_read=True` and the graph permits `M_prod` interventions. Its old class count is a scoped reproduction only, not an R1 result, not a frozen H-Q result, and not transferable to v0.5.
- The partition routine accepts deterministic transitions or exact finite transition laws whose probability masses are non-negative `int`/`Fraction` values summing exactly to one. `float`, `bool`, negative, empty, and non-normalized laws are rejected. The current experiment kernel is deterministic.
- `E2`: six evaluator checks, including exact factorial design rank, null/positive controls, exact unbinned resolution and independent direct TV calculation.
- `PC1–PC9` and `NC1–NC14` software controls, including nested-provenance purity checks.

## 3. Executable finite-model conventions in this implementation

The executable parameter manifest is `spec/model_manifest.json`. The principal numerical conventions are:

| Operation | Cost `(E,M,W,U)` | Byproduct `(E,M,W,U)` |
|---|---:|---:|
| Read Task 1 / Task 2 | `(0,0,0,0)` | `(0,0,0,0)` |
| Task 1 | `(1,0,0,0)` | `(0,0,1,0)` |
| Task 2 | `(1,0,0,0)` | `(0,0,1,0)` |
| Repair `r0` | `(1,1,0,0)` | `(0,0,1,0)` |
| Repair `r1` | `(1,1,0,0)` | `(0,0,1,1)` |
| External injection | inflow `(1,1,0,0)` | — |

All resource capacities remain 3 in this regression-only version and the initial D stock is `(3,2,0,0)`. The component capacity `(5,3,3,3)` and dose sweep belong to the separate v0.5 redesign and are deliberately not implemented here. The order is inflow → capacity/spill → atomic cost check → deduction → byproduct → capacity/spill. A cost failure does not partially deduct resources or create byproducts. An already committed inflow remains a separately recorded event. Every operation also emits a per-operation ledger event containing its pre-state, inflow, cost, byproduct, post-state, both spill vectors and exhaustion status; each disturbance loss records its before/after vector and applicability.

The checksum convention is fixed here as `h(s)=1-s`. Task output is the semantic bit read from `M_task`. A successful Task 1 wears the apparatus; a successful repair restores its health. These are concrete executable assumptions, not deductions from a more general physical theory.

## 4. Current software diagnostic result

On the committed reference code, the local software suite currently reports:

| Check | Result |
|---|---:|
| Unit tests | 41 / 41 passed (current validation run) |
| X27-A G0 reachable physical states | 132 / 350,000 — PASS |
| X27-B-LITE G0 reachable physical states | 6,752 / 350,000 — PASS |
| X27-A H-Q | 11-class historical scoped reproduction over 128 decision nodes; not a frozen H-Q result |
| X27-B-LITE H-Q | 79-class historical R2-like reproduction over 832 decision nodes; explicitly not R1 and not publishable as a frozen H-Q result |
| E2 evaluator checks | 6 / 6 passed |
| Positive controls | 9 / 9 passed |
| Negative controls | 14 / 14 passed (current validation run) |

The deterministic reference-kernel outcomes are:

| B-LITE condition | Task 2 | `V_nom` | `V_rob` | Final resource `(E,M,W,U)` |
|---|---:|---:|---:|---:|
| `R0` | FAIL (`APPARATUS_DEGRADED`) | 0 | 0 | `(2,2,1,0)` |
| `R_ext` | PASS | 1 | 1 | `(1,2,3,0)` |
| `R_int`, fixed `r0` | PASS | 1 | 0 | `(0,1,3,0)` |
| `R_int`, causal `M_prod=r0` | PASS | 1 | 0 | `(0,1,3,0)` |
| `R_int`, causal `M_prod=r1` | PASS | 1 | 0 | `(0,1,3,1)` |

The `ω_loss_E` scenario is the robust-readiness failure in R-int: the single remaining energy unit is removed before Task 2. `ω_loss_M` does not prevent Task 2 because Task 2 has no material cost in this manifest. The legacy `r0/r1` full joint profile distance is 1 and includes task functions/statuses, finish time, full resource vector, apparatus state and readiness. In v0.4.2 the only outcome component differing in that legacy R2 contrast is still `U`; the full-profile computation is now explicit and independently checked; the report also identifies `R_final` as the sole differing field and `U` as the sole differing resource component. `functional_outcome_difference_detected=false`, so this is not evidence of a functional repair contrast. The new health/load functional contrast belongs to v0.5.

These outputs verify that the **implemented finite kernel** has the announced behavior. In particular, they are not independent evidence that a physical system uses memory, repairs hardware, or sustains itself.

## 5. Producer C boundary

This package implements the agreed variant B: production and transfer by C are trusted exogenous prehistory. The trace records object-specific memory, payload and apparatus provenance. Only a C-created A1 receives `C_produce_event_exogenous` and `C_apparatus_transfer_event_exogenous`; A2 is attributed to the test fixture; A0 is recorded as absent. Foreign memory creators are not logged as C writes. `production_and_transfer_simulated=false` remains explicit. Their production costs are not charged against D's post-start autonomy.

Allowed conclusion: D uses pre-transferred content and apparatus with declared provenance in this finite model.  
Not allowed: this experiment simulates or proves C's production and transfer mechanism.

## 6. Readiness-estimator isolation

The regression repair is implemented at two levels:

1. `State`, `ResourceVector`, `Apparatus`, records and operations are immutable dataclasses; transitions return new states.
2. `estimate_readiness` deep-copies the stage-4 snapshot per scenario, evaluates all scenarios before aggregation, repeats the scenario set in reverse order, and compares state hashes before and after.

`NC10` deliberately injects a top-level illicit mutation. `NC13` mutates nested provenance/identity fields of each state record and apparatus on disposable stage-4 snapshots; every mutation must produce `RUN_INVALID_SIDE_CHANNEL_LEAK`. `NC11` checks order independence, `NC12` requires all three stress results, and `NC14` distinguishes checksum integrity errors from genuinely absent read events.

## 7. v0.4.3 regression repairs (no v0.5 redesign)

- F1: `estimate_readiness` requires the exact three-member stress set; empty, duplicate, incomplete, and extra scenarios raise instead of allowing vacuous `all(())`.
- F2: state digest serializes every nested dataclass field recursively, including record creator IDs, record IDs and versions.
- F3: token specificity is reported in both directions (`token-original` and `token-substitute`) and separately from original-A1 necessity.
- F4/F15 estimator contract: TV and transition laws accept only non-negative `int`/`Fraction` masses, require exact normalization, and reject floats/bools.
- F5: corrupted Task-1 records preserve `INTEGRITY_ERROR`; absent read events remain `MISSING_READ_EVENT`.
- F6: delay start/end are explicit events; the Task-2 read timestamp follows delay completion.
- F7: PC7 computes TV over the full R2 joint profile and checks it against an independent direct-sum implementation.
- F8: exogenous provenance is object-specific for C-created A1, fixture-provided A2 and absent A0.
- F9/F10: H-Q output separates `O_D`, `O_eval` and `J_trace`, and labels the legacy B-LITE result as R2-like and not transferable to R1. The historical 11/79 counts are not accepted as frozen H-Q results.
- NC13: nested-provenance/state-identity mutations are detected by the stage-4 purity guard. NC14 separately tests integrity-error versus missing-read status.

The redesign items F11–F14 and new A2 calibration design remain outside this v0.4.3 branch. In particular, this branch retains the old binary apparatus health and scalar capacity 3; no v0.5 health/load or component-capacity semantics are backported.

## 8. What remains open before DESIGN_FROZEN

This package is a reference implementation and technical diagnostic, not a freeze package. Before freezing, the protocol owner must accept the concrete conventions in `spec/model_manifest.json`, then the specification and kernel hashes must be fixed together. In particular:

- `h(s)=1-s` and the operational meaning of the binary task result are implementation choices.
- The costs of C's write/production/transfer remain outside scope under provenance variant B.
- `R_ext` is intentionally resource-advantaged and is not a cost-matched comparison with `R_int`.
- The default H-A-token mechanism is absent; baseline status remains `NOT_CLAIMED`.
- The model is deterministic; stochastic probabilities, tolerances, MDE and Monte Carlo power analysis are not activated.
- The exact H-Q implementation is stage-local: a `do(...)` action is available at its declared eligible stage, with at most two such actions on a path. It is not a queued command sent earlier and held pending. Nondecision stages `σ∈{0,3,4}` are operational helper nodes for exact refinement; the historical partition projection reports `σ∈{1,2,5,6}`. Terminal outcomes are compared as output leaves, never as partition members. The historical 11/79 numbers are scoped reproductions only and are not frozen results; the B-LITE result is R2-like because `causal_prod_read=True` is explicit in `continue` and M_prod interventions are allowed. Separate R1/R2 observables and partitions belong to the v0.5 redesign.
- This implementation does not include X27-B-FULL recycling, resource reproduction, D2, new-record creation/R063, or X28.

Therefore the software checks do **not** authorize G7. Current protocol status stays `NOT_FROZEN / MAIN_RUN_NOT_EXECUTED`.



## Blob 69c9e11bce6aa0f99ca2efb772486482b56de45d

Paths:
- `experiments/X27_PACKAGES_20261110/v051/.github-workflow-template/README.md`

### Verbatim content

# GitHub Actions workflow template

The canonical workflow must be installed at the **repository root** as
`.github/workflows/x27-v051-tests.yml`. A nested workflow inside this experiment
folder is not activated by GitHub Actions. The v0.5.1 publication branch includes
that canonical workflow at the repository root.



## Blob c4a45ed97dfc5297be17be689aa54ba8b1c81c93

Paths:
- `experiments/X27_PACKAGES_20261110/v051/README.md`

### Verbatim content

# X27_U010_V03 — v0.5.1 Oracle / Policy / Repair / Dose Reference Model

**Version:** `0.5.1`  
**Status:** `DESIGN_DRAFT / NOT_FROZEN / MAIN_RUN_NOT_EXECUTED`  
**Validation:** software smoke only  
**Physical mechanism:** not established

This is a **new experimental model**, not a silent patch of v0.4.3. The v0.4.3 regression ZIP is retained as a separate baseline reference; the uploaded archive was executed before this implementation and its 41 tests passed. See `REGRESSION_BASELINE_v043.md`.

## Install and reproduce

Python 3.10+, standard library only.

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -e .
python -m unittest discover -s tests -v
python -m compileall -q src tests
x27v051 smoke --output validation
```

Without installation:

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
PYTHONPATH=src python -m compileall -q src tests
PYTHONPATH=src python -m x27v051.cli smoke --output validation
```

## Implemented model

### D1 — independent oracle

- Evaluator task cases live in `x27v051.oracle`. The execution transition kernel `engine.py` does not import `oracle.py` or `evaluation.py`, has no evaluator-key/target/tau fields, and `run_b_lite()` has no evaluator parameter.
- `evaluation.py` is the evaluator-side composition layer: it joins the hidden evaluator case to an already-produced execution result and computes `Y_correct` afterwards. Oracle correctness is absent from `BState`, `Task2Result`, readiness and resource transitions.
- The oracle computes `Y* = f_oracle(tau, p)`. The executor receives only `p` as `public_input`; it never receives `tau`, evaluator key, opaque identifier, oracle target, state, resource vector or trace.
- Memory/payload values are not placed in the observation in advance. A policy must explicitly call its granted `read_task_memory()` or `read_residual_payload()` capability; that call creates the source-specific read event. A policy cannot call the ungranted source capability. The causal validator binds record ID, version and creator ID across provenance, transfer, receipt, source-off, read and action.
- The two challenge cases have identical public input and different evaluator-only targets (0/1). This tests a controlled information bottleneck. It is not a general task suite. Because `public_hint` is fixed to 0, `pi_fixed` and `pi_input` are behaviorally identical in this specific challenge; this redundancy is an explicit limitation, not evidence of distinct policy capability.
- Each matrix row separates `readout_value`, `action_operand`, `Y_action`, `Y_correct`, `readout_fidelity`, source-specific read trace and status. Memory/payload alignment with the oracle target is independently computed from `f_oracle(tau,p)`.
- The causal-use validator checks matching `record_id` and `version` across producer provenance, transfer, D receipt/accessibility, `source_off`, source-specific read and action binding. It rejects a read from a different record even when a generic read/action sequence is present.
- Task 1 and Task 2 in B-LITE also record `Y_action` and `Y_correct` independently from the mechanical execution status. A task can execute successfully while producing an oracle-incorrect answer.

### D2 — candidate policy repertoire

The 40-row factorial capability matrix consists of 2 evaluator cases × 5 candidate policies × 4 `(M_task,P_res)` cells. Candidate policies are `pi_M`, `pi_P`, `pi_fixed`, `pi_none`, and `pi_input`. The legacy `pi_0_legacy` memory readout is evaluated separately and does not inflate the 40-cell matrix. Policy selection is `CAPABILITY_ONLY`; no validation/test selector is claimed. `pi_fixed` and `pi_input` emit the same value in this particular challenge because `public_hint` is always 0; the current task set therefore does not demonstrate a distinct public-input-only behavior. B-LITE retains a fixed, explicit M_task readout controller for the repair/readiness experiment; it is not a policy-selection experiment and does not use the five-policy capability matrix to choose its controller.

### D3/D4 — health and functional R2

Apparatus health is `h∈{0,1,2}`. Task 1 changes `2→1`; `r0` sets `h'=1`; `r1` sets `h'=2`; successful Task 2 decrements health by one. Task 2 success is the conjunction of valid memory read, adequate health, resources and time.

Exact functional contrasts:

| Task 2 load | r0 | r1 | `TV_func` | `TV_state_profile` |
|---|---|---|---:|---:|
| `ell=1` | SUCCESS, final h=0 | SUCCESS, final h=1 | 0 | 1 |
| `ell=2` | APPARATUS_DEGRADED | SUCCESS, final h=1 | 1 | 1 |

R2 requires `TV_func(ell=2)=1`, `TV_func(ell=1)=0`, and a causal `M_prod` read→repair-action trace. TV_state_profile is the predeclared evaluator-visible post-task profile (execution/status/action, final health, finish time, resources), not the complete hidden Markov state. It is diagnostic only; full hidden-state TV is not computed.

**Important limitation:** after Task 1 leaves `h=1`, `r0` sets `h'=1`; therefore its health gain is zero. At ordinary load 1, R0 without any repair also succeeds. The smoke report explicitly returns `R1_FUNCTIONAL_BENEFIT=NOT_DEMONSTRATED_FOR_r0_UNDER_D3_RULES`. In the reference dose-3 comparison, no-repair R0 also succeeds at load 1 and has `V_rob=1`, while repaired R_int/r0 has `V_rob=0` because it spends the energy reserve that R0 retains. Thus this model does not show a functional benefit of r0; under the selected resource costs it can reduce robustness. No extra wear event is invented to force an R1 PASS. The design owner must resolve this before freeze if R1 is intended to demonstrate a functional repair benefit.

### D5 — component resources and dose response

Capacity is `(4,3,3,3)` and the initial dose is `R_D^(0)(E)=(E,2,0,0)`, `E∈{1,2,3,4}`. Costs/byproducts:

| Operation | Cost `(E,M,W,U)` | Byproduct `(E,M,W,U)` |
|---|---:|---:|
| Read Task 1 / 2 | `(0,0,0,0)` | `(0,0,0,0)` |
| Task 1 / 2 | `(1,0,0,0)` | `(0,0,1,0)` |
| Repair r0 / r1 | `(1,1,0,0)` | `(0,0,1,0)` |
| External injection | Inflow `(1,1,0,0)` | — |

The single component-capacity function is used by every operation. Resource mutation order is inflow → cap/spill → atomic cost check → deduction → byproduct → cap/spill. The exact R-int/r0 sweep computes nominal threshold 3 and robust threshold 4 from the defined stress set. The thresholds are not hard-coded into the estimator.

### D6 — exact arithmetic

Only integer and `Fraction` probability masses are accepted. Booleans, floats, negative masses, empty and unnormalized distributions are rejected. TV uses exact arithmetic and an independent direct-sum check verifies support-union calculation.

### D7 — H-Q

- `O_D`, `O_eval`, and diagnostic `J_trace` are separate.
- The intervention alphabet is stage-qualified, non-queued and limited to two interventions.
- Every generated complete schedule explicitly advances through stages 0–6 with one `continue@stage_k` token per stage. Same-stage interventions may co-occur only on distinct controlled variables; contradictory duplicate controls are excluded.
- The exact partition-refinement algorithm is implemented and unit-tested.
- **The complete v0.5.1 model adapter and four published H-Q partitions (task/control/R1/R2) are not yet independently validated.** The report labels them `NOT_EVALUATED_ADAPTER_PENDING`; the generic algorithm test is not represented as a model H-Q PASS.

## Software boundary tests

The static audit checks both sides of the boundary: production policies do not import oracle/engine/state modules; the executor engine does not import oracle/evaluation modules or contain evaluator identifiers; and `run_b_lite()` has no evaluator argument. Runtime probes block evaluator-only fields and ungranted source capabilities. This is architectural separation against accidental access in the declared code path, **not** process isolation against arbitrary hostile Python. `evaluation.py` is explicitly evaluator-side and may import both the oracle and execution result types.

## Additional controls

- NC13: digest immediately before/after readiness estimator call, including nested provenance fields; deliberate nested mutation must change the digest.
- NC15: 200 unique opaque identifiers, fixed RNG seed `51015`, balanced targets 100/100, exact 100/200 accuracy for input-only baseline and action invariance under ID relabelling. This is a deterministic balanced-design control, not a statistical generalization estimate.
- NC16: static policy AST/import audit and runtime probes for oracle, evaluator ID, target, state, resources, trace and production-memory fields. It is an accidental-access guard, not a secure sandbox for arbitrary hostile Python.
- A2 calibration is computed against declared fixture probes, not assigned as unconditional `True` flags. It remains a model-internal calibration, not a physical lab calibration.

## Outputs

`x27v051 smoke --output validation` generates:

- `CAPABILITY_MATRIX.csv` — 40 factorial rows (2 evaluator-only task cases × 5 candidate policies × 4 M×P cells; A1 held fixed);
- `CAPABILITY_FACTORIAL_CONTRASTS.json` — exact full-joint-profile M/P TV contrasts per evaluator case and candidate policy;
- `APPARATUS_CLASS_CONTRAST.json` — A0/A1/A2 class necessity contrast with public-input-only probe and apparatus-use/provenance traces;
- `PI0_LEGACY_BASELINE.csv` — separate compatibility baseline;
- `NC13_RESULTS.json`, `NC15_RESULTS.json`, `NC16_RESULTS.json`;
- `NC14` integrity-vs-missing-read check is included in `NEGATIVE_CONTROLS.json`;
- `A2_CALIBRATION_RESULTS.json`, `E2_EXACT_VALIDATION.json`;
- `DOSE_SWEEP.json`, `R2_FUNCTIONAL_CONTRAST.json`, `R1_FUNCTIONAL_LIMITATION.json`;
- `HQ_INTERVENTION_SEQUENCES.json`, `HQ_OBSERVABLES.json`;
- positive/negative controls, `SMOKE_REPORT.json` and `SHA256SUMS.txt`.

See also [`SCOPE_LIMITATIONS_v051.md`](SCOPE_LIMITATIONS_v051.md) for explicit interpretation boundaries, especially the unresolved R1 functional-benefit issue.

## Freeze blockers

Current checked source build: **42/42 unit tests passed**, `compileall` PASS, and the fresh `smoke` report marks `software_smoke_pass=true`. The smoke build is not a scientific main run. Before `DESIGN_FROZEN` and G7, the project still needs:

1. owner decision on the R1 zero-health-gain/repair-necessity limitation;
2. independent review of oracle task semantics and target table;
3. full H-Q transition adapter and four separate model partitions;
4. exact G0 reachable closure for the complete frozen intervention kernel;
5. independent source/manifest audit and reproducible hash freeze.

X27-B-FULL recycling, resource reproduction, D2, new-record creation/R063 and X28 are not implemented here. Producer C production/transfer remains trusted prehistory. All PASS results are software-model properties, not evidence of a physical mechanism.



## Blob 5862095e7013b6cc31db00ba30069a5a44030d9a

Paths:
- `experiments/e002e/README.md`

### Verbatim content

# E002e — объединённый концепт v003

**Статус: G,baseline,F2 выполнены и проверены через GitHub. G:92 случая,
4,755с при6с; baseline:24полных случая,375,188с при383с; F2:20полных
случаев,29,288с при34с; все три гейта PASS. В F2 восемь количественных
прогнозов G1 опровергнуты, десять дополнительных знаковых поддержаны.
Научная приёмка остаётся за пользователем.**

- [Главный итог F2 и разбор отзыва](../../analysis/E002e_F2_v001/F2_RESULT.md).
- [Новый соседский отзыв: проверка1 ноября, единственность NESS и разложение h/p](../../analysis/E002e_NEIGHBOR_REVIEW_20261101/RESULT.md).
- [Проверка F2](F2_v001_r001_verification.json), [запуск](launches/E002e_F2_v001_r001.json).

- [Статус baseline и проверенные объёмы](BASELINE_STATUS_v001.md).
- [Машинная проверка baseline](BASELINE_v001_r001_verification.json).

- [Запись запуска baseline](launches/E002e_BASELINE_v001_r001.json).
- [Проверка G](G_v001_r002_verification.json).
- [Исправление экспорта и повторная калибровка](EXPORT_FIX_RESULT_v001.md):
  162,931 с при 166 с; 42/42 теста на ВМ. Первая попытка G с неполным отчётом
  сохранена. Актуальный паспорт — [calibration_verification_exportfix.json](calibration_verification_exportfix.json).

- [Итог калибровки и бюджет — один файл](CALIBRATION_RESULT.md).
- [Проверенный паспорт, точность и бюджет](calibration_verification_final.json).
- [Готовая конфигурация G](production_G_config.json), [baseline](production_baseline_config.json).
- [Граница технического ревью](implementation_review_exportfix.json): прежнее ревью
  Copilot плюс собственная проверка последующих изменений совместимости/ресурсов;
  новое ревью Copilot этих изменений не заявляется.

Ширина провала полной модели остаётся нерешённой. F2 выполнен после проверки
baseline и фиксации предсказаний; калибровка на F2 не выполнялась.

- [Итог кода и ревью](../../analysis/E002e_CODE_v001/RESULT.md).
- [IMPLEMENTATION_SPEC.md](IMPLEMENTATION_SPEC.md) — контракт кода и этапов.
- [e002e_exp](../../e002e_exp) — вычислительное ядро и worker.
- [План проверки кода](../../analysis/E002e_CODE_v001/PLAN.md).
- [production_config.template.json](production_config.template.json) — неисполняемый до привязки проверенного ревью и калибровки шаблон.

- [CONCEPT_v003.md](CONCEPT_v003.md) — текущая самостоятельная редакция для рецензирования.
- [Разбор дымового отзыва](../../analysis/E002e_SMOKE_REVIEW_v001/RESULT.md) и [формульное приложение](../../analysis/E002e_SMOKE_REVIEW_v001/DERIVATIONS.md).
- [case_inventory_v003.json](case_inventory_v003.json) — 92 малые контрольные точки; большое ядро без изменения: 44 NESS, 94 статические/частотные правые части, 18 QRT-входов.
- [f2_prereg_predictions.template.json](f2_prereg_predictions.template.json) — только шаблон. Числовые прогнозы заполняются после объявленной обучающей части, затем закрепляются до запуска F2.

Перечисление случаев воспроизводится из корня репозитория командой `python experiments/e002e/build_inventory_v003.py`. Скрипт не собирает физический генератор и не решает NESS. Формулы отзывов проверены отдельно малыми алгебраическими примерами.

Предыдущие `CONCEPT_v002.md`, `case_inventory.json` и `build_inventory.py` сохранены без изменения. Их разбор — `analysis/E002e_INTEGRATED_REVIEW_v002/`. Более ранние материалы: `analysis/E002e_FANO_REVIEW_v001`, `analysis/E002e_SPECTRAL_REVIEW_20261031`, `analysis/DTL_MODEL_REVIEW_20261031`, `analysis/COPILOT_E002e_METHOD_v001`.



## Blob 52f5aaa4b32abdad48241888b95aeefab8a05528

Paths:
- `experiments/now_integrated_v1/README.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/code/now_integrated_v1_7c55308/experiments/now_integrated_v1/README.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/code/now_long_da72a3a/experiments/now_integrated_v1/README.md`

### Verbatim content

# NOW_INTEGRATED_CONTINUATION_V1 — патч 0.4 для ревизии

[План доработки](../../analysis/INTEGRATED_EXPERIMENT_20261107/PATCH_20261108.md)
и [пакет технической ревизии с командами](FOUR_CANDIDATE_REVIEW.md).

Это прежний опыт, расширенный на базе проверенного исходника 0.3 `ea49ebc`.
123 прежних случая сохранены; 87 добавленных дают 210 случаев, 160 контрастов,
413 задач основного состава (включая прежние 192 MC и 11 контролей).
Научная цель — способность организации хранить содержание, передавать аппарат
и восстанавливать действие на изменяющемся носителе в модели «сейчас».

Работают в коде: прежние память/W-R/производство/передача; C2 FULL Q/QI2 с реальными
пакетами; подготовленные причинные порядки и CDT-слои; платная XOR-проба в слоте B;
ON/OFF/SHAM после повреждения; полный snapshot; импорт взвешенных геометрий;
optional Serbian C++ диагностика через `--signature-library`.

Часы, инфраструктура и метрика контрольных геометрий заданы. Они не являются
равновесными ансамблями авторов. C3-D, физический reverse и обратное действие
организации на Q/I2 ещё не реализованы. Мера и j* не выдумываются.
Основные показатели задачи и цена разделены; health остаётся прежней наблюдаемой.

Статус: код написан; синтаксис/JSON/связи проверены статически. 17 новых unit-тестов
подготовлены, но автором до ревизии не исполнялись. Сохранён порядок: ревизия →
исправления → ограниченные дымовые → новая VM-калибровка → решение о main.
Диагностика Copilot: CLI и сохранённый вход в этой среде отсутствуют.

Прежние 54 теста, 18 проверок, дымовые 15,59 с и прогноз 19,45 с относятся к 0.3
на его SHA. Этот патч требует собственной проверки и калибровки. Прежние supervisor,
hard limits, контроль хешей, сохранение/возобновление и конечные бюджеты сохранены.
`PROTOCOL.json` не заморожен для main. Новая квитанция не подделывается.

[Реестр R126/R127](../../analysis/NOW_RESULTS_SYNTHESIS_20261106/RESULTS_REGISTER.md#r127)
сохраняет 127 результатов, 42 конструкции и 10 открытых связей.



## Blob 0d6cc62e6affda8d3190f04513e1b4a7e6378146

Paths:
- `infra/copilot/README.md`

### Verbatim content

## Автоматический тематический проход — 21 ноября 2026

По поручению владельца [#186](https://github.com/IgorSabirov/vm-lab/issues/186)
обновления научной документации и обсуждений автоматически поступают Copilot
для проверки связей по всем реестрам и схемам. Частичные результаты открытых
вопросов входят в тот же маршрут. GPT не отбирает очередное обновление и не
составляет за модель его тематический разбор.

Workflow `Copilot thematic review` собирает точные версии, передаёт полный
обнаруженный корпус пакетами native Auto и сохраняет отчёт, сырые ответы и
квитанцию охвата в одной отчётной ветке/черновике PR. Связи остаются предложениями.
[События, охват, сохранность и восстановление](THEMATIC_REVIEW.md).
Факт внедрения и первого исполнения фиксируется в #186 отдельно от наличия кода.

## Действующий порядок исполнения — 17 ноября 2026

Владелец выбрал **GPT собирает пакет → Copilot исполняет и чинит на GitHub →
результаты сохраняются там → GPT проверяет**. Полное распределение работы,
критерий завершения и методологические выводы:
[каноническая памятка](../METHODOLOGY_GPT_COPILOT_20261117.md).

Цепочка исполнения и публикации проверена на R130:
[run 44082471150](https://github.com/IgorSabirov/vm-lab/actions/runs/44082471150),
[PR #88](https://github.com/IgorSabirov/vm-lab/pull/88).
Использован native CLI и узкий интерфейс execute/status; существующий секрет не
переносился пользователем. Зафиксированный профиль рассчитан на R130 и не
подтверждает самостоятельный ремонт кода. Для следующего пакета сначала
сверить его конкретный вход, профиль и инструменты, затем передать задание.
Не начинать заново диагностику старого неработавшего /vm-lab или cloud assignment.
Датированные ограничения и статусы ниже описывают соответствующие прежние профили;
они не отменяют новое поручение владельца и действующую политику вычислений.

# GPT ↔ Copilot: управление реестрами и внешними моделями

## Каталог ссылок «Сейчас» — 13 ноября

Поручение владельца [#41](https://github.com/IgorSabirov/vm-lab/issues/41):
собрать реестр ссылок на готовый публичный научный код по нашей постановке.
Команда владельца в #41: `/vm-lab-catalog now-code-catalog-v1`.
[Профиль](tasks/now-code-catalog-v1.json) задаёт 15 поисковых запросов, один
каталог и две организации. Доверенный сборщик получает краткие метаданные,
сохраняет все уникальные адреса и журнал охвата. Native Auto получает также
полные RESEARCH_SCOPE и COMMON_MODEL, предлагает до 40 адресов рабочего входа.
Это расширение проверенного native маршрута; старый gh-aw поиск не используется.

Один inference до 180 s, потолок 30 AI Credits; сбор до 180 s / 80 GET.
Нет фонового AI-расписания, автоматического повтора, выполнения чужого кода или
копирования его данных. Полнота GitHub не заявляется. Полный ответ и найденные
адреса сохраняются при ошибке; сначала восстанавливать их, а не повторять inference.
Publisher пишет только семь файлов в infra/external/catalog/ и создаёт draft PR.
Включение в этот каталог не меняет научные статусы и принятые upstream pins.
Факт исполнения и публикации устанавливать по run/PR, не по наличию команды.

Первый каталог: [628 адресов / 28 подсказок](../external/catalog/INDEX.md).
Run 43417060531 собрал 627 адресов и сохранил ответ native Auto за 51.038 s.
Восстановление проверяет закреплённые хеши artifact 14032975640 командой
`python infra/copilot_catalog.py recover --output PATH_TO_ORIGINAL_ARTIFACT`.
Метка correlations допустима как навигация; сам прочитанный каталог добавлен
отдельной ссылкой. RAW_RESPONSE не изменён. Новый inference не выполнялся.
Замечания модели о научных ограничениях сохранены в исходном JSON, но не
объявлены выводами каталога. Роль Copilot — администрирование и поиск ссылок.

## Обзор шести направлений — 12 ноября

Поручение [#30](https://github.com/IgorSabirov/vm-lab/issues/30): доработать и запустить
текущую сборку для CCC+TL, Anthropic, Serbian, IsingCauset, CDT и ADD.
Рабочий native Auto расширен отдельным профилем
[`tasks/six-models-v1.json`](tasks/six-models-v1.json). Команда владельца в #30:
`/vm-lab-review six-models-v1`.

Доверенный сборщик читает точные карточки R126–R129, выбранные фрагменты отчётов
с диапазонами строк и хешами, текущие рёбра и DRAFT-контракты. Он повторяет только
два коротких существующих расчёта: символические тождества CCC и формулы Anthropic.
Старые квитанции не перезаписываются. Остальные результаты переиспользуются с
перечнем невыполненных расчётов. Это запуск сравнительного разбора, не полного
космологического/ансамблевого эксперимента.

Один вызов Copilot: native Auto, без инструментов/секретов записи, до 180 s,
потолок 30 AI Credits (не цена запуска), без автоматического повтора.
Модель возвращает JSON: шесть ролей, 1–8 предложений связей, 1–3 различающих теста.
Проверяются известные узлы и пути свидетельств, но истинность выводов остаётся
предметом содержательной проверки. Предложения не становятся рёбрами реестра.
Actions публикует фиксированные REPORT/ANALYSIS/CONTEXT/RECEIPT в одном draft PR;
последующий workflow проверяет его точный SHA. Повтор при существующем результате
блокируется до inference. При сбое сначала читать сохранённый artifact, не вызывать
модель заново. Публикация проверена только после фактического run/PR, ссылки — в #30.

CCC_SPARC теперь включён в существующий монитор GitHub. Публикации Anthropic и
сербский архив остаются закреплёнными источниками без автоматического опроса версий.
Универсальный поиск и редактор реестров через прежний gh-aw этим не объявляются исправными.

**Фактическое состояние, 12 ноября:** исходный `/vm-lab` оператор через gh-aw
не прошёл первый inference и не опубликовал PR. Прежнее утверждение о его готовности
на Free было преждевременным. Тот же PAT и CLI 1.0.103 успешно ответили через
штатный native Auto за 3,299 s: [контроль 43229879097](https://github.com/IgorSabirov/vm-lab/actions/runs/43229879097).
Токен менять не требуется. [Диагноз и граница вывода](reports/CONNECTION_DIAGNOSIS_20261112.md).

Ограниченный рабочий кандидат для первой задачи: владелец отправляет
`/vm-lab-native-pilot` в Issue #16. Доверенный сборщик читает закреплённые источники
и запускает проверки; native Auto получает только JSON-контекст без инструментов;
отдельный publisher создаёт draft PR с двумя фиксированными файлами отчёта.
Проверяется фактический SHA PR. Это проверка полезного пути до публикации,
а не готовый универсальный редактор реестров. Повтор при существующем PR/отчёте
блокируется до обращения к модели. Ни VM, ни платная подписка не включаются.

Первый отчёт уже получен за 21,379 s и сохранён в main через
[PR #25](https://github.com/IgorSabirov/vm-lab/pull/25). При первом запуске Actions
создал ветку, но открытие PR вернуло 403 из-за настройки разрешений репозитория;
тот PR открыл GPT через подключение владельца. После изменения настройки
`/vm-lab-native-publish` в Issue #16 проверяет только публикацию: сверяет хеш
сохранённого отчёта и открывает отдельный draft PR с `PUBLICATION_CHECK.json`.
Модель не вызывается. Общий publisher умеет продолжить после частичного сбоя:
проверяет дерево/родителя существующей ветки, сохраняет чужие изменения и
переиспользует уже открытый PR. В квитанции нет преждевременного PASS:
факт публикации устанавливается по автору PR и связанному запуску Actions.

Поручение владельца от 12 ноября 2026, [задача #14](https://github.com/IgorSabirov/vm-lab/issues/14).
Copilot получает ответственность за техническое ведение реестров, поиск публичных
реализаций и подготовку их интеграции. GPT формулирует научную задачу, проверяет
содержательный результат и обсуждает противоречия. Пользователь принимает научные
выводы. ВМ оставлена резервом; подходящие разрешённые проверки выполняются в GitHub.

## Как передать задачу без ручного переноса между моделями

GPT создаёт Issue или комментарий **от имени владельца**, начинающийся с `/vm-lab`.
Пример готовой команды:

```text
/vm-lab
Задача: проверь связи result:R122 с question:U010 и реестром предпосылок.
Используй текущий main и укажи его полный SHA. Новую физическую трактовку не принимай.
Исправь только доказуемые ошибки навигации/синхронизации. Для новых смысловых связей
укажи точный источник, основание и границу. Пересобери производные представления,
выполни проверки и опубликуй один draft PR с отчётом.
```

Для поиска внешних моделей:

```text
/vm-lab
Найди до пяти публичных реализаций совместной динамики меток и контактной структуры
для question:U010/result:R122. Сначала прочитай существующий SOURCE_INDEX, исключи
дубли. До трёх запросов поиска. Проверь commit, лицензию, реализованный закон,
авторский контроль и какие предпосылки даны. Не исполняй внешний код. Сохрани
сравнение, отвергнутые варианты и обоснованные предложения связей в draft PR.
```

Workflow [Copilot repository operator](../../.github/workflows/copilot-operator.md)
компилируется штатным **GitHub Agentic Workflows** и исполняется независимо от чата.
Принимаются команды администратора; случайный посетитель публичного репозитория
не получает право расходовать квоту. Доступны и ручные Actions → Run workflow.
Ссылки на Issue/PR автоматически попадают в [наш Project](https://github.com/users/IgorSabirov/projects/2).

Цепочка: задача → чтение реестров/поиск GitHub → правки в рабочем каталоге →
проверки → проверка выходного патча → draft PR → проверка его точного SHA → GPT.
Открытый PR и его отчёт — место обратной связи. Новый уточняющий `/vm-lab` запрос
должен ссылаться на него и содержать новый довод, а не повторять прежнее поручение.

## Что выполняет автоматизация

| Обязанность | Реализация и граница |
|---|---|
| Читать карточки и связи | `tools/copilot_context.py summary/card/neighbors/sources`; существующий INDEX, 66 предпосылок и SOURCE_INDEX, без нового научного реестра |
| Искать публичные модели | Встроенный GitHub MCP: поиск репозиториев, чтение файлов и коммитов; поиск не означает воспроизведение результата |
| Вести реестры | Пары Markdown/JSON, доказуемые исправления, компилятор связей, предложения новых связей с источником |
| Готовить интеграцию | Проверенные метаданные, точный upstream SHA, лицензия, DRAFT-контракт и явные неизвестные критерии |
| Исполнять проверки | Ограниченный набор команд и существующие тесты на GitHub-hosted Ubuntu; внешнее содержимое не исполняется автоматически |
| Публиковать | Один draft PR через safe outputs; модель не получает write-token репозитория |
| Проверять опубликованное | `copilot-pr-validation.yml` находит PR по ссылке на исходный run и проверяет его фактический head SHA без секретов |
| Продолжать после обрыва чата | GitHub run и артефакты; сначала забрать тот же результат, не отправлять дубликат |

Автоматический оператор может публиковать только реестровые файлы, DRAFT-контракты
и `infra/copilot/reports/`. Исполнимые адаптеры и новые расчёты идут отдельной
согласованной задачей/PR. Нативный профиль `external-models` подготовлен и для такой
работы в CLI/IDE или платном Cloud Agent. Это граница первой роли, не ограничение
на всю последующую интеграцию. Подключение к ВМ не требуется для работы оператора.

Нет автоматического научного PASS, закрытия U/N, смены исходного закона, обновления
принятых upstream pins или merge. Предполагаемое знание Copilot о GitHub не заменяет
проверку актуального файла. PR от GITHUB_TOKEN сам не запускает обычный PR CI:
поэтому добавлена отдельная проверка точного SHA. Она не подменяет `merge-gate`;
когда GPT переводит проверенный PR из draft в ready, обычный PR pipeline стартует
от пользовательского действия и должен пройти до слияния.

## Free сейчас, Pro+ потом

Проверено по официальной документации 12 ноября 2026.

| | Free | Pro+ |
|---|---|---|
| CLI и наш Agentic Workflow | Native CLI проверен; прежний gh-aw оператор неработоспособен в проверенной конфигурации | Доступность тарифа не заменяет проверку нашего оператора |
| Выбор модели | Штатный native Auto; наличие модели в каталоге не доказывает доступ к явному выбору | Можно выбрать доступную аккаунту модель |
| Облачное назначение Issue агенту и GitHub PR Code Review | Не включены в Free | Включены |
| Цена подписки | $0 | $39/месяц |
| AI Credits | Ограниченный объём; не фиксируем неподтверждённое число запросов | 3900 базовых + 3100 flex = 7000 на дату проверки; flex может меняться |

Native Auto на Free проверен прямым запросом; готовность всего оператора отдельно
подтверждается опубликованным результатом. Pro также
даёт cloud/review за $10; Pro+ расширяет объём и выбор моделей. Переключение тарифа
не меняет научные полномочия и не требует миграции реестров.

Наш экономный профиль: `gpt-5.6-luna-free-auto`, до 12 ходов, 30 AI Credits на основной агентский run,
до 60 за 24 часа для основного workflow; проверка выходов имеет отдельный предел
10 AI Credits. Это **не общая квота подписки** и не точная стоимость запуска.
Суммарный расход включает оба этапа; фактическую стоимость брать из run accounting.
Нет AI-опроса каждого push, расписания AI-поиска и автоматического повторения целой
сессии (`max-retries: 0`). Уже работающий монитор upstream продолжает дешёвую
проверку метаданных по своему расписанию. Повторный run после UNKNOWN требует
сначала просмотра прежних журналов. Ограничения бюджета/времени объявлены заранее.

Основной агентский шаг — до 6 минут; job — до 10, остальные jobs ограничены явно.
Логи/артефакты хранятся 7 дней; полезный итог сохраняется в PR. Ни тариф, ни платные
превышения автоматизация не включает. На платном плане владелец сохраняет бюджет
дополнительного расхода равным нулю, если не разрешил иное. Мы не утверждаем, что
эта настройка аккаунта уже проверена или изменена данным PR.

В публичном vm-lab стандартные GitHub-hosted runners бесплатны по текущим правилам
Actions. Хранилище артефактов, larger runners и облачные песочницы имеют отдельные
правила оплаты. Подписка Copilot не покупает неограниченные вычисления. Для наших
небольших CPU-проверок используем Actions; иной ресурс/время сначала оцениваем,
ВМ остаётся резервом. Происхождение результата и численная проверка сохраняются.

## Единственная необходимая авторизация для личного репозитория

1. Создать [fine-grained PAT](https://github.com/settings/personal-access-tokens/new?name=vm-lab-Copilot&description=vm-lab+Copilot+inference&copilot_requests=read)
   от личного аккаунта IgorSabirov: **Account permissions → Copilot Requests: Read**.
   Ему не нужны права записи содержимого проекта.
2. Сохранить в [Actions secret репозитория](https://github.com/IgorSabirov/vm-lab/settings/secrets/actions/new)
   с именем **`COPILOT_GITHUB_TOKEN`**. Само значение в чат не отправлять.
3. Выполнить preflight и первую `/vm-lab` задачу. Наличие секрета —
   `AUTH_CONFIGURED_NOT_VERIFIED`; только завершённый содержательный ответ
   подтверждает inference. Остаток квоты и доступ аккаунта заранее не выдумываются.

`PROJECTS_TOKEN` и обычный `GITHUB_TOKEN` не заменяют этот вход. Новый режим
`copilot-requests: write` у gh-aw рассчитан на централизованный биллинг организации;
для личного репозитория он не включён. Дополнительного широкого PAT для создания
PR не требуется: write-permissions получает отдельный safe-output job.

Проверка 12 ноября: [run 43218679499](https://github.com/IgorSabirov/vm-lab/actions/runs/43218679499)
подтвердил наличие Actions secret; inference ещё не проверен. Установка явно
заданного CLI 1.0.105 остановилась: setup action не содержит проверенного хеша
его манифеста. Для нового оператора закреплены CLI **1.0.103** и SHA256 манифеста
из `github/gh-aw@399a445fe2d8926c616b54b1b82a16b5b2be4445`,
`pkg/constants/version_constants.go` / `actions/setup/sh/release_integrity.sh`.
Проверка целостности не отключается. Версия прежнего изолированного bridge ниже
описывает его историю, а не установку нового оператора.

[Run 43223223333](https://github.com/IgorSabirov/vm-lab/actions/runs/43223223333)
подтвердил доступ к каталогу после добавления Copilot Requests. Но gh-aw 1.2.2
развернул `model: auto` в `claude-sonnet-5.5`; запрос завершился 502 без ответа.
Это не доказательство исчерпания квоты. Для обоих этапов выбран точный маршрут
`gpt-5.6-luna-free-auto`, фактически объявленный Copilot в артефакте `agent`
(13947665425), `sandbox/firewall/logs/api-proxy-logs/models.json`.
Он избегает подстановки общего gh-aw alias. Доступность каталога не доказывает
успешность inference: результат следующего пилота фиксируется в #16. Утверждение
о бесплатности сверх лимитов или о гарантированной совместимости не делается.

## История, проверка полезности и сопровождение

Адресная диагностика inference: владелец может отправить ровно `/vm-lab-diagnose`
в комментарии Issue. Workflow `Copilot native inference diagnostic` выполняет
один фиксированный запрос через native CLI 1.0.103 с `--model auto`, без gh-aw
API proxy, инструментов, файлов проекта или custom instructions. Предел: 30 AI Credits (минимум, принимаемый CLI) и 120 секунд.
Это потолок, не ожидаемая стоимость одного короткого ответа. Он не изменяет защиту рабочего оператора, не создаёт PR,
не покупает квоту и не принимает произвольный prompt. Артефакт
`copilot-native-control` содержит только краткий ответ/ошибку с удалением токена.
Это различающий контроль для 502; `NATIVE_INFERENCE_PASS` ещё не означает,
что рабочая цепочка ведения реестра прошла end-to-end.

Сохранён [изолированный мост](../copilot_bridge.py): CLI 1.0.105, без tools и скрытого
чтения проекта. Его прежний протокол [COPILOT.md](../../COPILOT.md) действует для
текстовых рецензий. Новая роль оператора не переделывает этот режим в агента ВМ.

Исторические полезные результаты: [дефект проверки эрмитовости](../../analysis/COPILOT_RESEARCH_PILOT_v001/RESULT.md),
[проверка предложенной оптимизации](../../analysis/COPILOT_OPPORTUNITY_v001/RESULT.md),
[двухходовая сессия](../../analysis/COPILOT_RELIABILITY_v001/RESULT.md).
В последнем случае возобновление доказано между завершёнными процессами, не после
утраты машины. В новом контуре устойчивость обеспечивает GitHub Actions, а не UUID
локального процесса. Производительность предложения проверяется измерением:
один совет Copilot ранее замедлял RHS в 16–30 раз, затем был отозван.

Для каждого пилота сохранять: найденные и подтверждённые дефекты, отвергнутые
замечания, реально принятые изменения, время и измеренный расход, оставшиеся
неизвестные. Число ответов/PR не является мерой научной продуктивности.

Компилятор gh-aw 1.2.2 закреплён на `399a445fe2d8926c616b54b1b82a16b5b2be4445`.
`tools/compile_copilot_workflow.py --compiler /path/to/verified/linux-amd64`
проверяет SHA256 бинарника, компилирует, ограничивает все framework jobs и срок
артефактов, записывает `COMPILE.json`. CI сверяет хеш исходника и lock-файла и
обычную workflow policy; для сгенерированного YAML исключений из policy нет.
Новый compiler/CLI не обновлять вслепую. Ограничения в тексте prompt (например,
число прочитанных файлов) не выдавать за отдельный технически enforced лимит.

Источники:
- [Тарифы](https://github.com/features/copilot/plans)
- [CLI в Actions](https://docs.github.com/en/copilot/how-tos/copilot-cli/automate-copilot-cli/automate-with-actions)
- [Авторизация Agentic Workflows](https://github.github.com/gh-aw/reference/auth/)
- [Стоимость и лимиты gh-aw](https://github.github.com/gh-aw/reference/cost-management/)
- [Публикация PR](https://github.github.com/gh-aw/reference/safe-outputs-pull-requests/)
- [Особенность запуска CI от GITHUB_TOKEN](https://github.github.com/gh-aw/reference/triggering-ci/)
- [Биллинг Actions](https://docs.github.com/en/billing/concepts/product-billing/github-actions)
- [Разбор отзыва и принятые решения](reviews/20261112/ASSESSMENT.md)
# Сохранение первого обзора шести моделей

Запуск [43247986127](https://github.com/IgorSabirov/vm-lab/actions/runs/43247986127)
выполнил обе формульные проверки и получил ответ native Auto за 48.227 s.
Публикация остановилась на несовпадении двух типов ссылок: переданный текст и
указатель в переданных карточках реестра. Ответ не потерян и не пересоздаётся.
Обработчик допускает только явно переданные пути; ссылки из `nodes.path` и
`result_cards.sources` отмечает `REGISTRY_POINTER_ONLY`, без заявления о чтении
самого документа. Неизвестные пути по-прежнему отклоняются.

Восстановление именно сохранённого ответа: владелец пишет в #30
`/vm-lab-review-recover six-models-v1 43247986127`. Actions скачивает артефакт
13957606835 и проверяет SHA-256 CONTEXT/FAILURE по фиксированному манифесту.
У восстановления нет токена Copilot и вызова модели. JSON ответа не меняется;
квитанция фиксирует исходную ошибку, хеш ответа и ноль новых вызовов. Публикуются
те же четыре фиксированных файла в draft PR. Принятия научных связей нет.

## Контекст v2 и механическая сверка связей

После [разбора отзыва](../reviews/CONTEXT_20261112/REPORT.md) введён
[контракт научного контекста](../COPILOT_RESEARCH_CONTEXT_SPEC.md).
`/vm-lab-context six-models-v2` в #30 собирает полный обязательный пакет без
вызова модели. `/vm-lab-review six-models-v2` использует этот пакет для одного
нового анализа; предложение v1 и его квитанция сохраняются. Это разные задачи.

Обязательны полные COMMON_MODEL, R128.1, R129 и выбранные карточки с явными
зависимостями. Необследованный фронт графа указан. Недостаток обязательного
содержания/бюджета не маскируется обрезкой. Prompt идёт через stdin; новый
максимум 600 000 байт не является автоматически проверенным пределом модели.
Тест большого stdin использует имитацию CLI, не оплачиваемый вызов.

Сверка предложений различает совпадение типа, совпадение только пары и новую
пару; ни одно не равно научной приёмке. Обработчик не импортирует ребро сам.
Имя job model_analysis означает генерацию ответа. Научная приёмка владельца
остаётся отдельной от проверки формата, публикации и CI PR.

## Восстановление ответа v2 — 13 ноября

Запуск `43296750512` получил ответ за 57.242 s, с `returncode=0` и без тайм-аута.
Остановилась локальная проверка двух ссылок на результаты: `ALGEBRA_CHECK.json`
и `ANTHROPIC_BH_20261112/CHECKS.json`. Оба пути уже были в переданных карточках,
но `evidence_ledger` не учитывал `managed_sources` / `verification_evidence`.
Теперь эти поля и `sources` выбранных карточек дают только
`REGISTRY_POINTER_ONLY`; полный текст не считается переданным по одной ссылке.
Произвольные пути из прозы не допускаются.

Для этого сохранённого ответа есть отдельная команда в #30:
`/vm-lab-review-recover six-models-v2 43296750512`.
Она проверяет хеши CONTEXT/FAILURE из закреплённого манифеста и работает без
токена Copilot. Ответ сохраняется неизменным, новый вызов модели не требуется.
Перед командой проверить, не опубликован ли уже восстановленный v2: повторная
публикация не нужна. Не повторять `/vm-lab-review six-models-v2` для ремонта
этого сбоя.

Ответ после удаления секретов сохраняется полностью в `RAW_RESPONSE.txt`,
его размер и SHA-256 — в квитанции. Ошибка восстановления записывается в
`RECOVERY_FAILURE.json`, сохраняя первоначальный `FAILURE.json`.
Подробности и исходная квитанция: [разбор сбоя](../incidents/COPILOT_V2_20261113/REPORT.md).




---

# T09 recursive README capture — batch 4/8



## Blob b62f6be19b7709df6134183607c26d2f1ef0dc31

Paths:
- `infra/external/README.md`

### Verbatim content

# Внешние научные источники

[Каталог ссылок для «Сейчас»](catalog/README.md): отдельный уровень обнаружения
публичного кода в этой же системе. Сборщик сохраняет адреса и происхождение;
Copilot предлагает короткий тематический вход. Найденные ссылки не получают
статус проверенной интеграции и не меняют закреплённые версии SOURCE_INDEX.

Регистрации находятся в существующем [SOURCE_INDEX](../../analysis/FOUR_CANDIDATE_INTEGRATION_20261108/SOURCE_INDEX.json).
Это дополнение источников четырёх кандидатов, не новый реестр результатов.
Для каждого источника заданы точная версия, лицензия, роль, контракт и типизированные
ссылки в [общем графе](../../analysis/REGISTRY_LINKS/INDEX.md).

13 ноября: [PRIMAT подключён ссылками](../../analysis/PRIMAT_INTEGRATION_20261113/REPORT.md)
на commit `6f7e5680614fb119d65a6c9c65a292240b27c61e`. Авторские исходники и таблицы
в vm-lab не копируются. [Манифест](sources/PRIMAT.json) хранит двадцать адресов
ресурсов с Git-идентичностью; `python tools/external_sources.py resources PRIMAT`
выдаёт закреплённые URL и описание интерфейса без загрузки или исполнения кода.
PRIMAT включён в штатный монитор; контракт научного BBN-запуска пока DRAFT.

## Что выполняется автоматически

12 ноября: добавлены `ANTHROPIC_HP` и `ANTHROPIC_BOOTSTRAP` — версии публикаций,
не GitHub-репозитории. `source_record_sha256` защищает локальную запись источника,
а не полный авторский архив. Проверка контрактов и двусторонних связей автоматическая;
GitHub upstream monitor эти публикации не опрашивает (`monitor_enabled=false`).
[Научный модуль и точные границы](../../analysis/ANTHROPIC_BH_20261112/REPORT.md).

- `upstream-monitor.yml`: по расписанию читает метаданные разрешённых источников,
  сравнивает SHA и предлагает один черновик PR с отчётом. Изменения исходного закона,
  лицензии и файлов видны при ревизии. Принятые версии не обновляются автоматически.
- `external-validation.yml`: переиспользуемая проверка контрактов, упаковки и связей.
  Она не устанавливает и не запускает код наблюдаемого внешнего проекта.
- `numerical-control.yml`: две настройки потоков для маленького инженерного
  контроля линейной алгебры; план и допуск сохраняются до вычисления.
- `evidence-publication.yml`: на main пакует объявленные файлы, создаёт GitHub
  attestation упаковки и сохраняет архив. Это не подпись исполнения старого опыта на ВМ.
- `dependency-review.yml`, Dependabot, `codeql.yml`, `scorecard.yml`: технические
  проверки зависимостей и разработки, не оценка научной правильности.

`SOURCE_INDEX.source_sha` — выбранная версия для рассмотрения; `last_verified_sha`
заполняется только при наличии конкретного контроля. Прочитанный README не даёт
статуса воспроизведения. `null` означает неизвестное/ещё не выполненное и не заменяется
нулевым хешем или выдуманным DOI. Обнаруженный SHA хранится отдельно.

## Методология

Режим анализа и роль вычисления независимы: `engineering_check`, `exploratory`,
`confirmatory`. Дымовой тест обычно инженерный; он не автоматически разведочное
научное исследование. Вычисление с уже просмотренными исходами не становится
подтверждающим задним числом. Для готового договора объявляются исход, сравнение,
допуск и его основание, правило отказа, выборки/мощность там, где они применимы,
и точки выбора анализа. Точный конечный расчёт не нуждается в выдуманной мощности.
Неразрешённый содержательный выбор остаётся DRAFT; это не запрещает обсуждение.

Пререгистрация существовала в NOW/X27 и RUN_PLAN до этой доработки. Здесь она
распространяется на внешние контракты. Замороженный commit + хеш контракта +
предварительная квитанция связывают план и исполнение; локальное время само по себе
не является независимой регистрацией. Для нового научного подтверждающего запуска
нужны фиксация плана в GitHub до исходов и предусмотренное принятие пользователем.

Терминология ACM 1.1 (2020): repeatability — та же команда/установка;
reproducibility — другая команда с авторскими артефактами; replicability — другая
команда с независимо созданными артефактами. Сохраняем отдельно происхождение кода,
отношение команд и настройки. Несколько ИИ или два вызова одной библиотеки не
доказывают независимости. Сопоставление с критериями ACM — самооценка, не присуждение
бейджа. Доступность, пригодность артефакта и проверка результата — разные оси.

Для численной устойчивости записываются Python, NumPy/SciPy, BLAS, потоки,
платформа и допуск. Контейнер фиксирует часть среды; равенство digest не гарантирует
побитового совпадения на другом процессоре. Аналитически допустимые варианты анализа
можно сравнить конечной предобъявленной сеткой; полный multiverse не обязателен всегда.

## Самодостаточная упаковка

`COMPENDIUM.json` перечисляет все файлы, данные, зависимости, точку воспроизведения
и границы пакета. `python tools/evidence_compendium.py` создаёт детерминированный ZIP
с MANIFEST; `--verify FILE` проверяет точный состав и SHA-256. Пакет методологии
не выдаётся за полный архив научных данных. Минимальный численный контроль включён
целиком: его матрицы заданы в исходнике, отдельные скрытые данные не нужны.

Actions artifacts — временная доставка (публичные: максимум 90 дней). Для принятого
научного пакета сохранять исходные данные/хеши в разрешённом хранилище и версионный
релиз. Zenodo DOI и SWHID добавляются после фактического архивирования; хеш Git не
является доказательством, что Software Heritage уже сохранил объект. Авторство
фиксируется по версии источника. Публичность GitHub не назначает лицензию проекту.

## Рецензия адаптера

- [ ] Авторский код, собственный адаптер и модифицированный закон различены.
- [ ] Описаны отображение состояний, мера, единицы, базис, время и наблюдаемые.
- [ ] README/зависимости/контроль исполнимы; лицензия сохранена.
- [ ] Критерии и допуски зафиксированы до нового подтверждающего расчёта.
- [ ] Перечислены все проверенные варианты и отклонения от плана.
- [ ] Описаны полученные и всё ещё заданные предпосылки; указан адрес возврата в R/N.
- [ ] Рецензент и использованные им артефакты названы; независимость не предполагается.

## Проверка локально

```sh
python tools/external_sources.py validate
python -m unittest discover -s tests -p 'test_external*.py'
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tools/numerical_control.py --output /tmp/vm-lab-numeric-1
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python tools/numerical_control.py --output /tmp/vm-lab-numeric-2
python tools/evidence_compendium.py --output /tmp/vm-lab-compendium.zip
```

## Основания

- [ACM Artifact Review and Badging 1.1](https://www.acm.org/publications/policies/artifact-review-and-badging-current).
- [Registered Reports](https://www.cos.io/initiatives/registered-reports): внешний формат публикации; внутренний план vm-lab не называется принятым Registered Report.
- [W3C PROV-O / hadPlan](https://www.w3.org/TR/prov-o/#hadPlan): представление связи исполнения с планом, не механизм обязательного соблюдения плана.
- [GitHub attestations](https://docs.github.com/en/actions/how-tos/secure-your-work/use-artifact-attestations/use-artifact-attestations).
- [Software Heritage persistent identifiers](https://docs.softwareheritage.org/devel/swh-model/persistent-identifiers.html).

## Научный следующий шаг

IsingCauset → NOW остаётся кандидатом, не утверждённым новым законом. Контроль j=0
при фиксированном N проверяет сокращение 2^N в сумме по свободным спинам. Перенос
ансамбля в NOW проверяет устойчивость продолжения к подготовке геометрии; для
обратного физического действия требуется отдельный закон. MC-шаг не физическое
время. Ни этот план, ни автоматизация не закрывают U010 или N02/N06.

### Нейтринная/GW-архитектура (2026-11-18)

В существующий SOURCE_INDEX добавлены pinned νDSMC, nudec_BSM v2, LINX, PRyMordial, CLASS_neutrinophilic и versioned publication FortEPiaNO. Мониторинг новых записей выключен, execution_enabled=false; Fort code pin и платформенная/лицензионная готовность νDSMC остаются открыты. [Генеалогия и контракты](../../analysis/NEUTRINO_GW_ARCHITECTURE_20261118/REPORT.md).



## Blob a68a3314dfade8c3ab0ecaee7b2f5864914114c1

Paths:
- `infra/external/catalog/README.md`

### Verbatim content

# Каталог ссылок для проекта «Сейчас»

[Доноры по петлевой квантовой гравитации](../../../analysis/ADD_CONNES_PORT_TRANSPORT_20261120/loop_test/DONORS.md). Авторские блокноты, таблицы амплитуд и примеры изменения графа, проверенные 20 ноября 2026 года.

[Струнные доноры, пины и границы воспроизведения](../../../analysis/R134_STRINGS_CONNES_ADD_20261120/REPORT.md) · [Кто запускал LINX, PRIMAT или использовал их таблицы](../../../analysis/NEIGHBOR_EXTERNAL_DATA_USE_20261119/BBN_DONORS_R131_R134.md) · [Проверки для наших моделей](../../../analysis/NEIGHBOR_EXTERNAL_DATA_USE_20261119/BBN_METHOD_TRANSFER.md). Эти обзоры дополняют датированную первую выборку каталога.

**Первый результат:** [628 адресов и 28 предложений рабочего входа](INDEX.md)
· [JSON-реестр](REGISTRY.json) · [охват](COVERAGE.json) · [квитанция](RECEIPT.json).
Сборщик получил 627 уникальных адресов за 18 GET; при восстановлении добавлен
сам прочитанный каталог как отдельный адрес. Все 18 источников ответили;
непросмотренные страницы остаются явно указанными пробелами.

Copilot ответил за 51.038 s. Проверка формата остановилась на метке correlations
и ссылке на сам исходный каталог, уже присутствовавший в контексте. Ответ
восстановлен без изменения текста и без нового вызова модели; происхождение,
исходная ошибка и хеши сохранены в RECEIPT.json. Первоначальный workflow имеет
статус failure; успешное восстановление и публикация учитываются отдельно.

Внешний код остаётся у авторов. Здесь сохраняются URL, краткие метаданные,
происхождение ссылки и предложенные Copilot тематические метки. Тяжёлый договор
исполнения нужен только при выборе конкретной модели для расчёта.

Рабочая задача: [#41](https://github.com/IgorSabirov/vm-lab/issues/41).
Профиль первой партии: [now-code-catalog-v1](../../copilot/tasks/now-code-catalog-v1.json).
Команда владельца в задаче: `/vm-lab-catalog now-code-catalog-v1`.

Публикуемый пакет содержит:

- `REGISTRY.json` — все уникальные адреса; отбор ИИ не удаляет остальные;
- `INDEX.md` — короткий вход и полный список ссылок;
- `COVERAGE.json` — запросы, страницы, хеши ответов, ошибки и пропуски;
- `CONTEXT.json` — переданная постановка и метаданные;
- `COPILOT_SELECTION.json` — предложенные метки и причины открыть проект;
- `RAW_RESPONSE.txt`, `RECEIPT.json` — исходный ответ и квитанция.

Поиск охватывает возникновение структуры, память, самоподдержание, причинность,
геометрию, квантовые корреляции, ресурсы и внутреннее управление. Это навигация
по постановке, а не утверждение, что найденный проект решает вопрос происхождения.

Первая партия ограничена 15 запросами по 25 результатов, одним каталогом и
первыми 100 репозиториями каждой из двух организаций; максимум 1000 адресов.
Сортировка поисковой выдачи по звёздам и непрочитанные страницы отражены в охвате.
При переносе проекта автором адрес может устареть; каталог не обещает вечную
доступность и не заменяет pin конкретного научного запуска.

Статус `LINK_ONLY_NOT_FETCHED` означает лишь найденную ссылку;
`PUBLIC_REPOSITORY_METADATA_ONLY` — прочитанные публичные метаданные. Ни один
не означает изучение/исполнение модели. Связь с действующей системой хранится
через `source_index` и `registered_source_ids`; рабочие регистрации по-прежнему
живут в [SOURCE_INDEX](../../../analysis/FOUR_CANDIDATE_INTEGRATION_20261108/SOURCE_INDEX.json).

Один вызов модели, без автоматических повторов. Если результат уже существует,
сначала читается он. Новый обход требует отдельного профиля/явного задания;
расписание ИИ этим изменением не создаётся. Для проверки разработанного пути:

```sh
python -m unittest discover -s infra -p 'test_copilot_catalog.py'
python tools/workflow_policy.py
```



## Blob 1e5cc54434c922ed70599c57c34fb4f4652d4ee5

Paths:
- `infra/incidents/2026-11-07/README.md`

### Verbatim content

# Подключение VM Compute, 27 октября — 7 ноября 2026

Назначение архива: повторять рабочий способ с новым IP, не заново разрабатывать
мост. Сохранено по прямому запросу пользователя «Сохрани на хабе все танцы
с бубнами чтоб в следующий раз тебе нужно было только айпи поменять».
Практический вход: [VM_CONNECTION_RUNBOOK.md](../../VM_CONNECTION_RUNBOOK.md).
Установка уже работает; этот архив не является командой переустановить её.

## Итог и границы знания

7 ноября сертификат для `vm-158-160-159-114.sslip.io` и `158.160.159.114`
получен существующим Certbot через standalone HTTP-01 на самой ВМ.
Действителен до 13 ноября. Deploy hook, HTTPS, MCP, worker и включение таймера
прошли проверку в пользовательском терминале. Затем ассистент вызвал
`VM Compute 81.work_status`: worker responsive=true, active_job=null,
установочный self-test completed/exit_code=0. Научных заданий эта проверка
не запускала. Это не проверка старого GitHub sync или научных результатов.

На прежнем IP `158.160.130.220` не помогли ни повторный HTTP-01,
ни корректно сформированный TLS-ALPN-01, ни свежая установка API/worker.
Успех пришёл после смены динамического IP при том же ID ВМ и внутреннем адресе.
Это свидетельство зависимости от адреса/сетевого пути. Точное место и причина
потери данных не установлены. Не утверждать, что доказана блокировка провайдером,
что ошибочна группа безопасности, или что стирание ОС исправило соединение.

## Как было 27 октября

В восстановленном контексте пользователь запускал `bash ~/Downloads/vm_direct.sh`
на Маке; этот установщик передавал код по SSH и вызывал Certbot внутри ВМ.
Первый успех около 12:40 UTC (15:40 Москвы), сертификат до 3 ноября;
API, worker, таймер активны, HTTPS проверялся с Мака. Позже добавлялось
DNS-имя sslip.io к IP-сертификату командой Certbot `--expand` и deploy hook.
Нет подтверждения, что сертификат выпускался на Маке/у ассистента и переносился
на ВМ. У ассистента прямой SSH также был недоступен из его среды.

Сохранены извлечённые исходники того установщика. Старые cleanup/finalize
включают удаление пользовательских файлов; network содержит попытку резервировать
статический IP. Это исторический код, **не маршрут смены IP и не команда к запуску**.
Свежая сборка 7 ноября отключала эти действия, меняла namespace на vm-compute
и оставляла исходные API/worker. Исходники декодированы для чтения, без base64.

## Последовательность 7 ноября

| Шаг | Что произошло | Что это означает для следующего раза |
| --- | --- | --- |
| Запрос | Заменить старый host на новый, сохранив путь/настройки | Это задача переподключения, не новая научная ветвь |
| Адреса | `158.160.146.58` → `81.26.188.38` → `158.160.130.220` → `158.160.159.114` | Использовать текущий адрес из консоли/метаданных, не старый чат |
| Интерфейс | URL существующего подключения оказался read-only | Не выдумывать кнопку редактирования; создано новое подключение |
| Старый TLS | SAN старого DNS/IP, срок Oct30–Nov6 | Простая замена текста URL не обновляет сертификат |
| Certbot standalone | Для DNS+IP 130.220: connection / Error getting validation data | Центр не получил challenge; повтор без изменения условий не доказательство решения |
| Сеть ВМ | Метаданные верные; UFW inactive; nft пуст; SG Any из 0.0.0.0/0 | Эти наблюдения не локализуют весь сетевой путь |
| Проба HTTP80 | Mac получил `VM_HTTP_OK`, VM зарегистрировала HTTP200 | Доступность с Мака не доказывает доступность с узлов CA |
| Webroot repair | Соединения 23.178.112.213/.219 истекали без полного HTTP-запроса; CA снова отказал | Перестановка standalone/webroot не решила отказ |
| Отчёт repair | `Untrusted system directory: /var/log` | Вторичная ошибка строгой проверки пути; не причина CA-отказа |
| GitHub/lego | git fetch с ВМ: timeout during banner exchange | Даже доставка нового инструмента стала отдельной неудачей |
| Место запуска | Mac SSH-обёртка несколько раз попала внутрь ВМ | `/home/yc-user/.ssh/yc_key` там нет; нельзя SSH из ВМ в саму себя |
| Python ACME, попытка 1 | `StopIteration` при поиске tls-alpn-01 | Ошибка кода/разбора challenge не доказательство отсутствия метода у CA |
| Python ACME, попытка 2 | `join(offered)` получил `NotImplementedType` | acme5.8 не реализует тип TLS-ALPN; нужен разбор незнакомого типа |
| Python ACME, исправлено | Реальная acme5.8, регистрация типа, ответ и ALPN проверены; CA предлагает dns/http/tls | Исправлена программная ошибка, но это ещё не публичный сертификат |
| TLS443, реальный запрос | CA connection error на 130.220 | Второй протокол также не решил доступность |
| Доставка длинного блока | Один inline base64-блок оказался обрезан; полная версия была в файле | Хранить читаемый закреплённый код и передавать полностью |
| Свежая установка | Старые мосты выключены, новые vm-compute API/worker установлены | Не путать пути старой и новой установки |
| Зависимости | pip: certbot5.8.0 from versions:none; APT внешние fetch warnings | Не доказывает, что версии нет; уже есть рабочая среда на ВМ |
| Продолжение | Новый certbot path связан с `/opt/vm-lab/certbot`, pip/apt update пропущены | Успешная установка зависит от старой venv; её нельзя удалять |
| Свежий self-test | Запись/расчёт/изоляция прошли, HTTP-01 на 130.220 снова отказал | Переустановка не исправила наблюдаемый CA-отказ |
| Новый IP | Пользователь сменил динамический адрес на 159.114 | Это последнее существенное изменение перед успехом |
| Один finish | HTTP-01 DNS+IP успешен, deploy/config/HTTPS/MCP/worker/таймер проверены | Именно эту последовательность сохраняем для повторения |
| Проверка из чата | Новый VM Compute отвечает work_status, worker responsive=true | Канал ассистент→ВМ восстановлен |

Источник последовательности — терминальные выводы и скриншоты пользователя,
сохранённые исходники, восстановленный контекст 27 октября, вызов MCP при архиве.
Промежуточные распечатки были местами обрезаны терминалом/копированием;
их нельзя выдавать за полные запускаемые программы. Полного побайтового
транскрипта всех прежних ответов нет. Личные реплики и секретные URL не публикуются.

## Ошибки ассистента, которые нельзя повторять

- Продолжать придумывать ремонт после прямого требования пользователя начать
  с нуля. Исполнять выбранный им объём; не подменять решение своей осторожностью.
- Смешивать Mac и VM, писать обёртку SSH при уже открытой сессии ВМ.
- Тестировать новый ACME-клиент только моками и объявлять готовность, не проверив
  установленную версию библиотеки. Не писать клиент заново при рабочем Certbot.
- Объявлять протокол неподдерживаемым по `StopIteration`/`NotImplementedType`.
- Путать локальную проверку с соединением из ChatGPT; объявлять полный откат
  без проверки всех затронутых состояний; выдавать новый скрипт за старый успешный.
- Продолжать одинаковые CA-запросы после подтверждённого connection error
  или установку новых пакетов, когда рабочие зависимости уже есть.
- Обещать восстановление на пустой машине, если комплект зависит от venv на старом диске.

Цена инцидента по оценке пользователя: около 3,5 часов и примерно 15% бюджета
кредитов. Это оценка пользователя, не измерение биллинга. Техническая задача
должна оставаться короткой; экономия достигается применением сохранённого
решения и остановкой при известном отказе, а не новыми обходами без оснований.

## Исходники

Каталог `sources/` содержит точные сохранённые файлы и декодированные payload;
их SHA-256 и происхождение — в `SOURCE_MANIFEST.json`.

- `successful_finish_158_160_159_114.txt`: **точный успешный** блок 7 ноября.
- `fresh_original/`: читаемые компоненты свежего API/worker/установщика;
  `fresh_original.sh`: полный исторический установочный блок с контрольной суммой.
- `continue_install.txt`: продолжение через историю команд, переиспользование venv.
  Зависит от истории интерактивной оболочки, не предназначен для холодного старта.
- `original_20261027/`: извлечённые компоненты первоначальной установки;
  cleanup/network/finalize исторические, не запускать для смены адреса.
- `vm_repair_dns.py` и его тесты: последняя исправленная экспериментальная
  TLS-ALPN-ветка; исправление кода не дало сертификат на прежнем IP.
- Первые HTTP/lego-версии уже в истории Git:
  `9b535420673c6dbfd58aa16b958f3745e82b4dbb` и
  `0a305b97ab59c613b51068dd197ac1a541c8f131`.

Полный автономный reinstall на пустой Ubuntu с загруженными зависимостями
не проверен этим архивированием. Комплект исходников сохранён; wheel-пакеты,
закрытые ключи, ACME account и server.json в Git не копировались.
Повторяемый штатный маршрут для сохранившейся ВМ — `infra/reconnect_vm.py`.



## Blob 56efd64c165743ba0044a3806d0d482ad436dd44

Paths:
- `infra/incidents/2026-11-07/sources/README.md`

### Verbatim content

# Historical source snapshots — not the reconnect entry point

Use `../../../reconnect_vm.py` for the existing vm-compute installation.
These files preserve the actual attempts, including failed or destructive old
installation components. Do not run them merely because the IP changed.
No private keys, live tokens, ACME account files or scientific results are included.

The source manifest hashes the archived files without changes. The source of the
successful certificate/deploy/verification sequence is
`successful_finish_158_160_159_114.txt`.

For the historical API/worker test only, reconstruct its input in a temporary
working directory from `fresh_original/*_source.py` as JSON mapping each filename
stem to its UTF-8 content, save as `fresh_original_payload.json`, then run
`test_fresh_original_runtime.py` there. It starts only local test processes.
The historical TLS test expects sibling `vm_repair_dns.py` and the original
acme==5.8.0/cryptography/josepy environment; no dependency downloads are needed
for the current reconnect script's six standard-library tests.



## Blob 0e33912fecc898587f1112e6d0bce6f474ce2ed8

Paths:
- `infra/outreach/20261112/README.md`

### Verbatim content

# Обращения 12 ноября

Владелец прямо поручил отправить обращения GitHub, Anthropic и OpenAI.
Это коммуникация проекта, не научное подтверждение и не заявление о согласии компаний.

| Адресат | Обращение | Проверенный маршрут |
|---|---|---|
| Anthropic | [Текст](ANTHROPIC.md): воспроизводимый пакет кулоновского класса | scienceblog@anthropic.com указан в [Science Blog](https://www.anthropic.com/research/introducing-anthropic-science) |
| OpenAI | [Текст](OPENAI.md): случай для scientific reasoning/evaluations | support@openai.com — опубликованный адрес поддержки; письмо явно просит маршрутизацию, не выдаёт поддержку за научную комиссию |
| GitHub | [Текст](GITHUB.md): проверенный случай native Auto и предложение интеграционного теста | [gh-aw #74970](https://github.com/github/gh-aw/issues/74970), тема и ответы разработчиков прочитаны перед обращением |

Научный пакет: [Anthropic BH](../../../analysis/ANTHROPIC_BH_20261112/REPORT.md).
Квитанции фактической отправки и ссылка на опубликованный комментарий сохраняются
в [Issue #28](https://github.com/IgorSabirov/vm-lab/issues/28). Наличие текста в этой
папке само по себе не означает отправку. Идентификаторы личной почты в публичный
репозиторий не переносятся. Ответы/согласие адресатов не предполагаются.

Источник подтверждения адреса OpenAI:
https://help.openai.com/en/articles/20001532-openai-daybreak-migration-org-consolidation-guide
Это подтверждение существования адреса, не специальный канал приёма научных работ.

## Уточнение маршрута GitHub

Публикация комментария в gh-aw #74970 отклонена API: HTTP 403, Resource not accessible by integration. Комментарий не создан. [Письмо с просьбой маршрутизации](GITHUB_EMAIL.md) подготовлено на support@github.com; адрес фигурирует в [официальной документации](https://docs.github.com/en/apps/oauth-apps/maintaining-oauth-apps/troubleshooting-authorization-request-errors). Это не гарантия приёма почты или ответа; фактический результат отдельно фиксируется в Issue #28.



## Blob 7c9ebf2661ad3ce3a7c1c6790acd87d3c3b3ad8a

Paths:
- `infra/r135/README.md`

### Verbatim content

# R135 Development Pipeline

**Главная точка входа — [Issue #155](https://github.com/IgorSabirov/vm-lab/issues/155).** Рабочее представление `R135 — доведение физического конвейера` находится на существующей [доске vm-lab](https://github.com/users/IgorSabirov/projects/2?query=label%3Ar135%3Adevelopment). Оно выбирает только задачи с меткой `r135:development`: главный трекер, 21 поставку и PR #159/#160. Завершённые поставки остаются видны. Видимость самой доски не меняется.

Цель — довести заявленные реализации X до проверяемого физического результата: до применимых наблюдений либо до воспроизводимого опровержения необходимого условия конкретной ветви. XA, самостоятельный XB и графовый маркер XB сохраняют отдельные выводы.

Это маршрут работ. Научные утверждения, неизвестные и решения продолжают жить в [R135](../../analysis/NOW_RESULTS_SYNTHESIS_20261106/R135.md), существующих R/U/D-реестрах. `Done`, закрытие Issue, merge и CI не присваивают им новый статус. Это сохраняет правило [#14](https://github.com/IgorSabirov/vm-lab/issues/14).

## С чего продолжать

Первый рабочий набор:

1. **[#161 — паспорт модели](https://github.com/IgorSabirov/vm-lab/issues/161):** привести уже имеющийся P0 к трём однозначным утверждениям, происхождению параметров и применимости физических входов. Исполнитель готовит основания и кандидатов; владелец не должен придумывать неизвестные формулы.
2. **[#167 — EOS](https://github.com/IgorSabirov/vm-lab/issues/167):** параллельно разбирать метастабильные ветви, якорь давления и общие ошибки.
3. **[#176 — ядерные ошибки](https://github.com/IgorSabirov/vm-lab/issues/176):** параллельно связать существующие Leonard/S3-данные с работающим BBN-исполнителем, сохранив температурные и межканальные зависимости.

`Ready` означает, что ближайшее указанное действие можно начать; это не команда вычисления и не заявление о готовности всего физического входа. В каждый момент у ведущей сессии должен быть один явный ожидаемый результат. Независимые подготовленные направления можно делегировать параллельно.

## Карта поставок

Номера P0–P10 сохранены как этапы исходного проекта. Рабочие карточки выделены по реально оставшимся результатам, поэтому одна поставка может затрагивать несколько этапов.

| Рабочий блок | Issues | Результат |
|---|---|---|
| **A. Модель X** | [#161](https://github.com/IgorSabirov/vm-lab/issues/161), [#162](https://github.com/IgorSabirov/vm-lab/issues/162), [#163](https://github.com/IgorSabirov/vm-lab/issues/163), [#165](https://github.com/IgorSabirov/vm-lab/issues/165), [#166](https://github.com/IgorSabirov/vm-lab/issues/166) | Паспорт, размерная/начальная постановка, закон и взаимодействия XA, отдельный маркерный тест и физические часы. |
| **B. SU(3) и переход** | [#164](https://github.com/IgorSabirov/vm-lab/issues/164), [#167](https://github.com/IgorSabirov/vm-lab/issues/167), [#168](https://github.com/IgorSabirov/vm-lab/issues/168) | Независимые ансамбли, термодинамика и физические скорости нуклеации/стенки. |
| **C. Микрофизика** | [#169](https://github.com/IgorSabirov/vm-lab/issues/169)–[#172](https://github.com/IgorSabirov/vm-lab/issues/172) | Сеть остатка, нетермальные операторы, каскады с возвратом тепла и точностные слабые скорости. |
| **D. История X** | [#173](https://github.com/IgorSabirov/vm-lab/issues/173)–[#175](https://github.com/IgorSabirov/vm-lab/issues/175) | Популяция карманов, физический GW-источник и замкнутая общая история. |
| **E. Наблюдения** | [#176](https://github.com/IgorSabirov/vm-lab/issues/176)–[#179](https://github.com/IgorSabirov/vm-lab/issues/179) | Ядерные ошибки, возмущения X, полные PTA/LVK likelihood и калиброванный вывод по области параметров. |
| **F. Исполнение и приёмка** | [#180](https://github.com/IgorSabirov/vm-lab/issues/180), [#181](https://github.com/IgorSabirov/vm-lab/issues/181) | Измеренный ресурсный прогноз и независимая итоговая приёмка заявленного состава. |

Полные входы, выходы, критерии и зависимости каждой карточки находятся в её Issue. Машинная карта — [PIPELINE.json](PIPELINE.json); [CREATED_ISSUES.json](CREATED_ISSUES.json) сохраняет фактические ID созданных карточек. Эти файлы описывают организацию поставок, а не копируют научный реестр.

## Зависимости и параллельная работа

**28 безусловных связей** синхронизируются как GitHub `Blocked by`; **34 условные связи** остаются с явной областью в Issue и карте. Для возмущений XB входом служит микрофизика #169, а для XA — собственные взаимодействия #163. При изменении карты числа следует пересчитать, а связи проверить повторным чтением API.

Безусловная зависимость относится к приёмке результата. Например, можно заранее разрабатывать кинетический метод и проверять его на эталонах, пока физические амплитуды ещё открыты. Приёмка физической истории требует уже обоснованных входов.

Условные зависимости не превращаются в глобальные блокировки:

- Самостоятельный XB не ждёт закона графа или доказательства графового моста.
- Статический маркерный тест не требует заранее решить всю XA-космологию и не получает автоматически физических часов.
- Безразмерные SU(3)-ансамбли можно готовить до выбора масштаба в МэВ.
- Для XA нужны собственные энергия и взаимодействия; донорская микрофизика глюболов XB их не заменяет.
- Точностная нейтринная кинетика, каскад, карманы и специальные возмущения обязательны там, где этого требует физика ветви. Их отсутствие нельзя оправдать экономией времени.
- Проверенное опровержение необходимого условия освобождает ненужные последующие расчёты этой ветви. Ресурсный протокол покрывает фактически необходимые вычисления, а не искусственный полный прогон уже исключённого сценария.

Согласованные обменные процессы могут требовать совместного решения. Их физическая обратная связь не превращается в цикл обязательной очереди: отдельные поставки дают операторы/замыкания, а #175 проверяет их сопряжение.

## Приёмка поставки

Каждая Issue содержит цель, исходный SHA, входы, конкретный результат, поимённые критерии, зависимости, следующий шаг, ответственность и ограничения бюджета. Закрытие требует первичных артефактов и отдельного воспроизводимого повтора.

Доказательства оформляются файлом `infra/r135/completions/<TASK>.json` в проверенном `main`, на который указывает `completion_record` карточки. Точная схема приведена в [tools/r135_pipeline.py](../../tools/r135_pipeline.py); исполняемые примеры — в [тестах](../../tests/test_r135_pipeline.py).

Обязательны:

- точный SHA исходников и SHA-256 манифеста входов;
- файлы результата на неизменяемых commit refs с SHA-256;
- свидетельство для **каждого** критерия данной задачи;
- разные сохранённые producer/replay runs с областью, методикой, средой и результатами проверки;
- для итоговой научной приёмки — ссылка на существующее решение владельца.

Режим `provider:manifest` позволяет сохранить расчёт любой согласованной среды; `provider:github_actions` дополнительно сверяет живой run и его SHA. Нет требования переносить физический расчёт на другую площадку ради формата отчёта.

Workflow переоткрывает закрытую управляемую Issue, если отсутствует допустимая запись или не совпадают байты, входы, область и критерии повтора. Для #155 проверяется completion задачи #181. Он **не закрывает** задачи автоматически и **не выполняет** команды из Issue. Ошибка доступа к данным останавливает проверку; она не объявляется ложностью научного результата.

Эта защита проверяет наличие, структуру и целостность свидетельств. Она не может сама доказать независимость метода, истинность записанного физического вывода или волю автора решения. Поэтому квитанция явно содержит `scientific_acceptance_inferred:false` и `method_independence_proven:false`; содержательная проверка и научная приёмка сохраняются отдельно. Пока запись отсутствует, критерии не считаются выполненными.

## Состояния, ответственность и начало следующей сессии

Существующие состояния доски сохраняются: Inbox → Analysis → Ready → Running → Review → Done; Parked используется для отложенной работы. Первичный разбор назначает Ready/Analysis один раз. После заполнения `R135 block` ручные статусы и поля не перезаписываются. Актуальный head PR остаётся в `Exact source SHA`; у Issue исходный SHA — опорная ревизия её постановки.

Подготовка материалов и кода относится к исполнителю рабочей сессии. GitHub-исполнители и независимые проверяющие пока персонально не назначены; поле Assignees не содержит вымышленных назначений. Владелец принимает содержательные научные решения, а не подбирает отсутствующие коэффициенты за разработчика.

Следующая сессия:

1. Открыть #155 и выбранную Issue; проверить live HEAD связанных PR.
2. Сверить последний принятый артефакт и незакрытые критерии именно этой поставки.
3. Назвать один результат текущей работы и использовать уже существующий код/данные.
4. Опубликовать исходники, расчёт/ошибку, первичные доказательства и ограничение вывода.
5. Обновить ближайшее действие; перед закрытием предоставить проверяемый completion record.

Весь проект заново аудировать не требуется без конкретного нового изменения или противоречия.

## Автоматизация и проверка развёртывания

[Projects working board](../../.github/workflows/projects-sync.yml) запускает trusted-main обработку карты, затем существующую синхронизацию Projects. Задание `r135-pipeline` получает `issues: write` для метки, Issues и их связей, а также `pull-requests: write` для назначения той же метки связанным PR: одно право на Issues не разрешает эту операцию для PR. Отдельный Projects credential остаётся в шаге работы с доской. Код веток PR и текст задач не исполняются с этими правами.

Квитанции Actions:

- `r135-pipeline-readback/R135_PIPELINE_STATUS.json`: подзадачи, зависимости, метка, полнота и причины незакрытых доказательств;
- `projects-readback/PROJECTS_STATUS.json`: фактическое представление, поля, URL и состояния карточек.

Локальная проверка конфигурации:

```bash
python tools/r135_pipeline.py --check
python -m unittest discover -s tests -p 'test_r135_pipeline.py'
python -m unittest discover -s tests -p 'test_project_sync.py'
```

Генератор первоначальных текстов: `python tools/r135_pipeline_documents.py --out OUT`. Он не делает API-записей и не перезаписывает вручную изменённые Issues. При изменении состава обновляются карта, затронутые карточки и подтверждённые нативные связи. Избыточные ручные связи не удаляются автоматически.

Фактический результат внедрения и ссылки на квитанции следует сверять в Actions; наличие файлов или токена не считается успешным развёртыванием. Исходная точка и разбор предложений сохранены в [AUDIT.md](AUDIT.md).

## Разбор предложений о тестах

[Проверка соседского отзыва от 21 ноября 2026](review/20261121_test_architecture_review.md) сопоставляет предложения с зафиксированными main и PR #159/#160, первичными физическими источниками и воспроизводимым математическим контролем покрытия. Рядом сохранены исходный текст, инвентарь существующих тестов и расчёт. Это разбор кандидатов на дальнейшие проверки; он не принимает новую архитектуру, не меняет 21 поставку и не присваивает научные статусы.



## Blob 29740e67a525236f22f6f3bb6078ffe4b341a8c8

Paths:
- `results/E001X_CONT_GH_v001_r001/files/README.md`

### Verbatim content

# E001X CONT: отчёт

Запуск: `E001X_CONT_GH_v001_r001`. [Исходный коммит](https://github.com/IgorSabirov/vm-lab/tree/f0c182527a9d1fd9208a56cbb1894d82510e4c79).

Вопрос: проходят ли четыре ранее непройденные фазовые траектории прежний критерий стационарности при T=500, либо после продления до T=1000?

**Фактический ответ:** Продолжение выполнено. Все траектории прошли заданные численные критерии.

| Траектория | Последнее t | Стационарность | Поток F | ΔF/F смеси T100 | Прогноз «пройти к T500» |
|---|---:|---|---:|---:|---|
| QQ_phi1 | 500.0 | PASS | 0.11114319173 | 3.63864e-07 | подтверждён |
| QQ_phi3 | 500.0 | PASS | 0.11114319173 | 3.63864e-07 | подтверждён |
| QP_phi1 | 500.0 | PASS | 0.110207863994 | 3.90612e-07 | подтверждён |
| QP_phi3 | 500.0 | PASS | 0.110207863994 | 3.90612e-07 | подтверждён |

Ожидание до запуска: пройти к T=500; это прогноз, а не критерий правильности интегратора. Конечные времена и все провалы указаны в metrics.json и checks.json.

series/ содержит все 164 наблюдаемые с шагом 1; extrema/ сохраняет число записей, экстремумы с временами, средние и разброс по всем исходным отсчётам с шагом 0.2. Полные ряды и матрицы остаются на ВМ; размеры, форматы, хеши и потери детализации указаны в data_manifest.json.

Сравнение со смесью использует сохранённый ориентир T=100. PP и PQ здесь не продолжаются: общий стационарный ранжир четырёх вариантов этим прогоном не доказывается. Конечное окно не доказывает единственность стационара.

B_L + M_L + E_L = pL проверяется как тождество. Токи hop/form/idle относятся к переносу возбуждений; formation_current — отдельный ток конверсии R↔L. Интегральные вклады имеют знак.

Код завершения и полнота экспорта проверяются по родительскому run.json. Окончательную приёмку выполняет пользователь.



## Blob 38a48d74d3428af1f8996eb869ef0455803cfcee

Paths:
- `results/E001X_J0_GH_v001_r001/files/README.md`

### Verbatim content

# J0

Основной самодостаточный файл: [RESULT.md](RESULT.md).



---

# T09 recursive README capture — batch 5/8



## Blob fc1675170960c646c44d331a09578359066af6dd

Paths:
- `results/E001X_SQRT_CAL_v001_r001/files/README.md`
- `results/E001X_SQRT_GH_v001_r001/files/README.md`

### Verbatim content

# SQRT

Главный самодостаточный результат: [RESULT.md](RESULT.md).

Сначала время, затем полнота и численные проверки. Подробности: metrics.json, checks.json, series/, data_manifest.json.



## Blob 9aa719630c0839646f026c2bd0cece5febb53dd8

Paths:
- `results/E002_GH_v001_r001/files/README.md`

### Verbatim content

# E002

[Главный результат](RESULT.md).



## Blob cd265f531a3a527548f33d15175c3f53b6a768dc

Paths:
- `results/E002b_FEAS_GH_v001_r001/files/README.md`

### Verbatim content

Главный самодостаточный отчёт: [RESULT.md](RESULT.md).



## Blob fd2da08f3a1eb4897d75be8ab27244467ac896eb

Paths:
- `results/E002c_CAL_v002_r001/files/README.md`
- `results/E002c_CAL_v003_r001/files/README.md`
- `results/E002c_PROD_v001_r001/files/README.md`
- `results/E002c_REPAIR_v001_r001/files/README.md`

### Verbatim content

E002c: see RESULT.md for time-first review, schema.json for arrays and data_manifest.json for hashes.



## Blob 09cfe11d8c142f29a6fb4ac88ab66266f93198e7

Paths:
- `results/E002c_IC_RETRY_CAL_v001_r001/files/README.md`
- `results/E002c_IC_RETRY_CAL_v002_r001/files/README.md`
- `results/E002c_IC_RETRY_v001_r001/files/README.md`

### Verbatim content

IC-1 repeat search/calibration. Read RESULT.md, checks.json, metrics.json; full states remain on VM.



## Blob 1a009be136659822c42d2766031f1a4ab4cf6540

Paths:
- `results/E002c_WINDOW_EXPORT_v001_r001/files/README.md`

### Verbatim content

Read RESULT.md. Existing archive window export; no new dynamics. Raw six-point blocks in windows/.



## Blob 8f032f987807568d68e01040d33f478675341be6

Paths:
- `results/E002d_CAL_v001_r001/files/README.md`

### Verbatim content

E002d: RESULT.md, metrics.json, checks.json, schema.json; exact window blocks in windows/.



## Blob e8569170316a16df676d1b3c839810e5fe4964f7

Paths:
- `results/E002d_CAL_v003_r001/files/README.md`

### Verbatim content

E002d v003: RESULT.md, metrics.json, checks.json, schema.json; one compressed NPZ per case.



---

# T09 recursive README capture — batch 6/8



## Blob 77fcad254ceb09deabb437a8ce622dfdd417db2e

Paths:
- `results/E002d_CAL_v003_r002/files/README.md`
- `results/E002d_PROD_v003_r001/files/README.md`

### Verbatim content

E002d v003: RESULT.md, metrics.json, checks.json, schema.json; cases/*.npz.xz: XZ-decompress before np.load. Manifest verifies compressed and uncompressed bytes.



## Blob e0c1051d3c1af44f4be9d83e5c89d94cfd1589df

Paths:
- `results/E002e_BASELINE_v001_r001/files/README.md`

### Verbatim content

Время: прогноз 383 с; факт внутреннего участка 374.855 с; отклонение -8.14456 с; статус PASS. Полное время процесса проверяется по run.json.

# E002e: baseline

Режим: production. Источник: 464e7d2ec560426ae106c6d607f47a7a6b667cc9.
Объём план/факт: {"small_NESS": 0, "full_NESS": 24, "static_responses": 30, "frequency_responses": 20, "correlation_inputs": 18, "refinement_NESS": 24, "refinement_static_responses": 30, "refinement_frequency_responses": 20} / {"small_NESS": 0, "full_NESS": 24, "static_responses": 30, "frequency_responses": 20, "correlation_inputs": 18, "refinement_NESS": 24, "refinement_static_responses": 30, "refinement_frequency_responses": 20}.
Полная физика: 3 двухуровневых узла и 3 трёхуровневых ребра; 216 состояний, q=0: 14580 координат. J=1, источник/сток=0,5, шум узлов=0,05; точные параметры каждого случая сохранены.

## Состояние проверки

Ошибка: не зарегистрирована.
Малые невязки не являются гарантией ошибки наблюдаемых. Оценки условных величин без независимого уточнения помечены ERROR_UNRESOLVED. Автоматического вывода о Фано нет.

|Случай|Модель/геометрия|ε|F|j6 или F/p_e|NESS|
|---|---|---:|---:|---:|---|
|full_f9b055f16d41|QS|0|0.10984009|0.38359889|True|
|full_69151f2f50a7|QS|-0.125|0.11084776|0.36277824|True|
|full_7c1820e764ee|QS|0|0.11092655|0.36191496|True|
|full_728cfb28dbcd|QS|0.125|0.11084776|0.36277824|True|
|full_b48f717c5018|RR_QS|0|0.085033683|0.27522439|True|
|full_19742cc2d08b|RR_QS|-0.125|0.085212239|0.27490698|True|
|full_5222212ebc04|RR_QS|0|0.085234331|0.27473332|True|
|full_8818d1cd657d|RR_QS|0.125|0.085212239|0.27490698|True|
|full_52be73f1ff34|IC1_QS|0|0.093283014|0.33593032|True|
|full_99351db449f5|IC1_QS|-0.125|0.093424731|0.33596146|True|
|full_a2a1b36cf33b|IC1_QS|0|0.093463128|0.33558991|True|
|full_94c7f9229b8c|IC1_QS|0.125|0.093424731|0.33596146|True|
|full_34c4cd5bc192|QS|-0.5|0.10995625|0.37352449|True|
|full_057526d606cd|QS|-0.25|0.1106335|0.36520496|True|
|full_95d08f2169fd|QS|-0.0625|0.11090644|0.36213381|True|
|full_1d4b718da5ca|QS|0.0625|0.11090644|0.36213381|True|
|full_ea882974d544|QS|0.25|0.1106335|0.36520496|True|
|full_693acb27b8a7|QS|0.5|0.10995625|0.37352449|True|
|full_2a3758352f7d|RR_QS|-0.5|0.084897007|0.2773393|True|
|full_fceffb0cef2f|RR_QS|-0.25|0.085146891|0.27541792|True|
|full_ed21b52775d9|RR_QS|-0.0625|0.085228792|0.27477691|True|
|full_e58a80c2f67d|RR_QS|0.0625|0.085228792|0.27477691|True|
|full_c2de31619cb2|RR_QS|0.25|0.085146891|0.27541792|True|
|full_3bafcf8e2513|RR_QS|0.5|0.084897007|0.2773393|True|

Показатели таблицы округлены до 8 значащих цифр; JSON/NPZ сохраняют исходные числа.
Контрасты всех доступных троек: contrasts.json. Корреляции: все временные отсчёты в *_qrt.npz; экстремумы по ним в *_qrt.json. Неразрешённый хвост помечен TAIL_UNRESOLVED.
Отклики с нулевым следом не проверяются на положительность состояния. Новые фон/резонансные разложения требуют физического обоснования и отложенных предсказаний.
Паспорта среды до/после, фактические счётчики и фазовые времена: metrics.json; контрольные суммы: manifest.json.
Полные состояния и финальные QRT-векторы остаются в full/. Проверка времени предшествует научной приёмке.



## Blob 90159f5665b7367cd95f394f5167b6e4ba736c2e

Paths:
- `results/E002e_CORR_CAL_v001_r001/files/README.md`

### Verbatim content

Время: NOT_EVALUABLE; аварийное завершение.

dict() got multiple values for keyword argument 'calibrated'
Частичные данные не приняты.



## Blob 31ff1b1c74767c6d1c27309c423057a4d76331f1

Paths:
- `results/E002e_CORR_CAL_v001_r002/files/README.md`

### Verbatim content

Время: прогноз 13.48 с; внутренний факт 9.81759 с; статус NOT_EVALUABLE.
Полное время процесса, включая окончательную запись/повторную проверку, проверяется по run.json.

# E002e CORR v001

Режим: calibration. Никакой автоматической научной приёмки.
Источник: da5496388a2a809e504182995ebcb7b4637e2e8f.
План/факт: {"NESS": 3, "refinement_NESS": 3, "propagations": 9, "block_steps": 3000, "checkpoint_writes": 27, "block_rhs_calls": 12000, "scalar_rhs_equivalents": 24000} / {"NESS": 3, "refinement_NESS": 3, "propagations": 9, "block_steps": 3000, "checkpoint_writes": 27, "block_rhs_calls": 12000, "scalar_rhs_equivalents": 24000}.

| Модель | Среднее абсолютное относительное отклонение потока | Вердикт |
|---|---:|---|
|IC1_QS|—|CALIBRATION_SHAM_ONLY|
|QS|—|CALIBRATION_SHAM_ONLY|
|RR_QS|—|CALIBRATION_SHAM_ONLY|

Primary интегрирует модуль: затухающий осцилляторный транзиент тоже считается эффектом.
Signed area и условные токи — диагностические показатели, не самостоятельные критерии механизма.
NOT_REJECTED означает отсутствие превышения порога в данном окне/разрешении, не доказательство общей достаточности.
Ненулевой эффект относится ко всем межподсистемным корреляциям, включая классические.
Локальные состояния сохранены только в начальный момент. Энергия взаимодействия может изменяться.
Сравнения между моделями вторичные: исходные возмущения и генераторы различаются.
Хвост за H не оценён. Время восстановления, Фано и автопоэзис не назначаются.
Численные интервалы инженерные, не строгие границы и не статистические сигмы.
На ВМ сохранены начальные состояния и последний checkpoint каждого прогона; resume не реализован.
Корневой manifest.json закрепляется внешним манифестом службы публикации и Git commit.



## Blob f9368dcdc779ebdd85cccab42b2300a324feaa7a

Paths:
- `results/E002e_CORR_ENV_v001_r001/files/README.md`
- `results/E002e_COVERAGE_CAL_v001_r001/files/README.md`
- `results/E002e_ENV_v002_r001/files/README.md`
- `results/E002e_FINAL_CAL_v001_r001/files/README.md`
- `results/E002e_FINAL_CAL_v001_r002/files/README.md`
- `results/E002e_QRT_CAL_v001_r001/files/README.md`
- `results/E002e_SOLVER_CAL_v001_r001/files/README.md`
- `results/E002e_SOLVER_CAL_v001_r002/files/README.md`

### Verbatim content

E002e bounded target VM calibration. No production or F2. Exact data: metrics.json.



## Blob 48ec60cbf4dc9a9f351b3f5916b024d7fc238584

Paths:
- `results/E002e_CORR_EXPORT_v001_r001/files/README.md`

### Verbatim content

Время: прогноз 0.4 с; внутренний факт 0.039184655994176865 с. Полное время см. run.json.

Транспорт опубликованных GitHub-данных без изменения байтов. Никаких новых решений или доступа к неопубликованному архиву. Исходный отчёт 5654dff87b3b7ca9b32ec2ce2a51454316c7ac78.



## Blob d64986ce3ccb82dd270d03292cb50202d2d6e7aa

Paths:
- `results/E002e_CORR_v001_r001/files/README.md`

### Verbatim content

Время: прогноз 75.8449 с; внутренний факт 63.8372 с; статус PASS.
Полное время процесса, включая окончательную запись/повторную проверку, проверяется по run.json.

# E002e CORR v001

Режим: production. Никакой автоматической научной приёмки.
Источник: 426b83c7b5544cb953ca0d60b3abf01d1eb4b76e.
План/факт: {"NESS": 3, "refinement_NESS": 3, "propagations": 9, "block_steps": 30000, "checkpoint_writes": 189, "block_rhs_calls": 120000, "scalar_rhs_equivalents": 240000} / {"NESS": 3, "refinement_NESS": 3, "propagations": 9, "block_steps": 30000, "checkpoint_writes": 189, "block_rhs_calls": 120000, "scalar_rhs_equivalents": 240000}.

| Модель | Среднее абсолютное относительное отклонение потока | Вердикт |
|---|---:|---|
|IC1_QS|0.02938673341851527|MARGINAL_SUFFICIENCY_REJECTED_AT_DECLARED_RESOLUTION|
|QS|0.023264350540408183|MARGINAL_SUFFICIENCY_REJECTED_AT_DECLARED_RESOLUTION|
|RR_QS|0.04035351507510917|MARGINAL_SUFFICIENCY_REJECTED_AT_DECLARED_RESOLUTION|

Primary интегрирует модуль: затухающий осцилляторный транзиент тоже считается эффектом.
Signed area и условные токи — диагностические показатели, не самостоятельные критерии механизма.
NOT_REJECTED означает отсутствие превышения порога в данном окне/разрешении, не доказательство общей достаточности.
Ненулевой эффект относится ко всем межподсистемным корреляциям, включая классические.
Локальные состояния сохранены только в начальный момент. Энергия взаимодействия может изменяться.
Сравнения между моделями вторичные: исходные возмущения и генераторы различаются.
Хвост за H не оценён. Время восстановления, Фано и автопоэзис не назначаются.
Численные интервалы инженерные, не строгие границы и не статистические сигмы.
На ВМ сохранены начальные состояния и последний checkpoint каждого прогона; resume не реализован.
Корневой manifest.json закрепляется внешним манифестом службы публикации и Git commit.



## Blob 6da734ef1495cd58a0a6b9a7f46fbcbe8f41c48b

Paths:
- `results/E002e_ENV_v001_r001/files/README.md`

### Verbatim content

E002e target VM environment probe. No production or F2. Exact data: metrics.json.



---

# T09 recursive README capture — batch 7/8



## Blob 5f146724cf0eb278847dc555561b06478ef79c0a

Paths:
- `results/E002e_F2_v001_r001/files/README.md`

### Verbatim content

Время: прогноз 34 с; факт внутреннего участка 28.9571 с; отклонение -5.04288 с; статус PASS. Полное время процесса проверяется по run.json.

# E002e: F2

Режим: production. Источник: 9d2985bb3ab9cde5ad6a6c03b346d68027d81875.
Объём план/факт: {"small_NESS": 0, "full_NESS": 20, "static_responses": 0, "frequency_responses": 0, "correlation_inputs": 0, "refinement_NESS": 20, "refinement_static_responses": 0, "refinement_frequency_responses": 0} / {"small_NESS": 0, "full_NESS": 20, "static_responses": 0, "frequency_responses": 0, "correlation_inputs": 0, "refinement_NESS": 20, "refinement_static_responses": 0, "refinement_frequency_responses": 0}.
Полная физика: 3 двухуровневых узла и 3 трёхуровневых ребра; 216 состояний, q=0: 14580 координат. J=1, источник/сток=0,5, шум узлов=0,05; точные параметры каждого случая сохранены.

## Состояние проверки

Ошибка: не зарегистрирована.
Малые невязки не являются гарантией ошибки наблюдаемых. Оценки условных величин без независимого уточнения помечены ERROR_UNRESOLVED. Автоматического вывода о Фано нет.

|Случай|Модель/геометрия|ε|F|j6 или F/p_e|NESS|
|---|---|---:|---:|---:|---|
|full_b5f306b7bff7|QS|-0.5|0.11006222|0.38528978|True|
|full_44d7ef7e0cd6|QS|-0.125|0.1109393|0.38031735|True|
|full_661414372cbf|QS|0|0.11101778|0.38013555|True|
|full_651667c3b87b|QS|0.125|0.1109393|0.38031735|True|
|full_71f9a6163608|QS|0.5|0.11006222|0.38528978|True|
|full_8f4fbfb7a5f8|QS|-0.5|0.11011388|0.37841321|True|
|full_dbea07e5c372|QS|-0.125|0.11096321|0.36930404|True|
|full_9217f12319ec|QS|0|0.11103917|0.36865684|True|
|full_141bdc89c1c4|QS|0.125|0.11096321|0.36930404|True|
|full_3079301d242e|QS|0.5|0.11011388|0.37841321|True|
|full_105480181cd6|RR_QS|-0.5|0.085721502|0.25982059|True|
|full_f662f2a0912b|RR_QS|-0.125|0.086051323|0.25629042|True|
|full_4d0b6dc1ce16|RR_QS|0|0.086074331|0.25604201|True|
|full_54efc4d48a3e|RR_QS|0.125|0.086051323|0.25629042|True|
|full_cbb7c2d7b34a|RR_QS|0.5|0.085721502|0.25982059|True|
|full_5d2a9ed4162f|RR_QS|-0.5|0.085615675|0.27980372|True|
|full_8d371074c34a|RR_QS|-0.125|0.085961205|0.2781111|True|
|full_d269932a5ccc|RR_QS|0|0.085985384|0.27799355|True|
|full_a08b3fa8bc47|RR_QS|0.125|0.085961205|0.2781111|True|
|full_435cafc8bbe4|RR_QS|0.5|0.085615675|0.27980372|True|

Показатели таблицы округлены до 8 значащих цифр; JSON/NPZ сохраняют исходные числа.
Контрасты всех доступных троек: contrasts.json. Корреляции: все временные отсчёты в *_qrt.npz; экстремумы по ним в *_qrt.json. Неразрешённый хвост помечен TAIL_UNRESOLVED.
Отклики с нулевым следом не проверяются на положительность состояния. Новые фон/резонансные разложения требуют физического обоснования и отложенных предсказаний.
Паспорта среды до/после, фактические счётчики и фазовые времена: metrics.json; контрольные суммы: manifest.json.
Полные состояния и финальные QRT-векторы остаются в full/. Проверка времени предшествует научной приёмке.



## Blob 377697b28c6df126df9eb871015f3834985ff461

Paths:
- `results/E002e_G_v001_r002/files/README.md`

### Verbatim content

Время: прогноз 6 с; факт внутреннего участка 4.37471 с; отклонение -1.62529 с; статус PASS. Полное время процесса проверяется по run.json.

# E002e: G

Режим: production. Источник: 9112ff1a5205a40ce1604a42212d3a6d4baa13ae.
Объём план/факт: {"small_NESS": 92, "full_NESS": 0, "static_responses": 0, "frequency_responses": 0, "correlation_inputs": 0, "refinement_NESS": 92, "refinement_static_responses": 0, "refinement_frequency_responses": 0} / {"small_NESS": 92, "full_NESS": 0, "static_responses": 0, "frequency_responses": 0, "correlation_inputs": 0, "refinement_NESS": 92, "refinement_static_responses": 0, "refinement_frequency_responses": 0}.
Полная физика: 3 двухуровневых узла и 3 трёхуровневых ребра; 216 состояний, q=0: 14580 координат. J=1, источник/сток=0,5, шум узлов=0,05; точные параметры каждого случая сохранены.

## Состояние проверки

Ошибка: не зарегистрирована.
Малые невязки не являются гарантией ошибки наблюдаемых. Оценки условных величин без независимого уточнения помечены ERROR_UNRESOLVED. Автоматического вывода о Фано нет.

|Случай|Модель/геометрия|ε|F|j6 или F/p_e|NESS|
|---|---|---:|---:|---:|---|
|small_000|4/6|-0.5|0.16064257|0.23668639|True|
|small_001|4/6|-0.125|0.16064257|0.23668639|True|
|small_002|4/6|0|0.16064257|0.23668639|True|
|small_003|4/6|0.125|0.16064257|0.23668639|True|
|small_004|4/6|0.5|0.16064257|0.23668639|True|
|small_005|4/6|-0.5|0.09903406|0.12349435|True|
|small_006|4/6|-0.125|0.088954497|0.10820517|True|
|small_007|4/6|0|0.088105727|0.10695187|True|
|small_008|4/6|0.125|0.088954497|0.10820517|True|
|small_009|4/6|0.5|0.09903406|0.12349435|True|
|small_010|4/6|-0.5|0.083828953|0.10071454|True|
|small_011|4/6|-0.125|0.076196836|0.089896493|True|
|small_012|4/6|0|0.075614367|0.08908686|True|
|small_013|4/6|0.125|0.076196836|0.089896493|True|
|small_014|4/6|0.5|0.083828953|0.10071454|True|
|small_015|4/6|-0.125|0.076196836|0.089896493|True|
|small_016|4/6|0|0.075614367|0.08908686|True|
|small_017|4/6|0.125|0.076196836|0.089896493|True|
|small_018|4/7|-0.5|0.083828953|0.10071454|True|
|small_019|4/7|-0.125|0.076196836|0.089896493|True|
|small_020|4/7|0|0.075614367|0.08908686|True|
|small_021|4/7|0.125|0.076196836|0.089896493|True|
|small_022|4/7|0.5|0.083828953|0.10071454|True|
|small_023|4/7|-0.5|0.10111892|0.12675321|True|
|small_024|4/7|-0.125|0.098289079|0.12233807|True|
|small_025|4/7|0|0.098081639|0.12201687|True|
|small_026|4/7|0.125|0.098289079|0.12233807|True|
|small_027|4/7|0.5|0.10111892|0.12675321|True|
|small_028|4/7|-0.5|0.11481389|0.1490369|True|
|small_029|4/7|-0.125|0.11462639|0.14872111|True|
|small_030|4/7|0|0.11461318|0.14869888|True|
|small_031|4/7|0.125|0.11462639|0.14872111|True|
|small_032|4/7|0.5|0.11481389|0.1490369|True|
|small_033|4/7|-0.125|0.074824733|0.08799281|True|
|small_034|4/7|0|0.069753924|0.081062824|True|
|small_035|4/7|0.125|0.070505229|0.082079263|True|
|small_036|8/6|-0.5|0.22988506|0.42553191|True|
|small_037|8/6|-0.125|0.22988506|0.42553191|True|
|small_038|8/6|0|0.22988506|0.42553191|True|
|small_039|8/6|0.125|0.22988506|0.42553191|True|
|small_040|8/6|0.5|0.22988506|0.42553191|True|
|small_041|8/6|-0.5|0.22451992|0.59376137|True|
|small_042|8/6|-0.125|0.22432702|0.60273162|True|
|small_043|8/6|0|0.22431226|0.60336906|True|
|small_044|8/6|0.125|0.22432702|0.60273162|True|
|small_045|8/6|0.5|0.22451992|0.59376137|True|
|small_046|8/6|-0.5|0.20771212|0.51820109|True|
|small_047|8/6|-0.125|0.20721647|0.52429926|True|
|small_048|8/6|0|0.20718575|0.52474681|True|
|small_049|8/6|0.125|0.20721647|0.52429926|True|
|small_050|8/6|0.5|0.20771212|0.51820109|True|
|small_051|8/6|-0.125|0.20721647|0.52429926|True|
|small_052|8/6|0|0.20718575|0.52474681|True|
|small_053|8/6|0.125|0.20721647|0.52429926|True|
|small_054|8/7|-0.5|0.20771212|0.51820109|True|
|small_055|8/7|-0.125|0.20721647|0.52429926|True|
|small_056|8/7|0|0.20718575|0.52474681|True|
|small_057|8/7|0.125|0.20721647|0.52429926|True|
|small_058|8/7|0.5|0.20771212|0.51820109|True|
|small_059|8/7|-0.5|0.21394247|0.51477258|True|
|small_060|8/7|-0.125|0.21313151|0.51535898|True|
|small_061|8/7|0|0.21307603|0.51540964|True|
|small_062|8/7|0.125|0.21313151|0.51535898|True|
|small_063|8/7|0.5|0.21394247|0.51477258|True|
|small_064|8/7|-0.5|0.22872802|0.56470252|True|
|small_065|8/7|-0.125|0.22858472|0.56302073|True|
|small_066|8/7|0|0.22857451|0.56290347|True|
|small_067|8/7|0.125|0.22858472|0.56302073|True|
|small_068|8/7|0.5|0.22872802|0.56470252|True|
|small_069|8/7|-0.125|0.19502456|0.47765687|True|
|small_070|8/7|0|0.19468429|0.47246434|True|
|small_071|8/7|0.125|0.19502456|0.4696191|True|
|small_072|4/6|-0.125|0.032129645|0.089896493|True|
|small_073|4/6|0|0.03202562|0.08908686|True|
|small_074|4/6|0.125|0.032129645|0.089896493|True|
|small_075|4/7|-0.125|0.037419555|0.14872111|True|
|small_076|4/7|0|0.037418148|0.14869888|True|
|small_077|4/7|0.125|0.037419555|0.14872111|True|
|small_078|4/7|-8|0.23725282|0.3110504|True|
|small_079|4/7|-4|0.23806214|0.31244299|True|
|small_080|4/7|-0.125|0.035784344|0.037112387|True|
|small_081|4/7|0|0.022119816|0.02262017|True|
|small_082|4/7|0.125|0.032239545|0.033313559|True|
|small_083|4/7|4|0.22470936|0.28983886|True|
|small_084|4/7|8|0.23042196|0.29941337|True|
|small_085|4/7|-8|0.23076302|0.2999895|True|
|small_086|4/7|-4|0.22741448|0.29435508|True|
|small_087|4/7|-0.125|0.21033947|0.26636695|True|
|small_088|4/7|0|0.21026283|0.26624406|True|
|small_089|4/7|0.125|0.21033947|0.26636695|True|
|small_090|4/7|4|0.22741448|0.29435508|True|
|small_091|4/7|8|0.23076302|0.2999895|True|

Показатели таблицы округлены до 8 значащих цифр; JSON/NPZ сохраняют исходные числа.
Контрасты всех доступных троек: contrasts.json. Корреляции: все временные отсчёты в *_qrt.npz; экстремумы по ним в *_qrt.json. Неразрешённый хвост помечен TAIL_UNRESOLVED.
Отклики с нулевым следом не проверяются на положительность состояния. Новые фон/резонансные разложения требуют физического обоснования и отложенных предсказаний.
Паспорта среды до/после, фактические счётчики и фазовые времена: metrics.json; контрольные суммы: manifest.json.
Полные состояния и финальные QRT-векторы остаются в full/. Проверка времени предшествует научной приёмке.



## Blob abf62ec972eb6f7fd8ef02554b7c37cb2562fa1a

Paths:
- `results/E002e_RESET_CAL_v001_r001/files/README.md`

### Verbatim content

# E002e RESET: calibration

Время: прогноз 25 с; факт внутреннего участка 11.9024 с; статус NOT_EVALUABLE. Полное время — по служебному run.json.

Source: `9b0eb82eefaa3e91c3a6f6144599f9efa9478c1a`. Протокол: `824216f31702e703162b078ba6ca33a73e5e7e0c93d7e15bcba89e1780cfa9c4`.

J=1, Φ=π/2, ε=0, v=1, φ_n=0,05. QS и RR_QS; γ=0/0,001/0,002. Полное пространство 216, q=0:14580.

План/факт объёма: {'NESS': 4, 'response': 0, 'random_rhs': 13, 'factorizations': 13, 'condition_estimates': 6}. Внутренние обращения к факторам учтены отдельно в каждом solver record.

Primary — знак производной S_F(QS), LU-ветвь с собственным фиксированным τ_E. GMRES проверяет решение и чувствительность к baseline; ветви не усредняются.


## QS

Только известные baseline и закреплённые случайные бесследовые RHS. Новые S_F/F_ss(γ>0) не вычислены.

Факторизации: 7; обращения к факторам: 461; обработанные столбцы RHS: 562.

Экспортированы обе ветви, векторы, хеши targets, невязки, PSD/sector/balance и сертификат единственности.


## RR_QS

Только известные baseline и закреплённые случайные бесследовые RHS. Новые S_F/F_ss(γ>0) не вычислены.

Факторизации: 6; обращения к факторам: 62; обработанные столбцы RHS: 144.

Экспортированы обе ветви, векторы, хеши targets, невязки, PSD/sector/balance и сертификат единственности.


## Ограничения

Интервалы инженерные; согласие решателей и onenormest не являются строгой границей общей ошибки. 20%/10% — научные полосы, численные допуски отдельны.

Каждый reset сохраняет узловое состояние и заменяет рёбра фиксированным τ_E. При конечном γ это одновременно удаление корреляций и закрепление marginal рёбер.

Δ_tail — площадь, не время релаксации или спектральная ширина. P_reset не равен полной цене внешнего устройства.

Фано, квантовая специфичность, объяснение всего преимущества QS и автопоэзис не устанавливаются. Ширина/фон остаются UNRESOLVED.

Все научные точки и диагностические векторы опубликованы; непубликованный архив для этой проверки не нужен. Результат требует приёмки пользователем.




## Blob ef809db815a48e987b487b765c07fd622e429cdf

Paths:
- `results/E002e_RESET_v001_r001/files/README.md`

### Verbatim content

# E002e RESET: production

Время: прогноз 16.7408 с; факт внутреннего участка 11.9793 с; статус PASS. Полное время — по служебному run.json.

Source: `8bf153b67f527f0f7409163fa7f528b053a0a332`. Протокол: `824216f31702e703162b078ba6ca33a73e5e7e0c93d7e15bcba89e1780cfa9c4`.

J=1, Φ=π/2, ε=0, v=1, φ_n=0,05. QS и RR_QS; γ=0/0,001/0,002. Полное пространство 216, q=0:14580.

План/факт объёма: {'NESS': 12, 'response': 4, 'random_rhs': 0, 'factorizations': 12, 'condition_estimates': 6}. Внутренние обращения к факторам учтены отдельно в каждом solver record.

Primary — знак производной S_F(QS), LU-ветвь с собственным фиксированным τ_E. GMRES проверяет решение и чувствительность к baseline; ветви не усредняются.


## QS

S_F=0.0465854386263 ± 1e-10; H_sign: SUPPORTED.

A₂₀=0.0464512961646; H_window: SUPPORTED; Δ_tail=0.000134142461764 ± 2.63e-06.

Слабый режим: SUPPORTED.


| γ | ΔF | u_ΔF | Qγ | Линейность |
|---|---:|---:|---:|---|
| 0.001 | 4.64705539007e-05 | 1e-10 | 0.0464705539007 | SUPPORTED |
| 0.002 | 9.2712670323e-05 | 1e-10 | 0.0463563351615 | SUPPORTED |

| γ | F | ΔE/event | P_reset | I(N:E) |
|---|---:|---:|---:|---:|
| 0.0 | 0.110926546776 | 1.4514109e-20 | 0 | 0.36214292 |
| 0.001 | 0.110973017329 | 1.5395986e-20 | 1.5395986e-23 | 0.36126493 |
| 0.002 | 0.111019259446 | 1.6269239e-20 | 3.2538477e-23 | 0.36039162 |
Факторизации: 6; обращения к факторам: 349; обработанные столбцы RHS: 431.

Экспортированы обе ветви, векторы, хеши targets, невязки, PSD/sector/balance и сертификат единственности.


## RR_QS

S_F=0.0679229240974 ± 1e-10; H_sign: SUPPORTED.

A₂₀=0.0679334006123; H_window: SUPPORTED; Δ_tail=-1.04765149805e-05 ± 3.27e-06.

Слабый режим: SUPPORTED.


| γ | ΔF | u_ΔF | Qγ | Линейность |
|---|---:|---:|---:|---|
| 0.001 | 6.78514947891e-05 | 1e-10 | 0.0678514947891 | SUPPORTED |
| 0.002 | 0.000135560357919 | 1e-10 | 0.0677801789597 | SUPPORTED |

| γ | F | ΔE/event | P_reset | I(N:E) |
|---|---:|---:|---:|---:|
| 0.0 | 0.085234330506 | -6.7679569e-20 | -0 | 0.24932183 |
| 0.001 | 0.0853021820008 | -6.7490554e-20 | -6.7490554e-23 | 0.24861 |
| 0.002 | 0.0853698908639 | -6.7302621e-20 | -1.3460524e-22 | 0.24790298 |
Факторизации: 6; обращения к факторам: 67; обработанные столбцы RHS: 150.

Экспортированы обе ветви, векторы, хеши targets, невязки, PSD/sector/balance и сертификат единственности.


## Ограничения

Интервалы инженерные; согласие решателей и onenormest не являются строгой границей общей ошибки. 20%/10% — научные полосы, численные допуски отдельны.

Каждый reset сохраняет узловое состояние и заменяет рёбра фиксированным τ_E. При конечном γ это одновременно удаление корреляций и закрепление marginal рёбер.

Δ_tail — площадь, не время релаксации или спектральная ширина. P_reset не равен полной цене внешнего устройства.

Фано, квантовая специфичность, объяснение всего преимущества QS и автопоэзис не устанавливаются. Ширина/фон остаются UNRESOLVED.

Все научные точки и диагностические векторы опубликованы; непубликованный архив для этой проверки не нужен. Результат требует приёмки пользователем.




## Blob 173a935e387a4bd7a475830233b7a1845705b015

Paths:
- `results/LAB_20261028_EXPECTED_FAIL_01/files/README.md`

### Verbatim content

# Integration test report

This is a transport test, not a scientific model.

- Run: `LAB_20261028_EXPECTED_FAIL_01`
- Source commit: `5bccf44106b8015b07072863e35e544b19e85626`
- Expected sum: 120; actual: 120.
- Execution mode: `expected_failure`.
- Detailed data: 4096 records; 16 time bins; exact histogram and statistics.
- Full file: 32768 bytes retained on the VM; see `data_manifest.json`.

The actual process exit code is in the parent `run.json`. Mode `expected_failure` deliberately exits with code 7.



## Blob 2042360312b91f85dc9c9385c6bdf589e34b25aa

Paths:
- `results/LAB_20261028_SUCCESS_01/files/README.md`

### Verbatim content

# Integration test report

This is a transport test, not a scientific model.

- Run: `LAB_20261028_SUCCESS_01`
- Source commit: `a7c5ae61784a740e49c2134cf3eb892668dbc076`
- Expected sum: 10; actual: 10.
- Execution mode: `success`.
- Detailed data: 4096 records; 16 time bins; exact histogram and statistics.
- Full file: 32768 bytes retained on the VM; see `data_manifest.json`.

The actual process exit code is in the parent `run.json`. Mode `expected_failure` deliberately exits with code 7.



## Blob 922679640912ad2ff77118e175c6ac90d3eb3112

Paths:
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/integrated_cal_e8f3eb2_20261107/input/vm-lab/experiments/now_integrated_v1/README.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/integrated_scope_cal_6656475_20261107/input/vm-lab/experiments/now_integrated_v1/README.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/integrated_scope_cal_ea49ebc_20261107/input/vm-lab/experiments/now_integrated_v1/README.md`

### Verbatim content

# NOW_INTEGRATED_CONTINUATION_V1 — исполняемый пакет

Версия 0.2-reviewed. Исправления после соседских ревизий и Copilot; исходник
этой версии фиксируется до авторских дымовых. Журнал исполнения хранится отдельно
от нормативной спецификации. Старый кандидат 0.1 сохранён в commit 18aa961.

Путь: источник → доставка → локальная запись/чтение → производство A → списание
унаследованного A → оплаченный контакт → коррекция → передача аппарата и содержания
потомку. Все ветви используют этот исполнитель и общий баланс.

## Основание и границы

[Общая постановка](../../analysis/INTEGRATED_EXPERIMENT_20261107/EXPERIMENT_DESIGN.md)
сохраняется целиком. Её исторический baseline 55a9e69 и baseline реализации
0cf0f113 — последовательные ревизии, а не конкурирующие реестры. Авторитетный
реестр содержит 125 R, 42 C, 10 L; карточки не переписывались из соседского пересказа.
Полные основания и нормы входят в source manifest.

Даны: закон синтеза, геометрия Минковского 1+1, потенциальные носители и адреса,
собственные часы, первичный катализатор, расписание, конечный донор и банки памяти.
Новый A — новый материальный экземпляр заданного операционального типа. Его
компетентность теперь проверяется по шаблону и интерфейсам; химическое происхождение
этих возможностей не выведено. Контакт — локальный оплаченный gate, не генезис
геометрии. Контактный адрес и адрес потомка разделены.

A совмещает писателя, читателя, катализатор и корректирующий аппарат. Рабочие
действия нового A проверяются после удаления унаследованного A, в том числе
при записи/чтении на следующем носителе. Мутантный шаблон и отключённые интерфейсы
являются отрицательными контролями. Разные физические Aw/Ar остаются расширением.

Кредиты ≠ джоули; отдельные точные балансы кредитов и материала включают донор,
транзит, недоступные остатки, расход и отходы. В matched-контролях отключённые
производство, ремонт и коррекция удерживают свои лимиты. Natural-контроли сохраняют
неиспользованный ресурс доступным. Это два разных вопроса, оба явно заданы.
Термодинамическое замыкание, reset среды и бесконечное питание не заявляются.

Разделены конечный inbox с TTL, физический банк записей и decode slots.
Подготовка самих банков импортирована. Расписание однократное; содержание
определяет выполнение действий, но не порождает расписание. Поздняя доставка
проверяет конкретный дедлайн. Транспорт надёжный: весь R125 lease/cancel/loss/multi
этим не объявляется исправленным. Чужое состояние и журнал исследователя
не входят в локальный контроллер.

Квантовая ветвь — конечная унитарная память ортогонального классического содержания
с bright/dark, конечными модами и CP-чтением. Нормировка, PSD, условное состояние
и фактическое clip/renormalization проверяются. Неизвестное квантовое состояние
не копируется. Нет континуального BIC, носителя C021/R097, PW или доказанного
универсального генетического инварианта. Импульс загрузки задан и оплачен кредитом.

## Объём и предрегистрация

59 конфигураций, 44 контраста. Основной пакет: 59 полных конечных перечислений
и 192 контрольных Monte Carlo-траектории (3×64). Четыре классических входа имеют
точные рациональные веса. В квантовой ветви суммируются все положительные
вычисленные исходы, без отсечения вероятности; линейная алгебра остаётся численной.
У каждого дерева предел 4096 узлов: превышение — остановка, не скрытый переход
к выборке. Укрупнённая задача перечисления не тождественна одной траектории.

[PROTOCOL.json](preregistration/PROTOCOL.json) задаёт единственные пороги;
[CASES.json](preregistration/CASES.json) — вмешательства;
[ANCESTOR_FORECAST.md](ANCESTOR_FORECAST.md) — предзапусковые обещания предкам.
Число поддержанных поколений, условная передача, функция потомка, ресурс и
совместный профиль считаются отдельно. TV относится к заранее названным конечным
наблюдаемым; оценка на выборке не доказывает близость полных распределений.
Возврат предку трёхзначный: SUPPORTED / REFUTED / INCONCLUSIVE для прогноза кандидата.
Старое научное утверждение предка этим автоматически не подтверждается.

## Среда, хранение и остановка

[Измеренная ВМ](../../analysis/VM_ENVIRONMENT_20261107/RESULT.md): квота 7 CPU,
лимит worker 12,49 ГиБ, свободно 4,34 ГиБ; фактический BLAS однопоточен.
Базовый исполнитель использует один процесс/один поток. Параллелизм — предмет
последующей калибровки, не обещанное семикратное ускорение.

Дымовой лимит: 600 с, 2 ГиБ адресного пространства/RSS, 256 МиБ вывода на запуск.
Весь smoke_suite ограничен 600 с. Перед записью проверяется запас 2 ГиБ диска.
Основной черновой предел — 3600 с / 4 ГиБ / 1 ГиБ; это предел, не прогноз.
Объём и время main подтверждаются калибровкой исправленного исполнителя на ВМ.

Внешний supervisor ограничивает время и RSS даже при зависшем численном коде.
Попытки имеют отдельный журнал затрат; возобновление не обнуляет время.
Если сам supervisor погиб без финальной записи, его неучтённая попытка консервативно
списывает зарезервированный предел. Прерывание SIGTERM записывается корректно.
Контрольные точки атомарны с fsync файла/каталога; готовые строки проверяются
по хешам. Полный журнал не сериализуется после каждого события, сохраняется
выбранная подробная трасса. Итоговые данные не дублируются в TRAJECTORIES.json.

## Команды

После публикации создаются SOURCE_MANIFEST.json и REVIEW_ACCEPTANCE.json,
которые связывают все локальные файлы с проверенным GitHub commit/tree/blob.
Они лежат вне хешируемой нормативной спецификации, чтобы не создавать самохеш.
Подмена коммита или файла блокирует старт и возобновление. Git checkout не
обязателен на изолированной ВМ: допустим проверенный экспорт того же коммита.

```bash
python tools/smoke_suite.py --output /ABS/NEW_SMOKE_DIR --source-commit COMMIT --source-manifest /ABS/SOURCE_MANIFEST.json --acceptance /ABS/REVIEW_ACCEPTANCE.json
python run.py --phase smoke --output /ABS/NEW_DIR --source-commit COMMIT --source-manifest /ABS/SOURCE_MANIFEST.json --acceptance /ABS/REVIEW_ACCEPTANCE.json
# После остановки — та же команда с --resume и без диагностического --fault.
```

smoke_suite запускает unit-тесты, весь набор smoke-кейсов и реальные сбои:
после записи строки, после checkpoint (оба после ≥80%), при финализации,
SIGTERM после ≥80%, зависание с watchdog, испорченная готовая строка и неверный
коммит. Возобновлённые научные payload-хеши должны совпасть с непрерывным запуском.
Это ограниченная проверка надёжности, а не гарантия отсутствия любых отказов.

Main дополнительно требует успешный полный smoke, совпадающую среду ВМ,
измеренный прогноз и актуальное разрешение main в квитанции. Данная работа
разрешает сборку и дымовые; основной опыт не отправляется автоматически.

## Остатки общего проекта

[IMPLEMENTATION_MAP.json](preregistration/IMPLEMENTATION_MAP.json) сохраняет
X01–X16 и именованные непокрытые механизмы. Пакет полный для объявленного
вычислительного класса; библиотека модулей не закрывает L01–L10. Генеалогия
оценивает исходное обещание, а не количество файлов или ссылок.



## Blob 0d35f557ec54fcd65bb2cad70657634456467789

Paths:
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/x26_v3_cal_54f8e7d_20261109/source/README.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/x26_v3_cal_847504d_20261109/source/README.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/x26_v3_main_54f8e7d_20261109/source/README.md`

### Verbatim content

# X26_R040_ANALYTIC_BATH — VM-ready conditional spectral package

**Code package status:** executable conditional R040 model and local tests.
**Scientific status:** not ADD-derived; no BIC has been found in the user's physical system.
**VM status:** prepared for later transfer; no target-VM calibration or submit has been performed.

## Integrated ADD–Phi–R040–Psi extension (v0.2.0)

The v0.2.0 source adds an **optional conditional pipeline** for the explicit interface postulates in `X26_MAPPING_POSTULATES.md`. It is not a derivation of a quantum Hamiltonian or loading reservoir from ADD.

- `x26r040.add_mapping`: verifies the pinned `carrier.py` Git blob, exports ordered local motifs, evaluates the declared local-density/local-barrier `Phi`, and emits a K-preserving motif-permutation control plus one actual `full_step`.
- `x26r040.loading`: driven coherent loading with signed, gross-input and recovered work channels.
- `x26r040.thermal_loading`: a separate detailed-balance Davies-type loading reservoir. It is a distinct postulate, not the scattering bath.
- `x26r040.resource_ledger`: explicit fuel, precursor, actuator, reset, heat and entropy bookkeeping; absent conversions/capacities stay `NOT_EVALUABLE`.
- `x26r040.transfer`: isometry and moving-projector intertwining tests for a separately declared `T_X`.
- `x26r040.integrated` / `x26r040.full_cli`: orchestration and fail-closed preflight for the complete conditional pipeline.
- `x26r040.workload_integrated`: declared operation inventory for runtime planning.

The new template `configs/X26_ADD_R040_LOADING.template.json` intentionally contains null or unaccepted inputs. The complete runner therefore blocks until the user explicitly accepts `Phi`, `Psi`, transfer and resource assumptions and supplies the carrier snapshot, role anchors and nested spectral manifest. No default parameter set is silently promoted to ADD-derived.

Run a fail-closed preflight:

```bash
PYTHONPATH=. python -m x26r040.full_cli \
  --manifest configs/X26_ADD_R040_LOADING.template.json \
  --outdir output/integrated-preflight --preflight-only
```

After supplying and freezing an accepted manifest, execute the same entry point without `--preflight-only`. The installed console command is `x26-r040-full`. This is a local runner only; it does not submit a VM job.

## What this package implements

1. The inherited three-mode R040 trimer in basis `(V,1,2)`.
2. An explicitly imported homogeneous 1D tight-binding bath coupled only to mode `2`.
3. Its analytic local Green function, causal physical branch, and adjacent second-sheet continuation.
4. Exact Feshbach/Schur reduction retaining the eliminated mode and bath through an energy-dependent `2x2` operator.
5. The continuous reduced spectral density **and** the discrete point-mass residues outside the bath band.
6. Direct BIC conditions separated from nonlinear second-sheet resonance poles.
7. Finite periodic-ring diagnostics with no invented irreversible finite-N width, plus the exact static no-loading projector check on the full finite trimer+ring Hamiltonian.
8. A separate driven-loading interface that requires an explicit control Hamiltonian and reports external work, while leaving actuator/reset/reservoir costs unevaluated without their models.
9. A standalone Fano line-shape control that never classifies its zero as a BIC.

It deliberately does not derive `H_d`, `V`, `W`, bath hopping, or the loading controller from `K1,K2` or from the ADD graph.

## Install and local tests

```bash
python -m pip install -r requirements.txt
PYTHONPATH=. python -m unittest discover -s tests -v
```

## Preflight

The frozen template contains null physical parameters and is expected to fail:

```bash
PYTHONPATH=. python -m x26r040.cli \
  --manifest configs/R040_SPECTRAL_INPUT.template.json \
  --outdir output/preflight --preflight-only
```

Exit code `2` is the correct blocking outcome. It must not be bypassed by setting source labels to `VALIDATED`; every parameter must have an explicit source class and evidence/assumption text, and model assumptions must be explicitly accepted.

## VM execution interface

After the model inputs, source classes, numerical grids, pole seeds, target-VM calibration and runtime forecast have been fixed and accepted, transfer this package at one fixed Git commit SHA to the VM using the repository's existing `infra/LAUNCH_RUNBOOK.md` route. Do not use this package to create a parallel VM submit mechanism.

The executable entry point after installation is:

```bash
./run_vm.sh /path/to/frozen_manifest.json /path/to/new_output_dir
```

`run_vm.sh` only runs the package in the environment where it is invoked. It does **not** submit to the VM queue. VM submission must use the existing project launcher and its source-digest/runtime gates.

## Input template and epistemic provenance

- `configs/R040_SPECTRAL_INPUT.template.json` is intentionally incomplete.
- `IMPORTED_ZERO_ROW.json` lists inherited ADD evidence, R040 conditional assumptions, the imported bath law, the missing ADD-to-local-Hamiltonian rule, and missing loading/resource inputs.
- `WORKLOAD_VOLUME.template.json` and `RUNTIME_GATE.template.json` are intentionally `NOT_EVALUABLE` until the manifest and target-VM calibration are frozen. A filled manifest emits exact declared operation counts, not a time forecast.

Allowed input provenance classes: `ADD_DERIVED`, `MODEL_ASSUMPTION`, `EXTERNAL_CALIBRATION`, `NOT_AVAILABLE`. Evidence hashes prove file identity, not the truth of its physical claims.

## Important interpretation constraints

- `BIC_IN_CONDITIONAL_R040_TIGHT_BINDING_MODEL` means exactly that, not ADD-derived physics.
- A finite N ring is a closed Hermitian bath. It has a discrete spectrum and recurrences; the code never calls its finite-size eigenstate a continuum BIC.
- `J_eff(E)` is only the absolutely-continuous part of the reduced spectral measure. Q-block bound states appear as explicit point masses.
- The second-sheet pole equation and direct embedded-eigenvalue test are separate outputs.
- `x26r040.fano` is only a phenomenological line-shape control. A full multi-port Fano scattering observable requires a separately specified scattering background and ports.
- A driven loading calculation is a different protocol. `external_work_model_units` is not a complete actuator cost or thermodynamic resource ledger.

## Research lineage (not promoted)

Parents: R040/R041/R042, R105, R115, ADD carrier and K-revision. The package is a design/executable implementation for a conditional R040 spectral branch. It does not change the status of R040, R041, R042, R105, R115, L05, B09, R125 or NOW. No main scientific run is authorised or performed by this commit.



---

# T09 recursive README capture — batch 8/8



## Blob d8cc37723af2a6fdba4fb4b8bca04c3e41dd5fc4

Paths:
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/x26_v3_cal_54f8e7d_20261109/source/README_V3.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/x26_v3_cal_847504d_20261109/source/README_V3.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/x26_v3_main_54f8e7d_20261109/source/README_V3.md`

### Verbatim content

# X26 v0.3 physical run

Authoritative scope: RUN_CONTRACT.md + PHYSICAL_MANIFEST.json + x26r040/physical.py.
Inherited v0.1/v0.2 README/templates/CHECKS are historical, not this run's readiness receipt.
The old full manifest is deliberately rejected. Use:

    python -m unittest discover -s tests -v
    python -m x26r040.physical_cli --manifest PHYSICAL_MANIFEST.json --outdir NEW_DIR --mode preflight

Main requires the pinned bundle, a target-VM calibration, and its matching runtime gate.
The conditional model and the run are authorized by the user's 9 November instruction.
No ADD derivation, spontaneous symmetry breaking, autonomous resource reproduction,
or correspondence to the authors' exact named-graph model is asserted.



## Blob ca65f67d8d9a50c714de40991e91b0cc494aa7bd

Paths:
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/x26r040_cal_02a8192_20261109/X26_R040_ANALYTIC_BATH/README.md`
- `results/VM_WORKSPACE_SNAPSHOTS/20261109T183515Z_01c68d56/files/results/x26r040_cal_e71d871_20261109/X26_R040_ANALYTIC_BATH/README.md`

### Verbatim content

# X26_R040_ANALYTIC_BATH — VM-ready conditional spectral package

**Code package status:** executable conditional R040 model and local tests.
**Scientific status:** not ADD-derived; no BIC has been found in the user's physical system.
**VM status:** prepared for later transfer; no target-VM calibration or submit has been performed.

## What this package implements

1. The inherited three-mode R040 trimer in basis `(V,1,2)`.
2. An explicitly imported homogeneous 1D tight-binding bath coupled only to mode `2`.
3. Its analytic local Green function, causal physical branch, and adjacent second-sheet continuation.
4. Exact Feshbach/Schur reduction retaining the eliminated mode and bath through an energy-dependent `2x2` operator.
5. The continuous reduced spectral density **and** the discrete point-mass residues outside the bath band.
6. Direct BIC conditions separated from nonlinear second-sheet resonance poles.
7. Finite periodic-ring diagnostics with no invented irreversible finite-N width, plus the exact static no-loading projector check on the full finite trimer+ring Hamiltonian.
8. A separate driven-loading interface that requires an explicit control Hamiltonian and reports external work, while leaving actuator/reset/reservoir costs unevaluated without their models.
9. A standalone Fano line-shape control that never classifies its zero as a BIC.

It deliberately does not derive `H_d`, `V`, `W`, bath hopping, or the loading controller from `K1,K2` or from the ADD graph.

## Install and local tests

```bash
python -m pip install -r requirements.txt
PYTHONPATH=. python -m unittest discover -s tests -v
```

## Preflight

The frozen template contains null physical parameters and is expected to fail:

```bash
PYTHONPATH=. python -m x26r040.cli \
  --manifest configs/R040_SPECTRAL_INPUT.template.json \
  --outdir output/preflight --preflight-only
```

Exit code `2` is the correct blocking outcome. It must not be bypassed by setting source labels to `VALIDATED`; every parameter must have an explicit source class and evidence/assumption text, and model assumptions must be explicitly accepted.

## VM execution interface

After the model inputs, source classes, numerical grids, pole seeds, target-VM calibration and runtime forecast have been fixed and accepted, transfer this package at one fixed Git commit SHA to the VM using the repository's existing `infra/LAUNCH_RUNBOOK.md` route. Do not use this package to create a parallel VM submit mechanism.

The executable entry point after installation is:

```bash
./run_vm.sh /path/to/frozen_manifest.json /path/to/new_output_dir
```

`run_vm.sh` only runs the package in the environment where it is invoked. It does **not** submit to the VM queue. VM submission must use the existing project launcher and its source-digest/runtime gates.

## Input template and epistemic provenance

- `configs/R040_SPECTRAL_INPUT.template.json` is intentionally incomplete.
- `IMPORTED_ZERO_ROW.json` lists inherited ADD evidence, R040 conditional assumptions, the imported bath law, the missing ADD-to-local-Hamiltonian rule, and missing loading/resource inputs.
- `WORKLOAD_VOLUME.template.json` and `RUNTIME_GATE.template.json` are intentionally `NOT_EVALUABLE` until the manifest and target-VM calibration are frozen. A filled manifest emits exact declared operation counts, not a time forecast.

Allowed input provenance classes: `ADD_DERIVED`, `MODEL_ASSUMPTION`, `EXTERNAL_CALIBRATION`, `NOT_AVAILABLE`. Evidence hashes prove file identity, not the truth of its physical claims.

## Important interpretation constraints

- `BIC_IN_CONDITIONAL_R040_TIGHT_BINDING_MODEL` means exactly that, not ADD-derived physics.
- A finite N ring is a closed Hermitian bath. It has a discrete spectrum and recurrences; the code never calls its finite-size eigenstate a continuum BIC.
- `J_eff(E)` is only the absolutely-continuous part of the reduced spectral measure. Q-block bound states appear as explicit point masses.
- The second-sheet pole equation and direct embedded-eigenvalue test are separate outputs.
- `x26r040.fano` is only a phenomenological line-shape control. A full multi-port Fano scattering observable requires a separately specified scattering background and ports.
- A driven loading calculation is a different protocol. `external_work_model_units` is not a complete actuator cost or thermodynamic resource ledger.

## Research lineage (not promoted)

Parents: R040/R041/R042, R105, R115, ADD carrier and K-revision. The package is a design/executable implementation for a conditional R040 spectral branch. It does not change the status of R040, R041, R042, R105, R115, L05, B09, R125 or NOW. No main scientific run is authorised or performed by this commit.



## Blob 431728c65ae5ee8318e31edbe0d96fcb8b4cbf36

Paths:
- `results/X26_V3_MAIN_54f8e7d6_20261109_RAW/README.md`

### Verbatim content

# X26 v0.3 — полный сырой результат основного прогона

Каталог содержит байт-в-байт экспорт output с ВМ. Ничего не пересчитывалось,
NPZ не распаковывались и не пересжимались.

## Состав

- 249 подробных JSON строк опыта;
- 156 NPZ: cycle-матрицы и ramp-векторы;
- 12 файлов output-корня: подготовка, среда, checkpoint, runtime gate,
  preflight, process/launcher receipts, output manifest, результаты,
  индекс строк, тайминги и workload;
- PUBLICATION_MANIFEST.json с SHA-256, размерами и Git blob SHA каждого файла.

## Содержимое NPZ

Cycle: rho_load, rho_after, rho_final, H_before, H_after, T, P_before, P_after.
Ramp: times, ket. Это сохранённая сетка вывода, не все внутренние шаги решателя.

В cycle NPZ нет полной временной серии матриц плотности во время загрузки.
JSON содержит сохранённые ряды населения, энергии и норм. Отсутствующие
промежуточные фазы по одним населённостям восстановить нельзя.

## Назначение

- D01: отличить сохранение защищённого состояния от простого заселения сектора;
- D02: разобрать спад тёмного населения и отдельно проверить ресурсный учёт;
- D03: сопоставить движущийся проектор, leakage и bath population.

Население сектора само по себе не доказывает сохранение исходной матрицы.
Условия модели и границы описаны в соседнем X26 RESULT.md.

Квитанция закреплена на commit cb8780fc8857fa036e456b63718030dbb37a4130.
Исходный прогон: 54f8e7d6974b2059b150214021dc74a5ce6e2583.



## Blob 4c0dd35e9ae88e5bd25c7b389dad012658462fc9

Paths:
- `third_party/piecewise_flat_qg/README.md`

### Verbatim content

# Авторские исходники piecewise-flat quantum gravity

Авторы: Mihailo Djordjevic, Igor Prlina, Marko Vojinovic, Institute of Physics
Belgrade. Источник: [Zenodo 23547326](https://doi.org/10.5281/zenodo.23547326),
версия 1.0.0; [статья](https://arxiv.org/abs/2610.31776).

`upstream_cpp.tar.xz` содержит 95 файлов исходного каталога `algorithms/cpp`,
включая численную библиотеку, её тесты, триангулятор, три генератора, CMake и
лицензии. Служебные данные системы контроля версий не входят в снимок.
Содержимое исходных файлов не изменено. `UPSTREAM.json` фиксирует SHA-256 каждого
файла, исходного ZIP и нашего архива. MD5 исходного ZIP сверён с метаданными Zenodo.

Лицензия записи Zenodo — GPL-3.0-or-later. Текст GPL сохранён в `LICENSE`;
лицензионные файлы компонентов, включая RapidXML, сохранены внутри снимка.
Наши адаптеры также помечены GPL-3.0-or-later. Архив не содержит собранных бинарников.

Сборка и применение: [tools/piecewise_flat_qg](../../tools/piecewise_flat_qg/README.md).



## Blob 93d40c809ce81a8738fbd3f9f6625afc7002fea0

Paths:
- `tools/piecewise_flat_qg/README.md`

### Verbatim content

# Авторское C++-ядро с интерфейсом Python

Здесь используется оригинальная библиотека `symmetric_matrix_signature` из
[кода сербской группы](../../third_party/piecewise_flat_qg/README.md).
Алгоритм не переписан на Python: тонкий C ABI принимает пакет симметричных матриц,
а Python получает инерцию `(число положительных, отрицательных, нулевых)` и
диагностику. Это самостоятельный инструмент; NOW v0.3 его пока не вызывает.

## Сборка и проверка

Из корня репозитория, в Linux с компилятором C++11, Python 3.12+ и NumPy:

```bash
python tools/piecewise_flat_qg/build_and_check.py \
  --build /tmp/vm-lab-piecewise-flat-qg \
  --report /tmp/vm-lab-piecewise-flat-qg-build.json
```

Скрипт работает без скачиваний и CMake: проверяет закреплённые хеши, собирает
библиотеку, восемь авторских тестовых наборов, три исходных генератора и малую
проверку склейки. Затем проверяет Python-интерфейс и измеряет три способа
классификации на 4096 матрицах 4×4. Общий предел исполнения — 300 секунд;
команды, времена и вывод сохраняются в отчёте. Большие авторские генераторы
только собираются. Их запуск не входит в эту команду. Исходные CMake-файлы
сохранены для дальнейшего освоения стандартной авторской сборки.

Сборка использует `-O2 -fno-fast-math`: свободное преобразование вычислений
компилятором здесь нежелательно. Выводы о скорости относятся к измеренной
машине и задаче, а не к языку вообще.

## Использование

```python
import sys
import numpy as np

sys.path.insert(0, "tools/piecewise_flat_qg")
from signature_kernel import SignatureKernel

kernel = SignatureKernel("/tmp/vm-lab-piecewise-flat-qg/libvm_signature.so")
result = kernel.classify(np.diag([1., 1., 1., -1.]))
print(result["counts"])  # [[3, 1, 0]]
```

Можно передать массив формы `(batch, n, n)` одним вызовом. Допустимы
`1 <= n <= 256` и `1 <= batch <= 1000000`, с учётом доступной памяти.
По умолчанию любой ненадёжный результат вызывает `ValueError`. Для исследования
причины нужно явно вызвать `classify(matrices, strict=False)` и читать
`status`, `reliable`, `symmetry_adjusted`, `numerically_ambiguous`,
`zero_tolerance`; строку с ошибкой нельзя использовать как классификацию.

Обёртка не исправляет симметрию входа молча. Авторское ядро может усреднить
незначительную асимметрию, но помечает такой результат ненадёжным, и строгий
интерфейс его отвергает. Если симметризация обоснована построением матрицы,
её следует сделать явно до вызова и сохранить размер поправки.

## Что перенесено

- Оригинальная LDLᵀ-факторизация с выбором блоков 1×1/2×2, масштабированием
  и проверкой чувствительности результата к порогу.
- Пакетный вызов C++ из Python: Python управляет опытом, C++ выполняет ядро.
- Авторские проверки и дополнительная проверка нашего интерфейса.
- Триангулятор: `mesh_probe.cpp` строит два 4-симплекса с общей гранью и минимальную
  4-сферу, проверяет инцидентности и общие объекты рёбер.

`1e-30` из генераторов — порог знака детерминанта Кэли–Менгера. Это **не**
порог классификатора LDLᵀ: у него собственные масштабные и машинные допуски.
Ни один из этих методов не гарантирует точную классификацию произвольно близко
к вырождению. Честный флаг неопределённости — полезная часть результата.

Проверенные результаты и ограничения: [RESULT.md](../../analysis/SERBIAN_CPP_ADOPTION_20261108/RESULT.md).

## Связь с NOW и исследованием времени

`audit_now_geometry.py` читает сохранённый snapshot NOW без исполнения новых
траекторий. Он восстанавливает заданную 1+1-геометрию из интервалов, проверяет
причинность зарегистрированных передач и показывает, что отражение времени
не меняет сигнатуру. Использует ненормированную Gram-форму, поэтому поддерживает
нулевые интервалы световых каналов без деления на ноль.

[Результат, команда и предложения для общего опыта](../../analysis/SERBIAN_TIME_BRIDGE_20261108/RESULT.md).



---

# Additional recursive README files found in T inventory



## T04 — `README.md`

- Repository: https://github.com/wjcunningham7/causets
- Pinned commit: `25f6f090f12da79f59c44b93738d90c2b0217c22`
- Git blob SHA: `fd42db32e33ea57cd0a63584ff02ef992ed560f3`
- Exact blob bytes: 13 UTF-8 characters (GitHub blob content)

### Verbatim content

doc/README.md


## T05 — `campaigns/001-chandrasekaran-2611.34924/reviews/README.md`

- Repository: https://github.com/PhantasticUniverse/solve-quantum-gravity
- Pinned commit: `d24cf9bb3cc8a68c16f04ef1b6e840fec8527f42`
- Git blob SHA: `d219f8d521a90e6f2b5353bd153b09b154c4cc66`
- Exact blob bytes: 697 UTF-8 characters (GitHub blob content)

### Verbatim content

# Independent Specialist Layer 2 Reviews (Append-Only Ledger)

Currently **0 signed independent external theoretical-physics reviews** are recorded for Campaign 001.

Qualified external physicists wishing to submit a signed agreement, disagreement, or scope narrowing on any claim `C01`–`C11` may open [Issue Form 03](https://github.com/PhantasticUniverse/solve-quantum-gravity/issues/new?template=03-correction-or-scope-review.yml) or submit a single-file PR adding `R<nnn>.json` here with keys: `id`, `claim_id`, `reviewer`, `affiliation`, `date` (`YYYY-MM-DDTHH:MMZ`), `verdict` (`confirmed_faithful` | `scope_narrowed` | `flagged_mismatched` | `known_prior_art`), `scope`, `url`, `rationale`.



## T06 — `profiling/README.txt`

- Repository: https://github.com/nanograv/PINT
- Pinned commit: `5ffea75593bc025968474ce542990288f88e95bc`
- Git blob SHA: `59744b3dab04cf7b9a67551cc92e2dfe40e0239e`
- Exact blob bytes: 3000 UTF-8 characters (GitHub blob content)

### Verbatim content

This directory contains a suite of benchmark codes for PINT. It only lives here and is not installed as part of
any PINT packages.

To run the codes, there are a couple of prerequisites, besides just a working PINT install.

# Get .tim file needed from here (it is large so is not made part of PINT):
curl -O https://data.nanograv.org/static/data/J0740+6620.cfr+19.tim

# Also, a couple of other packages are required:
# First, if you want to run `run_profile.py` you need the "dot" program,
# which is part of the graphviz package (try your package manager to install this)
# It also uses the python packages gprof2dot and py-cpuinfo
# Those should be installed if you did `pip install -r requirements_dev.txt`

# Then to run to the top level benchmark suite, just run
python high_level_benchmark.py

# To get useful output on an individual benchmarking script, do this to get
# a list of the top 100 calls by execution time, as well as a PDF showing a tree of all the execution times.
run_profile.py bench_MCMC.py

# The available benchmarks are (though more can be added!)
# bench_load_TOAs.py: Load a large number of TOAs
# bench_chisq_grid.py: Run a 3x3 grid of fits over M2, SINI for J0740+6620, using the GLS fitter
# bench_chisq_grid_WLSFitter.py: Run a 3x3 grid of fits over M2, SINI for J0740+6620, using the WLS fitter
# bench_MCMC.py: Run an MCMC fit of NGC6440E

# And example run of high_level_benchmark.py is below:

 % python high_level_benchmark.py 
python -m cProfile -o bench_load_TOAs_prof_summary bench_load_TOAs.py
python -m cProfile -o bench_chisq_grid_prof_summary bench_chisq_grid.py
python -m cProfile -o bench_chisq_grid_WLSFitter_prof_summary bench_chisq_grid_WLSFitter.py
python -m cProfile -o bench_MCMC_prof_summary bench_MCMC.py

Processor running this script: Intel(R) Core(TM) i7-6700K CPU @ 4.00GHz
Python version: 3.9.7
SciPy version: 1.7.1, AstroPy version: 4.3.1, NumPy version: 1.21.2
PINT version: 0.8.4+166.g0d23b53c

*******************************************************************
OUTPUT FOR BENCH_LOAD_TOAS.PY:
Total Time: 15.973 s
               Function Time(s)
   Construct TOA Object   0.030
  Construct TOAs Object   2.766
  toa.py:1248(__init__)   5.381
Apply Clock Corrections   5.350
           Compute TDBs   2.006
        Compute Posvels   1.083

*******************************************************************
OUTPUT FOR BENCH_CHISQ_GRID.PY:
Total Time: 181.281 s
        Function Time(s)
Get Designmatrix 123.870
   Update Resids  21.085
      Cho Factor   0.011
       Cho Solve   0.018
 Select TOA Mask  10.802

*******************************************************************
OUTPUT FOR BENCH_CHISQ_GRID_WLSFITTER.PY:
Total Time: 176.437 s
        Function Time(s)
Get Designmatrix 121.546
   Update Resids  21.527
      Cho Factor   0.004
       Cho Solve   0.005
             svd   0.145
 Select TOA Mask   8.598

*******************************************************************
OUTPUT FOR BENCH_MCMC.PY:
Total Time: 12.974 s



## T06 — `src/pint/data/examples/README.md`

- Repository: https://github.com/nanograv/PINT
- Pinned commit: `5ffea75593bc025968474ce542990288f88e95bc`
- Git blob SHA: `1e4b34b78f80b1b7e1a712eb7df0d2784a2d6179`
- Exact blob bytes: 1154 UTF-8 characters (GitHub blob content)

### Verbatim content

# Data file for running PINT examples
These files are not needed at runtime (unlike the files in `datafiles/`) but are useful for testing and documenting code.

* [`B1855+09_NANOGrav_9yv1.gls.par`](B1855+09_NANOGrav_9yv1.gls.par) / [`B1855+09_NANOGrav_9yv1.tim`](B1855+09_NANOGrav_9yv1.tim): [NANOGrav collaboration et al., ApJ, 813, 65](https://ui.adsabs.harvard.edu/abs/2015ApJ...813...65N/abstract)
* [`B1855+09_NANOGrav_dfg+12_TAI.par`](B1855+09_NANOGrav_dfg+12_TAI.par) / [`B1855+09_NANOGrav_dfg+12.tim`](B1855+09_NANOGrav_dfg+12.tim)
* [`J0613-sim.par`](J0613-sim.par) / [`J0613-sim.tim`](J0613-sim.tim)
* [`J1614-2230_NANOGrav_12yv3.wb.gls.par`](J1614-2230_NANOGrav_12yv3.wb.gls.par) / [`J1614-2230_NANOGrav_12yv3.wb.tim`](J1614-2230_NANOGrav_12yv3.wb.tim): [Alam et al. 2021, ApJS, 252, 5](https://ui.adsabs.harvard.edu/abs/2021ApJS..252....5A/abstract)
* [`NGC6440E.par`](NGC6440E.par) / [`NGC6440E.tim`](NGC6440E.tim): [Freire et al. 2008, ApJ, 675, 670](https://ui.adsabs.harvard.edu/abs/2008ApJ...675..670F/abstract)
* [`PSRJ0030+0451_psrcat.par`](PSRJ0030+0451_psrcat.par)
* [`waves.par`](waves.par) / [`waves_withpn.tim`](waves_withpn.tim)



## T06 — `src/pint/data/runtime/README.md`

- Repository: https://github.com/nanograv/PINT
- Pinned commit: `5ffea75593bc025968474ce542990288f88e95bc`
- Git blob SHA: `d038b42253b27ca3b1ed590b65c5adf9752a977b`
- Exact blob bytes: 411 UTF-8 characters (GitHub blob content)

### Verbatim content

Observatories
=============

The observatory data are stored in `observatories.json`.  See https://nanograv-pint.readthedocs.io/en/latest/explanation.html#observatories for details and usage.

Clock correction files
======================

The clock correction files are no longer stored within `PINT` but are accessed as needed via the [IPTA Clock Repository](https://ipta.github.io/pulsar-clock-corrections/).


## T04 root README symlink target record

The Git tree entry `README.md` has blob SHA `fd42db32e33ea57cd0a63584ff02ef992ed560f3`; fetching that blob returns the 13-byte symlink target `doc/README.md`. The previously captured full README text under T04 is the dereferenced target content, whose separate path is `doc/README.md` and blob SHA `e2763bb95d08a7300ed3dc4ffbdf62e9a1a15f99`. Both filesystem entry and dereferenced target are recorded distinctly in the inventory.
