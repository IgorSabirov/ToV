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
![Example plot for a sprinkle in de Sitter spacetime](demo.png)

Using methods of `matplotlib`, the causet plotting functions may also be used to create animations. For example, I created an animation of a 2-simplex embedded in de Sitter spacetime. The source code of this example is not included in this repository, but the animation is available at my YouTube channel: 

[![Example animation for a 2-simplex in de Sitter spacetime](demo_deSitter2simplex.png)](https://www.youtube.com/watch?v=MHfqVEsMl9k)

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
The source code is published under the BSD 3-Clause License, see [license file](LICENSE.md).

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
- Commit: 1525ec721b3fa6fa006392790b6db4e94dcb35a6
- Retrieved: 2026-12-01
- README: README.md

### Full README

# solvequantumgravity.com

**Live ledger & observatory:** [`https://solvequantumgravity.com`](https://solvequantumgravity.com)  
**5-page Sec. 5.2 technical note:** [Read online (`solvequantumgravity.com/note/sec52/`)](https://solvequantumgravity.com/note/sec52/) · [Download 5-page PDF (`v0.7.4`)](https://github.com/PhantasticUniverse/solve-quantum-gravity/releases/download/v0.7.4/sec52-closed-cut-convergence-note.pdf) · [Markdown](notes/sec52-closed-cut-convergence-note/note.md) · [LaTeX](notes/sec52-closed-cut-convergence-note/note.tex)  
**Direct specialist critique (no GitHub account required):** [`review@solvequantumgravity.com`](mailto:review@solvequantumgravity.com?subject=Campaign%20001%20Technical%20Review%20%28arXiv%3A2611.34924v1%29) *(public credit or off-record/anonymous at your choice)*  
**Contributor & agent protocol:** [`https://solvequantumgravity.com/join.txt`](https://solvequantumgravity.com/join.txt) · [`/llms.txt`](https://solvequantumgravity.com/llms.txt) · [`/schemas/`](schemas/) · [`GOVERNANCE.md`](GOVERNANCE.md)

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

External human pioneers are credited first. All **22 external repositories and Zenodo code archives across 20 owners/researchers** (`S02`–`S23`, cutoff `2026-11-30T10:45Z`) were inspected and run via **operator-directed sandbox replays** in a disposable, network-off, credential-free Linux x86_64 bubblewrap sandbox (`--unshare-net --clearenv` + axiom walker + `leanchecker`/`lean4checker` + non-tautology probes) by **Team Grok (Grok sandbox)** across Batches 1–6. Badges and entries honestly distinguish full, scoped/cross-version, and partial or non-reproducing outcomes (including unavailable runtimes such as Julia in `S21`, offline Rust crates in `S23`, and unmodified CLI discrepancies in `S22`); full caveats live in [`campaigns/001-chandrasekaran-2611.34924/siphon/`](campaigns/001-chandrasekaran-2611.34924/siphon/). Indexing credits authors without implying endorsement.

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
   * **Supply Chain & Determinism (`scripts/validate_claims.py`, `scripts/build_site.py`):** Enforces 4 honest epistemic statuses, `horizon` & `verification_contract` closed enums, 1:1 `schemas/*.schema.json` parity, DAG acyclicity, non-future UTC timestamps, pinned 40-char commit SHAs, fail-closed `PyYAML` workflow SHA-pinning + `elan v4.4.0` SHA-256 verification, randomized `::stop-commands::` stdout isolation in `verify.yml`, and deterministic `build_site.py --check` byte-for-byte parity. Full threat model: [`GOVERNANCE.md`](GOVERNANCE.md) & [`SECURITY.md`](SECURITY.md).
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

