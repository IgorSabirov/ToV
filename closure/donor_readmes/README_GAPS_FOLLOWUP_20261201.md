# Donor README gaps — follow-up audit

Date: 2026-12-01  
Scope: follow-up investigation of the exceptions recorded in `closure/donor_readmes/01_SPATIAL_S.md`, `04_QUANTUM_GEOMETRY.md`, `05_MATTER.md`, and `06_ADDITIONAL.md`. This file records repository identity, README availability, provenance, and explicit limits. It does not replace the original README collections.

## Status summary

| Block / ID | Original entry | Follow-up result | README status |
|---|---|---|---|
| QG05 | Piecewise-flat QG, Zenodo 10.5281/zenodo.23547326 | Exact upstream archive and embedded GitHub library provenance identified; not a GitHub repository README source | Not applicable |
| S05 | samuel-gythia/lattice-qed-schwinger-model | Repository returns 404; GitHub name search has zero results; no Wayback CDX snapshot for exact URL; no public successor identified | Unresolved / unavailable |
| S10 | sethkasante/Area-Regge-Calculus | Same project as the article's former owner path Seth-Kurankyi/Area-Regge-Calculus; README and license absent | No README |
| QG02 | ThiagoLMGuedes/Canonical_LQG | Repository and sole Mathematica notebook identified; no README and no license | No README |
| A04 | tryggth/causal-triangulations | Code located in tryggth/CDT (A05); A04 is a stale/misdirected repository entry | No separate repository README |
| M04 | dgenkina/Thesis | Repository exists; no README file in root | No README |
| M03 | dgenkina/Synthetic-Dimensions | README.md exists but contains only the word “Raman” | README present, content inadequate |

---

## QG05 — piecewise-flat quantum geometry

The Zenodo record is a versioned software archive, not an unnamed archive.

- Software DOI: [10.5281/zenodo.23547326](https://doi.org/10.5281/zenodo.23547326), v1.0.0, dated 2026-10-21.
- Concept DOI: [10.5281/zenodo.23547325](https://doi.org/10.5281/zenodo.23547325).
- Title: *Algorithms and code for the generation of the dataset described in the paper “Minkowski metric signature as a statistical prediction of piecewise-flat quantum gravity”*.
- Authors: Mihailo Djordjevic, Igor Prlina, Marko Vojinovic, Institute of Physics Belgrade.
- Type and languages: software / computational notebook; C++ and Mathematica; status Active.
- License: GPL-3.0-or-later; RapidXML retains its own license.
- Archive: `triangulations-algorithms.zip`, 1,087,128 bytes; MD5 `5e93a6d6a1fde534b64742f222805440`; SHA-256 `53b693a2125ab3fedbc0047ea8188859ea7db7588f1adee7498ff4ee19faebb2`.
- Associated paper: [arXiv:2610.31776](https://arxiv.org/abs/2610.31776), 2026-10-22.

The paper lists four separate Zenodo records:
1. Code: [10.5281/zenodo.23547326](https://doi.org/10.5281/zenodo.23547326)
2. Disconnected: [10.5281/zenodo.23547867](https://doi.org/10.5281/zenodo.23547867)
3. 4-ball: [10.5281/zenodo.23548107](https://doi.org/10.5281/zenodo.23548107)
4. 4-sphere: [10.5281/zenodo.23548297](https://doi.org/10.5281/zenodo.23548297)

The paper reports, but this follow-up did not independently recalculate, approximately 85% Minkowski signature on a spacelike region for the selected UV cutoff, and 72–81% split signature when both signs of length are allowed. The authors state weak dependence on topology. This is kinematics of quantum Regge calculus without dynamics; it must not be described as a dynamical result.

### Archive provenance and local corpus comparison

The SHA-256 of the ZIP matches `UPSTREAM.json` in the pinned vm-lab snapshot `9f57d11`. All 95 files under `algorithms/cpp` match their recorded SHA-256 values. No mismatches were found. The snapshot does not include the `.git` directory.

Inside the ZIP, `algorithms/cpp/triangulator/.git/config` identifies public upstream [vvmarko/triangulator](https://github.com/vvmarko/triangulator), GPL-3.0. Its archived HEAD is `4503656382a96fc2e755e07a80538b83e2705cf3` (2026-06-21, “Further code cleanup…”), present on GitHub and reported as the tip of `main` at the time of inspection. The library README names the Science Fund of the Republic of Serbia grant 7745968, “Quantum Gravity from Higher Gauge Theory” (QGHG-2021); rights holder: Institute of Physics Belgrade. The development team is listed in `Development-team.txt`.

Distinguish the sources:
- The public GitHub repository is a simplicial-complex library and GUI.
- The generators `ball-generator`, `sphere-generator`, `simplex-generator`, the `symmetric_matrix_signature` library, and four notebooks `Task1`–`Task4` are supplied in the Zenodo archive.
- The paper does not name the GitHub library as its code source.

According to the archive's `README.txt` (not rerun here): Task1 is a slow CSV generator; Task2 computes signature statistics from CSV; Task3 computes another set of statistics; Task4 averages Task2 text outputs and produces plots and LaTeX tables. C++ generators produce many CSV files and require hundreds of gigabytes. Build instructions state CMake and three executables.

**Reproduction boundary:** Wolfram and SBCL were not run in this audit. No numerical claim from the paper is independently reproduced here.

---

## S05 — Schwinger lattice QED donor

- Listed URL: `https://github.com/samuel-gythia/lattice-qed-schwinger-model` returns GitHub API 404.
- GitHub repository search for the exact name returned `total_count = 0`.
- Wayback CDX query for the exact URL returned an empty list.
- The account `samuel-gythia` exists (GitHub ID 205805201; display name Soumyadwip Maity; created 2025-04-01; updated 2026-11-19) and had one public repository at inspection.
- That public repository is [samuel-gythia/orekit-nrlmsis21](https://github.com/samuel-gythia/orekit-nrlmsis21), created 2026-11-17, a JNI wrapper for NRLMSIS 2.1 for Orekit; it is unrelated to lattice QED.
- Public account events in the inspected window showed only a push to that repository; no Rename, Fork, or DeleteEvent was present.

The dead repository URL was found in `closure/donor_readmes/01_SPATIAL_S.md`, not in `closure/SPACE_DONOR_REPOSITORIES.md`, although the README corpus header names that registry as its inventory source. Do not substitute [ihip/Schwinger](https://github.com/ihip/Schwinger) or [adithyarao3103/Schwinger-Model](https://github.com/adithyarao3103/Schwinger-Model): these are different projects. A private repository owned by the same user cannot be excluded; no public evidence for one was found.

**Disposition:** retain the historical S05 entry as unresolved provenance; do not silently replace it with a different Schwinger-model implementation.

---

## S10 — Area Regge Calculus

The article and repository are the same work. The repository named in the article as `Seth-Kurankyi/Area-Regge-Calculus` is the same GitHub repository ID 122863391 now shown as [sethkasante/Area-Regge-Calculus](https://github.com/sethkasante/Area-Regge-Calculus). The owner was renamed; this is not a replacement project.

- Article: Seth K. Asante, Bianca Dittrich, Hal M. Haggard, *The Degrees of Freedom of Area Regge Calculus: Dynamics, Non-metricity, and Broken Diffeomorphisms*, [arXiv:1802.09551](https://arxiv.org/abs/1802.09551), published in *Classical and Quantum Gravity* 35 (2018) 135009, [DOI 10.1088/1361-6382/aac588](https://doi.org/10.1088/1361-6382/aac588).
- Repository ID: 122863391; owner ID 36822604; display name `sethKA`.
- Created 2018-02-25; two commits; tip `9be6e1dbeb` by Seth Asante on 2018-02-26, message “area Regge codes”.
- Branch: `master`.
- README absent; license absent.

The article explicitly names the open ARC code at the former owner URL and assigns Hessians and other explicit calculations to it. Four Mathematica notebooks correspond to parts of the article:

| Notebook | Size / Mathematica | Contents described in notebook | Article relation |
|---|---|---|---|
| `DerivativesGramMatrix.nb` | 6.2 MB / 11.1 | First derivatives, Hessian, dihedral angles, 5–1, 4–2 and 3–3 configurations, equations of motion for lambda, null space of volume variables | Appendix B and linearized Hessians in §III |
| `LengthfromAreaAngles.nb` | 42 MB / 11.0 | Heron relation, dihedral angle as a function of areas, tetrahedron edge lengths from areas and adjacent angles, then `dl/dφ` and `dl/dA` | Appendix C |
| `PachnerMoves.nb` | 1.5 MB / 11.0 | Notebook comments state linearized action invariance under 5–1 and non-invariance under 4–2; vertex and Regge null modes; boundary non-geometricity | §IV |
| `NonGeometricBackground42S20182401.nb` | 413 KB / 11.0 | Two-simplex boundary 02345 and 12345; unit lengths except `l01 = sqrt(5/2)`; area shifts `A_t -> A_t + κ n_t`; 4–2 move and two-simplex Hessian | Non-geometricity in §III.2 and §VI |

The notebook-to-paper mapping is based on cell comments and the article's own code references. The numerical tables and nine figures in the article were not regenerated. None of the notebooks was rerun in Wolfram.

---

## QG02 — Canonical LQG notebook

Repository: [ThiagoLMGuedes/Canonical_LQG](https://github.com/ThiagoLMGuedes/Canonical_LQG), ID 834165511, owner ID 176691805. Created 2024-07-26. One commit `03f789295d92e60ae18bf1745aafd6239a7cbf83`, dated 2024-12-28 09:18 UTC, “Add files via upload”. The sole file is `GC_canonicalLQG.nb`, 892,173 bytes, blob `a664f3cf279e`. No README and no license were found. The same commit is recorded in `closure/SPACE_DONOR_REPOSITORIES.md`.

Associated article: T. L. M. Guedes, G. A. Mena Marugán, F. Vidotto, M. Müller, *Computing the graph-changing dynamics of loop quantum gravity*, [arXiv:2412.20257](https://arxiv.org/abs/2412.20257). Version 1 was dated 2024-12-28, the same day as the repository commit; versions 2 and 3 were dated 2025-07-25 and 2025-11-26. The v3 HTML does not link to this repository.

The notebook is Mathematica 13.1; cell timestamps range from 2023-10-04 to 2024-12-28 09:09 UTC. It has 50 input cells and 26 output cells, no plots. Sections include:
- basic functions, scalar product, 9j symbol;
- volume of a 5-valent node, `W5Full`;
- Hamiltonian on 4-valent nodes and normalization;
- volume observable `VolOb2` on linear combinations of ghost functions;
- graph-preserving operator `NONConst4` at already occupied loop positions;
- search for 4-valent eigenstates;
- “More results”: `ss0`, `DENormalizer`, states `ssN`, `ssNcomp`, `ssNcompN` after constraint applications;
- Hamiltonian with re-embedding;
- 3-valent case `W34`.

The notebook contains symbolic definitions corresponding to parts of the article, but it does not contain the article's reported numerical volume expectation curves for two 4-valent networks at `j1=j2=j3=j4=1/2`, intertwiners `i=0` or `i=1`; nor the graph-changing expansion through third order in lapse `N` and graph-preserving expansion through fourth order. The article's curves decrease for `|N| ≲ 1/2`, but no saved `Plot` objects are present. Four saved `SixJSymbol::tri ... is not triangular` messages include the call `W5Full[1/2,1/2,1,1,1/2]`. These are saved evaluation messages, not the article's result tables.

**Disposition:** symbolic definitions are present and sectionally correspond to the article; numerical v3 curves cannot be reproduced from this notebook as stored. It dates to v1 and was not rerun.

---

## A04 — causal triangulations address

The URL [tryggth/causal-triangulations](https://github.com/tryggth/causal-triangulations) returns 404. The code is located in [tryggth/CDT](https://github.com/tryggth/CDT), which is already A05 (repository ID 13588716, owner `tryggth`, created 2013-10-15, last push 2019-01-22; no license found).

The `3p1` directory is the full 3+1 CDT Monte Carlo program. `3p1_fixed` contains only `simplex.lisp` after an incomplete rollback and cannot run independently.

### 3p1 program

- Language/runtime: SBCL.
- Initial submission by Rajesh Kommu on 2011-11-22; update by Adam Getchell on 2012-06-12.
- Loader `3p1/cdt3p1.lisp` loads `utilities.lisp`, `globals.lisp`, `simplex.lisp`, `moves.lisp`, `initialization.lisp`, and `montecarlo.lisp`.
- Spatial topology is fixed to `S3`.
- Open boundaries are not implemented; for `BCTYPE = "OPEN"` the function reports `open boundary conditions not yet implemented`.
- Initial slice has five vertices; boundary of a 4-simplex; `N0-PER-SLICE = 5`; per slice, five 4-simplices of types (1,4) and (4,1), and ten each of types (2,3) and (3,2).
- Moves include (2,8), (4,6), two variants each of (2,4), (3,3), (4,2), plus (6,4) and (8,2).
- Action coefficients are set by `set-kappa0-delta-kappa4`: `c0 = -(κ0 + 6δ)`, `c41 = κ4 + 2δ`, `c32 = κ4 + δ`; action is `c0 n0 + c41 n41 + c32 n32`.
- Target volume is the number of 4-simplices `N4`; damping is `EPS * |N4 - N-INIT|`, default `EPS = 0.02`.

The documented run script expects Sun Grid Engine modules:
`module load gcc sbcl`, then an example script named `S3-PERIODIC-T064-V131072-3.6-0.2-0.6-0.02.lisp`. That exact script is not present in the tree. The intended script must set parameters, call `initialize-T-slices-with-V-volume`, and then one of `generate-data`, `generate-data-v2`, `generate-data-v3`, or `generate-movie-data`. There is no ready-to-run 3+1 script in the repository.

`3p1/generate-s3sxdata.lisp` parses existing `4sx3p1002` output; it is not the Monte Carlo simulation. Its relative loader paths do not resolve from the `3p1/` directory as written. Nearby C++ files `ssh3p1SI`, `sssDiffusion3p1SI`, and `stsDiffusion3p1SI` calculate spectral dimension; they are not Monte Carlo.

### Fixed triangulation variants

`3p1_fixed` has only `simplex.lisp`; the remaining files were moved to `3p1_fixed_simplices` in 2013 and not restored. The runnable `3p1_fixed_simplices` uses the `cdt3p1.lisp` loader. It has `N0-PER-SLICE = 25`, 90 spacelike edges, 65 simplices each of types (1,4) and (4,1), and 16 each of types (2,3) and (3,2) per slice. Fourteen move checks prevent moves involving a 4-simplex in `*FIXED-4SXID*`. Open boundaries remain unimplemented. This is not the same as the Kamenšćek–Miller fixed boundaries in `2p1-fixed-boundaries`; that is a different dimension and meaning of “fixed”.

For ToV, this donor contributes candidate implementations of update moves and simulation scheduling for comparison. Its `κ0`, `δ`, and `κ4` are not the Q01 edge-energy `κ` and not the Q10 `κ=1`.

**Reproduction boundary:** SBCL was not run in this audit. No output of the 3+1 simulation was independently reproduced.

---

## M03 — Synthetic Dimensions README quality

Repository: [dgenkina/Synthetic-Dimensions](https://github.com/dgenkina/Synthetic-Dimensions), branch `master`. A `README.md` exists, but its entire content is the single word:

```text
Raman
```

This is a retrieved README, but it is not a usable technical overview. Keep the distinction between “README retrieved” and “README informative”.

---

## Source limitations and handling rules

- This follow-up records findings supplied in the 2026-12-01 donor gap investigation. It does not claim that Mathematica/Wolfram or SBCL calculations were rerun.
- A 404 is an access/repository-resolution observation at the time of inspection, not proof of permanent deletion.
- Do not silently substitute unrelated Schwinger-model repositories for S05.
- Do not treat QG05's Zenodo archive as a GitHub repository or fabricate a GitHub README.
- Do not treat an absent README as evidence that the underlying source code is absent.
- Do not infer a reproduced article result from notebook contents that were only inspected, not executed.
- Preserve the original donor IDs and record any corrected repository mapping as provenance, not as a silent replacement.
