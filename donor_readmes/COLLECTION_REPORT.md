# Donor README corpus — collection report

Collection date: 2026-12-01
Source register: user-provided computational donor register (54 rows across seven blocks).
Branch: donor-readme-corpus-20261201

## Artifacts

- 01_SPATIAL_S.md
- 02_GRAVITY_G.md
- 03_TIME_T.md
- 04_QUANTUM_GEOMETRY.md
- 05_MATTER.md
- 06_ADDITIONAL.md
- 07_INTERNAL_TOV.md
- MANIFEST.csv
- 09_PHYSICAL_DONOR_ANALYSIS.md
- PHYSICAL_DONOR_SOURCES.csv

## Collection status

This is an initial source-capture pass, not a completed exhaustive recursive README crawl.

- The manifest preserves all 54 source-register entries, including repeated projects appearing in multiple blocks.
- Captured README texts are reproduced as returned by upstream raw GitHub files; collection metadata is outside the source text.
- Root README discovery was performed for GitHub repositories. Nested README files were not exhaustively enumerated in every repository, including the S-block repositories.
- Where a repository root contains multiple README-prefixed files, all five MILC root variants (README.md, README, README_CMAKE.md, README_RELEASE_NOTES, README_UNPACK) are now captured in full in 01_SPATIAL_S.md. Grid variants remain partial in block A; the manifest records this.
- README_NOT_IN_ROOT_LISTING means no README-prefixed file appeared in the root directory listing; it does not mean no README exists anywhere in the repository.
- REPOSITORY_404 means the supplied URL could not be resolved by GitHub at collection time; it does not establish that the project is nonexistent or that no alternate repository exists.
- Zenodo archive QG05 remains ARCHIVE_README_PENDING; the archive documentation has not been independently extracted here.
- Internal project folders I01-I05 have no README in their immediate directory listings. I06 has a pinned README, reproduced in full.
- G07 is a project directory with no README in its immediate listing; the root vm-lab README is captured under T09.

## Version and integrity policy

- Branch/ref, commit SHA, source path, and Git blob SHA are recorded where retrieved.
- Git blob SHA is not represented as SHA-256 of the downloaded text.
- A separate byte-level SHA-256 pass has not yet been performed. Do not treat blank SHA-256 fields or Git blob SHAs as SHA-256.
- Retrieval date is 2026-12-01.

## Required next steps before textual analysis

1. Recursively enumerate every README-prefixed file in each repository tree at the recorded commit.
2. Continue recursive tree-based enumeration for all nine resolvable S repositories. One nested MILC README was found by code search and captured; search results alone are not a complete tree inventory.
3. Resolve 404 repository entries or preserve them as unresolved with evidence.
4. Retrieve and inspect the QG05 Zenodo archive README/documentation.
5. Calculate byte-level SHA-256 for each captured source text and update the manifest.
6. Reconcile all 54 IDs and repeated-project instances against the seven collections.

The README corpus itself is not a corpus-wide semantic/physical review. A targeted review of selected external sources was added separately in 09_PHYSICAL_DONOR_ANALYSIS.md. This supplement does not declare the full donor corpus semantically closed and does not replace the independent source-inventory and integrity steps.


## Block G — recursive README capture (2026-12-01)

The G block was separately enumerated using recursive Git trees at pinned commits. The capture contains **33 README-prefixed files** across 10 repositories: G01 (5), G02 (9), G03 (1), G04 (1), G05 (4), G06 (1), G08 (1), G09 (1), G10 (9), and G11 (1). G07 (the `analysis/CCC_TL_REVIEW_20261112` project directory in vm-lab) has no README in that directory at the pinned commit; unrelated repository README files were not misattributed to G07.

This completes recursive README discovery and text capture for the G block's recorded GitHub repositories. The capture does not claim that every README is semantically relevant to the matter-backreaction question: upstream dependency and bundled-library README files are retained verbatim to preserve the requested source corpus. Git blob SHAs identify upstream Git objects; they are not byte-level SHA-256 checksums. Independent SHA-256 verification remains a separate integrity task.


## Spatial block follow-up — 2026-12-01

- Revalidated repository availability for all ten S entries: nine public repositories resolve; the supplied S05 repository URL returns HTTP 404. This is a URL-resolution result, not proof that no alternate source exists.
- Captured all five MILC root README variants and one nested file, `smooth_inst/README.smooth_inst.04oct01`, with upstream Git blob SHA recorded in the manifest.
- Checked GitHub code-search results for README references in the nine resolvable S repositories. This identified the MILC nested README above. Code search is not a recursive Git tree listing and cannot certify that no additional README files exist.
- S10 (Area-Regge-Calculus) resolves as a repository, but no root README was retrievable under the tested names. Recursive inventory remains unverified.
- The SHA-256 column remains unverified: Git blob SHA-1 values are not SHA-256 checksums. No SHA-256 values have been fabricated.

### S-block completion decision

**NOT COMPLETE — source-tree enumeration and byte-level SHA-256 remain open.** The current capture is saved and traceable, but it must not be represented as an exhaustive recursive README corpus.


## G-block inventory closure — scope and completeness

- Recursive Git tree responses for all 10 external G donor repositories were complete (`truncated=false`). The 33 README-prefixed files in those trees are all represented in `02_GRAVITY_G.md` and `G_README_INVENTORY.csv`.
- Per-repository counts: G01=5, G02=9, G03=1, G04=1, G05=4, G06=1, G08=1, G09=1, G10=9, G11=1. Total=33.
- G07 is scoped to `vm-lab/analysis/CCC_TL_REVIEW_20261112` at commit `9f57d11a156bdccf9baeebb288989b3c75938ae1`. Its exact directory listing contains five files: `ALGEBRA_CHECK.json`, `NEIGHBOR_REVIEW.txt`, `REPORT.md`, `SOURCES.json`, and `verify_algebra.py`. No README-prefixed file exists in that target directory. The five-file inventory is in `G07_SCOPE_INVENTORY.csv`. The 85 README files elsewhere in the vm-lab repository are outside this G07 source-register scope and are not incorrectly attributed to it.
- The 33 README texts are captured verbatim in `02_GRAVITY_G.md`; `G_README_INVENTORY.csv` records each exact source path, pinned commit, Git blob SHA, upstream byte size, and capture status.
- Completeness claim is limited to README-prefixed files in the exact pinned Git trees and the exact G07 project directory listing. This does not claim that every non-README source/code/data file in all donor repositories has been inventoried.
- Byte-level SHA-256 verification of the locally captured text remains pending. Git blob SHA and upstream size are recorded separately and must not be mislabeled as SHA-256.


## Time block T — recursive README inventory closure (2026-12-01)

- Exact inventory: `T_README_INVENTORY.csv` (98 rows: 96 README file entries plus two explicit no-README donor-scope records).
- Source text: `03_TIME_T.md`. The T09 vm-lab collection contains 85 README-prefixed paths from the complete recursive tree at commit `9f57d11a156bdccf9baeebb288989b3c75938ae1`; 62 unique Git blobs are captured once, with every path-to-blob association listed in the text and inventory. Identical blobs are deduplicated without losing path records.
- External donors T01–T06: 11 README-prefixed files across six repositories are inventoried. This includes nested `doc/README.md`, the Null-cone `reviews/README.md`, and all three additional PINT README files. T04's root `README.md` is a 13-byte symlink to `doc/README.md`; both the symlink blob and target content are recorded distinctly.
- T07 (`vm-lab/analysis/CCC_TL_REVIEW_20261112`, pinned commit `9f57d11a156bdccf9baeebb288989b3c75938ae1`) has no README-prefixed file in its exact donor directory. This is a scoped negative finding, not a claim about the rest of vm-lab.
- T08 (`ToV/experiments/EXP-r151-ring-readout`, commit `57d808d1d867847ce7782e756dcbb7d3271ab0d6`) has no README-prefixed file in its exact donor directory. Repository-root and other ToV README files are not misattributed to this experiment folder.
- All nine recursive Git tree responses used for the donor scopes returned `truncated=false`. The vm-lab full tree contained 17,702 entries; its README paths were enumerated exhaustively. The T07 and T09 refs resolve to the same commit, so their tree contents are consistent.
- All captured files have upstream Git blob SHA, path, pinned commit and reported byte size in the inventory. Git blob SHA is not SHA-256. A separate byte-level SHA-256 verification pass remains open.

### T-block completion decision

**RECURSIVE INVENTORY COMPLETE; BYTE-LEVEL INTEGRITY CHECK PENDING.** At the time of this T-block status snapshot, the README-path inventory and verbatim text capture were complete for the nine registered T donor scopes. Semantic/physical analysis was outside that inventory pass; it was subsequently undertaken in a separate targeted supplement. The separate SHA-256 integrity pass and final path/content reconciliation remain open.

## Quantum-geometry block QG — recursive inventory follow-up (2026-12-01)

- Source scope: the seven QG entries QG01–QG07 in the user-provided 54-entry donor register.
- The QG collection includes the registered root README captures and explicit status records, plus three nested README files added in this update: QG06 `hilbert6/hilbert6/web/README.md`; QG07 `satfra/DiFfRG/containers/ci/README.md` and `containers/release/README.md`.
- QG02 (`ThiagoLMGuedes/Canonical_LQG`) inspected repository listing contains only `GC_canonicalLQG.nb`; no root README was listed. This is a root-listing result, not a recursive no-README conclusion.
- QG05 (Zenodo record `10.5281/zenodo.23547326`) remains `ARCHIVE_README_PENDING`: record/archive documentation could not be retrieved in this pass. It is not marked absent.
- GitHub code search is discovery evidence, not a complete recursive Git-tree enumeration. Therefore QG recursive inventory was **NOT COMPLETE at this report snapshot**; additional nested README files may have remained undiscovered. The later physical supplement is a separate selected-source review and does not close this QG inventory gap.
- Git blob SHAs for the three newly captured files are recorded in `MANIFEST.csv`. Byte-level SHA-256 and final byte-for-byte reconciliation remain pending; Git blob SHA must not be mislabeled as SHA-256.

### QG completion requirements

1. Enumerate complete recursive Git trees at pinned commits for QG01, QG03, QG04, QG06 and QG07; inspect all README-prefixed paths and capture every one verbatim.
2. Recheck QG02 recursively and record its exact pinned commit/tree evidence.
3. Retrieve QG05 Zenodo record files and documentation; extract any README-like documentation without inventing a README.
4. Reconcile all QG IDs, paths, duplicates and statuses against `MANIFEST.csv`.
5. Calculate byte-level SHA-256 for each captured text and run final byte-for-byte reconciliation.

**QG status: ROOT CAPTURES PRESENT; THREE NESTED README FILES ADDED; RECURSIVE INVENTORY AND BYTE-LEVEL INTEGRITY OPEN.**

## Quantum-geometry block QG — recursive inventory follow-up (2026-12-01)

- Source scope: the seven QG entries QG01–QG07 in the user-provided 54-entry donor register.
- The QG collection includes the registered root README captures and explicit status records, plus three nested README files added in this update: QG06 `hilbert6/hilbert6/web/README.md`; QG07 `satfra/DiFfRG/containers/ci/README.md` and `containers/release/README.md`.
- QG02 (`ThiagoLMGuedes/Canonical_LQG`) inspected repository listing contains only `GC_canonicalLQG.nb`; no root README was listed. This is a root-listing result, not a recursive no-README conclusion.
- QG05 (Zenodo record `10.5281/zenodo.23547326`) remains `ARCHIVE_README_PENDING`: record/archive documentation could not be retrieved in this pass. It is not marked absent.
- GitHub code search is discovery evidence, not a complete recursive Git-tree enumeration. Therefore QG recursive inventory was **NOT COMPLETE at this report snapshot**; additional nested README files may have remained undiscovered. The later physical supplement is a separate selected-source review and does not close this QG inventory gap.
- Git blob SHAs for the three newly captured files are recorded in `MANIFEST.csv`. Byte-level SHA-256 and final byte-for-byte reconciliation remain pending; Git blob SHA must not be mislabeled as SHA-256.

### QG completion requirements

1. Enumerate complete recursive Git trees at pinned commits for QG01, QG03, QG04, QG06 and QG07; inspect all README-prefixed paths and capture every one verbatim.
2. Recheck QG02 recursively and record its exact pinned commit/tree evidence.
3. Retrieve QG05 Zenodo record files and documentation; extract any README-like documentation without inventing a README.
4. Reconcile all QG IDs, paths, duplicates and statuses against `MANIFEST.csv`.
5. Calculate byte-level SHA-256 for each captured text and run final byte-for-byte reconciliation.

**QG status: ROOT CAPTURES PRESENT; THREE NESTED README FILES ADDED; RECURSIVE INVENTORY AND BYTE-LEVEL INTEGRITY OPEN.**

## Quantum-geometry block QG — recursive inventory results (2026-12-01)

### Complete GitHub tree enumeration

The recursive Git trees were fetched at pinned commits for all six GitHub repositories in the QG register. Every response returned `truncated=false`.

| Donor | Pinned commit | Tree entries | README-prefixed paths | Status |
|---|---|---:|---:|---|
| QG01 `qg-cpt-marseille/sl2cfoam-next` | `052e4346028870bd76f69a3034e6cae8defb8f7f` | 53 | 1 | Complete |
| QG02 `ThiagoLMGuedes/Canonical_LQG` | `03f789295d92e60ae18bf1745aafd6239a7cbf83` | 1 | 0 | Complete; sole file is `GC_canonicalLQG.nb` |
| QG03 `Quantum-Cosmos-Lab/Ising-spin-networks` | `05c4fc0574a185262bccca1e0489053bba96a724` | 121 | 1 | Complete |
| QG04 `Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks` | `0891baf7f30ce4137744132bc4fd20798b4ca46e` | 27 | 1 | Complete |
| QG06 `hilbert6/hilbert6` | `833d80ea0ab6792a5b1ee1b013310f45c1c27d1e` | 550 | 3 | Complete |
| QG07 `satfra/DiFfRG` | `c93b429393897f89f3411d66fc9e087f4beeff0a` | 1812 | 5 | Complete |

**GitHub subtotal: 11 README-prefixed files across six repositories.** All 11 paths are represented in this corpus, including the three newly added nested README files in this update. Repeated project identities across blocks are retained as separate register rows where applicable.

### QG05 — Zenodo piecewise-flat QG archive and ToV vendored copy

- Source record: `https://doi.org/10.5281/zenodo.23547326`; authors Mihailo Djordjevic, Igor Prlina, Marko Vojinovic; version 1.0.0; associated paper `https://arxiv.org/abs/2610.31776`.
- The ToV vm-lab pinned tree contains two local README files, both captured above: `third_party/piecewise_flat_qg/README.md` (vendored-source provenance) and `tools/piecewise_flat_qg/README.md` (adapter/build/use instructions). These are ToV-side README files, not represented as upstream-authored documentation.
- The pinned `UPSTREAM.json` records the official archive download as `https://zenodo.org/api/records/23547326/files/triangulations-algorithms.zip/content`, original ZIP SHA-256 `53b693a2125ab3fedbc0047ea8188859ea7db7588f1adee7498ff4ee19faebb2`, and the unpacked snapshot SHA-256 `38d0aeb4bcd5dc662363d5ebc8498f30df9a5d837111134e52d173f0c678f646`.
- That same pinned manifest explicitly records two upstream README-like files and their SHA-256: `cpp/README.txt` = `0f952d724a5ceb80fd9c36a3f8a6072d3bdaa3ad6b04a3a0df96aeb6aba7f2eb`; `cpp/symmetric_matrix_signature/README.md` = `d2fd81fdf9a48508482a9db5e4613060fe0e3bbaae01bf86236a16edaa8c66ac`; and `cpp/triangulator/README.md` = `42ea04bcd8ca88a3ad9bd038372853b49650cd1f0e7d47afbcbe7c1e640de067`.
- The Zenodo API/archive endpoint was not retrievable in this pass. The three upstream README payloads therefore remain **CONTENT_PENDING**; their existence and expected hashes are evidenced by the pinned `UPSTREAM.json`, but their bytes have not been independently fetched or checked here. Do not mark QG05 fully captured.

### Integrity status and remaining closure work

- Recursive GitHub tree discovery is complete for QG01–QG04, QG06 and QG07; exact source paths and commit pins are recorded.
- All GitHub README texts in those six trees are now captured verbatim in `04_QUANTUM_GEOMETRY.md`; their upstream Git blob SHAs are in `MANIFEST.csv`.
- QG05 has two ToV-side README texts captured; three README files inside the upstream Zenodo archive remain content-pending.
- Byte-level SHA-256 of every captured README text and final byte-for-byte reconciliation remain **OPEN**. Git blob SHA-1 is not a substitute for SHA-256.
- Therefore QG was **NOT YET CLOSED at this report snapshot**: the GitHub sub-inventory was complete, but QG05 upstream README payload retrieval and corpus-wide byte-level integrity were outstanding. Semantic/physical analysis of selected external donors was subsequently added separately; the outstanding QG payload and integrity work remains open.

### Next required actions

1. Retrieve the Zenodo ZIP through a working authorized endpoint or from the already pinned local archive; extract the three upstream README files exactly as archived.
2. Reconcile all 16 expected README records (11 GitHub + 2 ToV-side QG05 + 3 upstream QG05; clearly distinguish upstream from vendored documentation) and all duplicate blob/path associations.
3. Calculate SHA-256 over exact captured bytes, verify QG05 archive/file hashes against `UPSTREAM.json`, and record pass/fail for each item.
4. Close QG only after all payloads and checksums are reconciled. This was the scope boundary at the time of the QG inventory snapshot; the later targeted physical donor supplement does not alter that closure criterion.

**QG STATUS AT THIS REPORT ENTRY: GITHUB RECURSIVE INVENTORY COMPLETE (11/11); QG05 UPSTREAM CONTENT PENDING (3 README FILES); SHA-256 PASS STILL TO BE RUN.**

## QG byte-integrity register — 2026-12-01

- Added `QG_README_INVENTORY.csv` with 17 explicit rows: 11 recursively discovered GitHub README files (all captured), two ToV-side QG05 README files (captured), three upstream QG05 archive README files (content pending but expected SHA-256 recorded from pinned `UPSTREAM.json`), and the QG02 no-README result.
- SHA-256 values for the 13 captured README texts were computed over their UTF-8 contents and recorded separately from Git blob SHA-1. The source-tree upstream byte sizes are recorded where GitHub tree metadata provides them.
- QG02 recursive tree response was complete (`truncated=false`) and contained exactly one blob, `GC_canonicalLQG.nb`; no README-prefixed path exists in that pinned tree.
- QG06 recursive tree: 3/3 README paths captured. QG07 recursive tree: 5/5 README paths captured. QG01, QG03 and QG04: 1/1 each captured.
- QG05 archive: `UPSTREAM.json` records three README payloads and their expected SHA-256 values, but the archive bytes could not yet be unpacked in the available execution environment. They remain explicitly `CONTENT_PENDING_EXPECTED_SHA256`, not falsely marked captured or verified.

**Current QG inventory status:** GitHub README inventory and text capture complete; QG05 source-archive README payloads pending; captured-text SHA-256 register populated. Overall QG closure remains OPEN until QG05 payload extraction and independent hash reconciliation are complete.



Correction to the preceding QG status entry: the expected README count is 16, not 14. The later QG byte-integrity addendum supersedes the earlier blanket SHA-256-pending statement: SHA-256 is now calculated for all 13 captured README texts; only the three upstream QG05 archive README payloads remain unextracted and unverified.


## Additional block A — recursive README inventory (2026-12-01)

- A01 `odinvik/michel_flow_codes`: complete recursive tree at `af4fc60eb2d6c2f162785f3f73f76f2625cadfa3`, `truncated=false`; 1 README-prefixed path captured.
- A02 `davidwhogg/cosmography`: complete recursive tree at `bb41785d5f4d4fcfff061a59cfe19eeb6e889c6b`, `truncated=false`; 1 README-prefixed path captured.
- A03 `Skabber2000/strings-from-almost-nothing`: complete recursive tree at `a71bd690a128e725fd1e900ac54133bd5bc3b907`, `truncated=false`; 1 README-prefixed path captured.
- A04 `tryggth/causal-triangulations`: GitHub repository API returned HTTP 404. Preserved as unresolved; A05 is not treated as a substitute.
- A05 `tryggth/CDT`: complete recursive tree at `f6ecdfcc23c20b19473054089cbd68333a52d409`, `truncated=false`; 6 README-prefixed paths captured, including root, fixed-boundary, high-throughput, HL and sphere-generator README files.
- A06 `paboyle/Grid`: complete recursive tree at `3232b438f2cf729e515c185e2dbf29d7cc276bb7`, `truncated=false`; 10 README-prefixed paths captured, including both root variants and nested algorithm, HMC, dependency, Xcode, system and visualization readmes.

**A-block inventory result:** 19 README-prefixed files captured across five resolvable repositories (A01=1, A02=1, A03=1, A05=6, A06=10); A04 remains unresolved by the supplied URL. Exact paths, pinned commits and Git blob SHAs are recorded in `MANIFEST.csv`. The full texts are in `06_ADDITIONAL.md`.

This closes recursive README-path discovery and verbatim text capture for the five resolvable A repositories at the recorded commits. It does not establish semantic relevance of every nested README. Byte-level SHA-256 verification and byte-for-byte reconciliation remain pending. At the date of this A-block inventory (2026-12-01), semantic/physical interpretation was outside that inventory pass; a later, separate targeted donor analysis is recorded below. The inventory and integrity status itself is unchanged.


## Targeted physical donor analysis supplement — 2026-12-02

Added after a literature/code/data search focused on independent physical identification of area, transverse profile, material time and backreaction:

- `09_PHYSICAL_DONOR_ANALYSIS.md` — full analytical supplement: QCD flux-tube profiles (Baker 2025 and finite-temperature follow-up 2026), local stress tensor around static Q–anti-Q (Yanagihara et al. 2019), gradient-flow operator matching (de la Cruz, Eller & Moore 2024), PBHVlasov and GECo Einstein–Vlasov blocks, Weyl spectral area and the invspec prototype, QCD software backends, open/JLDG ensembles, and independent ray-tracing tools. It maps each donor to H1–H6 and records transfer boundaries.
- `PHYSICAL_DONOR_SOURCES.csv` — 23-record supplemental register: PD01–PD22 are donor/source entries and PD23 is an explicitly pending Castagnini bibliography record.

This is a **targeted** semantic/physical review of selected items, not a declaration that all 54 source-register rows or all vm-lab external links have been physically reviewed. It does not change the original README-capture manifest, recursive inventory statuses, or any outstanding byte-level SHA-256/reconciliation item.

Review discipline:
- Git blob SHAs and commit SHAs identify Git objects/revisions; they are not byte-level SHA-256 of downloaded files.
- Source code was inspected statically for selected projects. The supplement does not claim that PBHVlasov, GECo, QCD packages, or ray-tracing tools were built or executed in this PR.
- Published profile data and raw gauge configurations are distinguished: open gauge configurations still require a separately implemented measurement operator to obtain a flux-tube profile.
- QCD/Einstein–Vlasov results are methodological donors and controls, not evidence that the ADD port state already determines a physical metric, full (T_{mu
u}), or a dimensionful clock.
- No new ToV scientific run is registered by this documentary supplement.


## Second physical-review pass — 2026-12-02

The first physical supplement was checked against the detailed review of profile operators, H2/Sol, Q07 and gradient-flow matching. The following updates were committed:

- 09_PHYSICAL_DONOR_ANALYSIS.md now distinguishes \(A_{\rm geom}\), \(A_{\rm IPR}\), Baker's second moment \(w^2\), and \(\sigma_{\rm eff}\). It records why \(\sigma_{\rm eff}\) is an energy-per-length profile functional for the measured Maxwell-like component, not an area and not the full sum over eight colour components.
- The H2 minimum is stated conditionally: \(S_*=|\Phi|/\sqrt{2\varepsilon_v}\) exists as an interior minimum only for fixed nonzero \(\Phi\) and \(\varepsilon_v>0\). The current Sol calculation is explicitly classified as scalar-background evolution plus a passive colour/phase readout, not a colour-EMT backreaction closure.
- Q07's one-dimensional \(w\)-operator is separated from the two-dimensional Laplace–Beltrami spectral-area estimator. The \(g(a,c)\) Sol metric counterexample is separated from the ring Gram non-embedding result; the limitations of invspec are preserved.
- The five program examples are grouped into four physical backreaction classes. IsingCauset was checked at commit ebcca8bfd06ff61c11b8b84cc4abe9eb5a7dea17; it couples graph moves and spin flips through the combined action, but it does not provide a material worldline clock.
- PD03 (Suzuki/Yanagihara EMT matching) and PD04 (de la Cruz–Eller–Moore field-strength correlator matching) are distinguished by operator, matching coefficients and target observable. Flow time is not physical time.
- PD15 is no longer labelled METHOD_PUBLISHED as though ADerrors were a pinned method artifact: it is CODE_UNPINNED + DATASET_UNPINNED pending immutable package and DataLad identities.
- PD22 explicitly registers the MILC upstream code family. The pin is a public repository snapshot, not a claim that it is the exact author-side Baker revision. PD23 records the unresolved Castagnini citation as REFERENCE_PENDING.
- donor_readmes/tools/recompute_baker_profile.py and its synthetic test are added. The numerical kernel passed the two committed synthetic checks: analytic Gaussian profile moments and rejection of an incomplete grid. The actual EX_FULL-3d.dat was not available as readable raw bytes in this pass; the script does not guess its column layout and no Baker integral is claimed as executed.

The supplemental register now contains 22 donor/source entries plus one explicitly pending bibliographic record. The original 54-entry donor source register and README-inventory SHA-256/reconciliation tasks are unchanged. No new ToV scientific run is claimed.

## Baker EX_FULL ancillary follow-up — 2026-12-02

A later terminal inspection supplied the column header and data inventory for Baker et al. EX_FULL-3d.dat. The PD01 register and physical analysis were updated with the following user-reported metadata:

- raw file size 20,504 bytes; 204 lines including header; 203 numeric rows;
- four columns: x_l [fm], x_t [fm], E_x [GeV^2], ERR E_x [GeV^2];
- 7 longitudinal coordinates × 29 signed transverse points;
- SHA-256 9a9951ddfee7cfd921f8b51a628698d0fa63163377cd8587b031aae2ab0ed87f, later recomputed locally on the committed bytes.

The coordinate roles were corrected in the analysis: x_l is longitudinal, and x_t is one signed transverse coordinate. The generic Cartesian x-y integration utility is not valid for this file. A Baker-specific script now interpolates the Figure 4 midplane, preserves longitudinal half-difference, computes transverse even/odd components, conditionally applies the cylindrical measure, reports signed profile moments and cutoff sensitivity, and clearly limits pointwise error propagation to the diagonal/uncorrelated approximation.

For the Figure 4 annotation β=6.3942, d=6a, the reported a=0.15203 fm gives d=0.91218 fm and x_l(mid)=0.45609 fm, halfway between 0.380075 and 0.532105 fm. The separate ENP_1064_0532.agr annotation (d=7a=1.064 fm, x_l=0.532 fm) is explicitly not combined with the full-field table.

Added artifacts:
- BAKER_EX_FULL-3d.DATASET.json — metadata/provenance record, including the locally recomputed digest and the committed payload path;
- tools/recompute_baker_ex_full_profile.py — Baker-native cylindrical profile implementation;
- tools/test_recompute_baker_ex_full_profile.py — seven synthetic tests.

**Payload boundary (updated 2026-12-02):** the unmodified 20,504-byte EX_FULL-3d.dat is committed at `donor_readmes/ancillary/arxiv-2409.20168v1/EX_FULL-3d.dat`. It was taken from <https://arxiv.org/src/2409.20168v1>, archive member `anc/EX_FULL-3d.dat`, and its SHA-256 was recomputed locally: `9a9951ddfee7cfd921f8b51a628698d0fa63163377cd8587b031aae2ab0ed87f`. The related .agr contents are still not committed. Seven tests remain synthetic. One further test recomputes the committed table. Its cylindrical midplane integrals do not reproduce the arXiv full-field or NP rows for β=6.3942, d=6a; the record is `EX_FULL-3d.AUDIT.json`. Full covariance is closed as unavailable in this file, and tail extrapolation is closed as refused.  The full-field width 0.16(5) fm at d=0.912182 fm is the Grace point 0.158464±0.05371 in width_from_integral.agr, so it is not a PDF digit error; see section 12.10. No new ToV scientific run is claimed.



## Baker ancillary integrated-output follow-up — 2026-12-02

The current PR head includes two author Grace files: width_from_integral.agr and sqrtstring_from_integral.agr. Their SHA-256 values are recorded in the Baker follow-up and machine audit. Each contains separate full-field and NP integrated series. At d=0.912182 fm, the full and NP outputs reproduce the corresponding paper Tables 3 and 2.

This supersedes earlier wording that all companion .agr files were absent. The two integrated-output files are committed and parsed. The d≈0.9 fm scaling midplanes are committed in the following section. ENP_1064_0532.agr is a different d=7a=1.064 fm setup.

The comparison of the committed full-E_x EX_FULL-3d.dat reconstruction to the author-integrated full-E_x output remains not reproduced. The later scaling-midplane section identifies the input that does match sqrt(sigma_eff). The NP scalar output is verified but does not supply an NP spatial 7×29 table. No ToV scientific result is claimed.


## Baker integrated-series diagnostics — 2026-12-02

Added tools/analyze_baker_integrated_grace.py, a parser-based summary of the author width and sqrt(sigma_eff) Grace series. It computes inverse-variance constant-fit diagnostics, leave-one-out residuals, medians, common-distance full/NP comparisons and neighboring quadratic-observable changes directly from the committed ancillary files.

All inferential outputs are descriptive and conditional on independence approximations. The cross-distance and full/NP covariance matrices are unavailable. This analysis does not claim a new ToV scientific result.


## Baker scaling-midplane integral — 2026-12-02

The cylindrical integral of EX_FULL-3d.dat remains not equal to Table 3. The same integral of the author midplane curves in Ex_FULL_d0.9fm_scaling_normfact.agr and Ex_NP_d0.9fm_scaling_normfact.agr reproduces sqrt(sigma_eff) for all ten full and NP curves in that figure. At d=0.912182 fm the full-field width comes out 0.240±0.063 fm against the published 0.158±0.054 fm: the intervals overlap and the central values do not. The 3-D midplane core is 1.25 times the scaling midplane, which is why the 3-D file gives 0.582 GeV rather than 0.465 GeV. See section 12.13. The previously dead test_integrated_grace_series_diagnostics is now inside the test class; unittest.main no longer precedes it. No ToV scientific result is claimed.
