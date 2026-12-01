# 04 — Quantum geometry donors (QG)

Verbatim upstream README texts with retrieval metadata.


---

## QG01 — sl2cfoam-next
- Repository: https://github.com/qg-cpt-marseille/sl2cfoam-next
- Branch: master
- Commit: 052e4346028870bd76f69a3034e6cae8defb8f7f
- Retrieved: 2026-12-01
- README: README.md

### Full README

# SL2Cfoam-next

*A high performance code for EPRL spin foam amplitudes*

**SL2Cfoam-next** is a library for computing spin foam amplitudes of covariant Loop Quantum Gravity. The library is optimized for computing the Lorentzian EPRL vertex amplitude [Engle et al., 2008] for all possible boundary intertwiners at fixed boundary spins. The amplitudes are stored in 5-dimensional arrays of double-precision numbers and can be manipulated using the provided C bindings or a convenient Julia module.

## Quickstart
To start computing spin foam amplitudes immediately, follow the new [quickstart guide](QUICKSTART.md).

## Features

The computation uses the EPRL splitting introduced in [Speziale, 2017]. In particular, the library splits the amplitude in the computation of: _(i)_ SU(2) recoupling symbols; _(ii)_ SL(2,C) dipole amplitudes (_boosters_) and _(iii)_ shelled sums. The library exports methods to compute:

- Lorentzian EPRL vertex amplitudes as tensors
- BF vertex amplitudes as tensors
- booster coefficients as tensors
- Livine-Speziale coherent state coefficients as vectors

The Julia interface implements all these methods as well as additional methods for contracting vertex tensors with coherent states and offloading the contractions to the GPU. Two additional tools are provided as standalone programs to compute a single amplitude and to store a full vertex tensor.

## Dependencies

The library depends on:

1. GNU GMP, MPFR, MPC
2. quadmath (GCC extension)
3. _wigxjpf_ and _fastwigxj_ [Johansson et al., 2015]
4. OpenMP
5. a BLAS implementation
6. OpenMPI (optional)
7. Julia >= 1.5 (optional)
8. Julia modules: HalfIntegers, CUDA (optional)

## Compilation

The library can be compiled by typing `make`. This compiles the shared library, the test programs and the library tools. There are additional flags that can be provided. For example:

- type `make BLAS=mkl/blasfeo/system` to choose between different BLAS libraries [Frison et al., 2018] (default is MKL)
- type `make DEBUG=1` to build the debug version
- type `make MPI=1` to build the MPI version
- type `make OMP=0` to disable builtin OpenMP parallelization

The previous flags can be combined. The library searches for folders `wigxjpf`, `fastwigxj` and `blasfeo` (optional) under `ext/`. The variable `MKLROOT` must be set for compiling with MKL. The library has been tested with GCC version 8.1 or greater.

You can provide flags for GCC or the linker using the option `ADD_CFLAGS=...` after `make`. This can be used for example for providing a different definition of the Y-map. The default definition sets the irrep continuous label to `Immirzi * (j+1)`. Compiling with `ADD_CFLAGS=-DRHO_GJ` sets the Y-map to `Immirzi * j`.

## Usage (C interface)

See `inc/sl2cfoam.h`.

## Usage (Julia interface)

To use the Julia interface the module `SL2Cfoam` must be imported. You must init the C library calling `SL2Cfoam.cinit(...)` providing:

1. a root folder with fastwigxj tables (one file with extension `.6j` and one with `.3j`)
2. the Immirzi parameter (can be later changed at runtime)
3. a `SL2Cfoam.Config` object with additional configuration

When finished call `SL2Cfoam.cclear()`. To compute a vertex tensor call `vertex_compute(...)` providing a list of 10 spins, the number of shells (from 0 to 50) and optionally a range of intertwiners. You can load vertex tensors computed with the C library calling `vertex_load(...)`. You can compute coherent states coefficients calling `coherentstates_compute(...)`. You can contract a vertex tensor with 1 to 5 coherent states coefficients using `contract(v, cs...)`. See `julia/SL2Cfoam.jl` for more functions and details. For GPU offloading you must load the additional modules `SL2CfoamGPU` and `CUDA`.

## License

SL2CFOAM-NEXT is free software: you can redistribute it and/or modify 
it under the terms of the GNU Lesser General Public License as
published by the Free Software Foundation, either version 3 of the
License, or (at your option) any later version.

SL2CFOAM-NEXT is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
See the GNU Lesser General Public License for more details.
 
You should have received a copy of the GNU Lesser General Public License
along with SL2CFOAM-NEXT. If not, see <http://www.gnu.org/licenses/>.

If you use the library, cite the following paper: "Francesco Gozzini, *A high-performance code for EPRL spin foam amplitudes*, Class. Quantum Grav. 38, 225010, doi:10.1088/1361-6382/ac2b0b." 




---

## QG02 — Canonical LQG
- Repository: https://github.com/ThiagoLMGuedes/Canonical_LQG
- Branch: main
- Retrieved: 2026-12-01
- README: README_NOT_FOUND in repository root listing.


---

## QG03 — Ising spin networks
- Repository: https://github.com/Quantum-Cosmos-Lab/Ising-spin-networks
- Branch: main
- Commit: 05c4fc0574a185262bccca1e0489053bba96a724
- Retrieved: 2026-12-01
- README: README.md

### Full README

# Ising-spin-networks

[![DOI](https://zenodo.org/badge/596688434.svg)](https://zenodo.org/badge/latestdoi/596688434)

This repository contains materials related to the article *G. Czelusta, J. Mielczarek, **Quantum circuits for the Ising spin networks*** https://arxiv.org/abs/2304.03559.

* **tutorial.ipynb** introduce methods given in article
* **results.ipynb** contains results of simulations presented in the article
* **classical_results.ipynb** contains computations of spin networks states using tensor networks, in order to compare with ones obtained from quantum methods

The files **cost_history_*network*.csv** contain the histories of the cost function during optimisation, for 10 runs with random initial parameters.

The **params_last_*network*** folders contain files with the last parameters for each optimisation run.

In the **params_best_*network*** folders there are saved files with the best parameters for each optimisation run. Best parameter means that for this parameter the cost function had the smallest value during optimisation. Note: Due to statistical noise these are not necessarily the best "true" parameters.

The file **deka.csv** contains non-zero elements of the state vector for the dekagram.

In Loop Quantum Gravity (LQG), the states of the quantum geometry are represented by spin networks. These are graphs with links labelled by spin numbers. The nodes correspond to volume quanta (in the case of four-valent networks, tetrahedra) and the links represent the connectivity between them.

We can construct the state of the spin network by preparing a pair of spins for each link and then applying the Gauss constraint in each node.

In this article we present this construction on a quantum processor. We introduce operator $\hat{W}$ which can be used to apply Gauss constraint. The obtained state is transferred to an ansatz. The state can be represented in the form of ansatz parameters and can be easily reconstructed for further purposes.

We also introduce a method of gluing smaller spin networks to obtain larger ones. This method uses fewer qubits than building from scratch.



---

## QG04 — Tensor-network representation
- Repository: https://github.com/Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks
- Branch: main
- Commit: 0891baf7f30ce4137744132bc4fd20798b4ca46e
- Retrieved: 2026-12-01
- README: README.md

### Full README

# Tensor network representation of Ising spin networks

This repository contains materials related to the article: G. Czelusta, J. Mielczarek, From $SU(2)$ holonomies to holographic duality via tensor networks, [arXiv:2410.18812](https://arxiv.org/pdf/2410.18812)
- **BlocksDefinitions.py** - explicit definitions of the operators $A, B, C, D, E, A', B'$ in the PennyLane framework
- **BlocksTests.ipynb** - tests of agreement between circuits and analitically obtained tensors
- **Functions.py** - additional functions
- **Pentagram.ipynb** - example of construction and transfer of spin network as a quantum circuit
- **BulkBoundaryMap.ipynb** - example of application our method to computations in the bulk-boundary map framework


---

## QG06 — Hilbert6
- Repository: https://github.com/hilbert6/hilbert6
- Branch: main
- Commit: 833d80ea0ab6792a5b1ee1b013310f45c1c27d1e
- Retrieved: 2026-12-01
- README: README.md

### Full README

# hilbert6

A Lean 4 library for axiomatic physics.

Official website at <https://hilbert6.org/>.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="web/static_files/axiom3-diagram-dark.svg">
    <img src="web/static_files/axiom3-diagram-light.svg" width="320" alt="A causal diamond B containing two smaller diamonds B₁ and B₂. Dashed light-cone lines from B₁ bound its causal future and past, and B₂ lies outside them.">
  </picture>
</p>

<p align="center"><em>Algebraic quantum field theory's axiom 3 in one picture: the diamonds B₁ and B₂ are spacelike separated inside B, so their observables commute.</em></p>

# What's hilbert6?

hilbert6 aims to formalise axiomatic physical theories in the [Lean 4 theorem prover](https://leanprover-community.github.io).

The library covers algebraic quantum field theory: the [Haag–Kastler axioms](https://doi.org/10.1063/1.1704187) in Minkowski and curved spacetime, the GNS construction, spectral theory, Stone's theorem, the Reeh–Schlieder theorem and Tomita–Takesaki theory.

## Goal

This project works towards a formal resolution of **Hilbert's 6th problem**: a rigorous mathematical treatment of the axioms underlying physical theories.

Hilbert asked for a treatment analogous to what Euclidean geometry received from his own *Grundlagen der Geometrie*. Modern physics has produced candidate axiom systems — operator-algebraic frameworks for quantum mechanics and quantum field theory chief among them — but these have never been subjected to the kind of machine-checked formal scrutiny that Lean makes possible. This project aims to change that.

# Getting Started

Requires [Lean 4](https://leanprover-community.github.io/get_started.html) and [Mathlib4](https://github.com/leanprover-community/mathlib4), both at v4.36.0, as pinned by `lean-toolchain` and `lakefile.toml`.

```bash
git clone https://github.com/hilbert6/hilbert6.git
cd hilbert6
lake exe cache get    # download prebuilt dependencies
lake build            # build the project
```

# Contributing

Contributions are welcome; see [Get Involved](https://hilbert6.org/get-involved/). The [blueprint](https://hilbert6.org/blueprint/) is the canonical guide to what is stated and what is proved. The tutorial's chapter ["Doing it yourself"](https://hilbert6.org/tutorial/Doing-it-yourself/) explains how to set up Lean, add a result to the blueprint and the library, and run the checks; a pull request against `main` is merged once it passes all status checks, has no conflicts with `main`, and is approved by a reviewer.

# Acknowledgements

We are grateful to Rudolf Haag and Daniel Kastler for their foundational work, and to the authors of [Entanglement in Algebraic Quantum Field Theories](https://arxiv.org/abs/2410.16599) for their clear presentation of the GNS construction that the blueprint in part follows. We thank the Mathlib maintainers and the broader Lean community for their support, and Project Numina for partially supporting this research.

---

Maintained by [Kelly J Davis](https://github.com/kellyjdavis).



---

## QG07 — DiFfRG
- Repository: https://github.com/satfra/DiFfRG
- Branch: main
- Commit: c93b429393897f89f3411d66fc9e087f4beeff0a
- Retrieved: 2026-12-01
- README: README.md

### Full README

[![Tests](https://img.shields.io/endpoint?style=for-the-badge&url=https://gist.githubusercontent.com/satfra/336ebc0aaa7dc9a0e71ca01dd4361a12/raw/diffrg-tests.json)](https://github.com/satfra/DiFfRG/actions/workflows/ci.yml)
[![arXiv](https://img.shields.io/badge/arXiv-2412.13043-b31b1b.svg?style=for-the-badge)](https://arxiv.org/abs/2412.13043)
[![Documentation](https://img.shields.io/badge/documentation-2C4AA8?style=for-the-badge&logo=readthedocs&logoColor=white)](https://satfra.github.io/DiFfRG/)

# DiFfRG - A Discretisation Framework for functional Renormalisation Group flows

DiFfRG is a C++20 framework for discretising and solving functional Renormalisation Group (fRG) flows, including very large systems that combine derivative and vertex expansions.

- **Field-space PDEs** (derivative expansion): continuous, discontinuous and local discontinuous Galerkin finite elements, and Kurganov–Tadmor finite volumes, built on [deal.II](https://www.dealii.org/).
- **Momentum-dependent vertices** (vertex expansion): interpolation on momentum grids and a loop-integration framework, including finite-temperature Matsubara sums.
- **RG-time integration**: implicit (SUNDIALS IDA), explicit (Boost) and mixed implicit/explicit steppers. Algebraic equations can be solved alongside the flow, e.g. for flowing fields.
- **Code generation**: a Mathematica package derives the flow equations and emits the C++ kernels.

Everything runs in parallel across nodes with MPI, and within a node on CPU threads or GPUs.

DiFfRG has been developed within the [fQCD Collaboration](https://fQCD-Collaboration.github.io).

## Quick start

1. Install DiFfRG with the interactive installer:
   ```bash
   bash <(curl -s -L https://github.com/satfra/DiFfRG/raw/refs/heads/main/install_diffrg.sh)
   ```
   It asks for a pre-built dependency bundle or a build from source, the install location, features (MPI, GPU, ...), and whether to copy the examples, tutorials and Mathematica package. Make sure the [requirements](#requirements) are installed first.
2. Build and run the first tutorial (from the examples folder the installer created):
   ```bash
   cd Tutorials/tut1
   ./build.sh -j4
   cd build && ./tut1
   ```
3. Continue with the [tutorials](https://satfra.github.io/DiFfRG/tutorials/index.html).

## Documentation

- The ***[documentation](https://satfra.github.io/DiFfRG/)***: tutorials, guides, and the C++, Python and Mathematica API references.
- The [accompanying paper](https://arxiv.org/abs/2412.13043) gives an overview of the methods.
- `Tutorials/` builds up the features step by step. `Examples/` has complete physics applications (O(N) model at finite T, quark-meson model, Yang-Mills) to start your own simulations from.

A local copy of the documentation is built by configuring with `-DDIFFRG_DOCS=ON` and running `make documentation`. This requires the Python toolchain in `DiFfRG/documentation/requirements.txt`. The rendered site ends up in the install directory.

### Mathematica package

Momentum-dependent flows are usually not written by hand. The DiFfRG Mathematica package (`DiFfRG/Mathematica/`) interfaces with [FunKit](https://github.com/satfra/FunKit), a package to derive flow equations from a given field theory and truncation.
Then, it generates the C++ kernels and CMake files that a simulation links against. The installer offers to install the Mathematica package into your Wolfram applications directory; FunKit is installed on first load if missing. Each example in `Examples/` contains the derivation file it was generated from.

### Python package

The Python package (`DiFfRG/python/`) reads simulation output (CSV, HDF5, VTK), provides plotting helpers, and runs parameter scans and phase diagrams. Install it from the DiFfRG install directory with
```bash
pip install $HOME/.local/share/DiFfRG/python
```

## Installation

### Requirements

You need:

- [git](https://git-scm.com/), [CMake](https://www.cmake.org/), and [GNU Make](https://www.gnu.org/software/make/) or another CMake generator.
- A C++20 compiler and a Fortran compiler (e.g. `gfortran`). Tested with [GCC](https://gcc.gnu.org/), Clang and AppleClang.
- LAPACK and BLAS, e.g. [OpenBLAS](https://www.openblas.net/) (or pass `-DBUILD_OpenBLAS=ON` to build it). With the macOS bundle, the system's Accelerate framework is used.
- The GNU Scientific Library [GSL](https://www.gnu.org/software/gsl/).

Optional:

- [CUDA](https://developer.nvidia.com/cuda-toolkit) for GPU integration, which speeds up fully momentum-dependent flows by 10–100×. Your host compiler must be supported by your `nvcc` version.
- Open MPI development packages, if you want the MPI variant of the pre-built bundle.

All other dependencies (deal.II, Kokkos, Boost, TBB, SUNDIALS, HDF5, ...) are either part of the pre-built bundle or built automatically.

<details>
<summary><h3>Package lists per system</h3> (click to expand)</summary>

#### Arch Linux
```bash
pacman -S git cmake gcc gcc-fortran blas-openblas python gsl
pacman -S cuda    # optional, for GPU support
```

#### Rocky Linux
```bash
dnf --enablerepo=devel install -y gcc-toolset-12 cmake git openblas-devel python3 python3-pip gsl-devel patch
scl enable gcc-toolset-12 bash    # opens a shell where g++-12 is available
```

#### Ubuntu
```bash
apt-get update
apt-get install git cmake gfortran libopenblas-dev build-essential python3 libgsl-dev
apt-get install cuda    # optional, for GPU support
```

#### macOS
Install Xcode and Homebrew, then
```bash
brew install cmake gcc gsl python3 bash
```
The newer `bash` is needed because macOS ships version 3.2, which is too old for the PETSc build.

#### Windows
Use [WSL](https://learn.microsoft.com/en-us/windows/wsl/setup/environment) and follow the Linux instructions (e.g. Ubuntu).

</details>

### Interactive installer (recommended)

```bash
bash <(curl -s -L https://github.com/satfra/DiFfRG/raw/refs/heads/main/install_diffrg.sh)
```
Every question of the wizard also has a command-line flag for scripted use (`--help` lists them).

**Pre-built dependency bundle.** Instead of compiling the dependencies for hours, the installer downloads them as a ~50 MB binary from [GitHub Releases](https://github.com/satfra/DiFfRG/releases). Only DiFfRG itself is compiled locally, which takes minutes. Available bundles:

- Linux x86_64: CPU-only or CUDA, each with or without MPI (Open MPI with PETSc and MUMPS). Needs a CPU with AVX2 (any consumer CPU from ~2013 on) and glibc ≥ 2.34.
- macOS arm64 (Apple Silicon): CPU-only.

**Build from source.** For other platforms, other MPI implementations (Intel MPI, Cray MPICH, ..., typical on clusters), or full control over features, build the whole dependency stack:
```bash
bash <(curl -s -L https://github.com/satfra/DiFfRG/raw/refs/heads/main/install_diffrg.sh) --mode source
```
Add e.g. `--mpi --gpu --threads 6 --prefix ${HOME}/.local/share/DiFfRG --yes` for a non-interactive run.

**GPU architecture.** On a GPU machine the installer asks which NVIDIA architectures to compile for, defaulting to the GPUs it finds (`--cuda-arch "8.0;9.0"` for a scripted run). Get this right: code compiled for the wrong architecture either does not start or is recompiled by the driver at every launch, which is very slow for DiFfRG's large kernels. See [Choosing the GPU architecture](https://satfra.github.io/DiFfRG/getting_started/installation.html).

### Installing from a CMake project

To have your own project install DiFfRG on demand, add to its `CMakeLists.txt`:
```CMake
file(DOWNLOAD
  https://github.com/satfra/DiFfRG/raw/refs/heads/main/DiFfRG/cmake/InstallDiFfRG.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/cmake/InstallDiFfRG.cmake)
include(${CMAKE_CURRENT_BINARY_DIR}/cmake/InstallDiFfRG.cmake)
```
This downloads and installs DiFfRG with all dependencies to `$HOME/.local/share/DiFfRG`. Optional settings, shown with their defaults:
```CMake
set(DiFfRG_INSTALL_DIR $ENV{HOME}/.local/share/DiFfRG/)
set(DiFfRG_BUILD_DIR $ENV{HOME}/.local/share/DiFfRG/build/)
set(DiFfRG_SOURCE_DIR $ENV{HOME}/.local/share/DiFfRG/src/)
set(TRY_DiFfRG_VERSION main)
set(PARALLEL_JOBS 8)
```

### Manual installation

```bash
git clone https://github.com/satfra/DiFfRG.git
cd DiFfRG
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/.local/share/DiFfRG/ -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
```
This builds all dependencies and DiFfRG, and installs to `CMAKE_INSTALL_PREFIX` (default `$HOME/.local/share/DiFfRG`).

### Verifying the installation

```bash
cmake -DBUNDLED_DIR=$HOME/.local/share/DiFfRG/bundled -P $HOME/.local/share/DiFfRG/cmake/verify_install.cmake
```
prints a pass/fail table for each dependency.

## Tips and FAQ

### The build fails

Check the logs first. With the CMake install, the main log is `~/.local/share/DiFfRG/build/DiFfRG.log`. Otherwise, capture the build output:
```bash
cmake --build build -j8 2>&1 | tee DiFfRG.log
```
If DiFfRG does not work on your machine, please [open an issue](https://github.com/satfra/DiFfRG/issues).

### Parameter files and command-line options

A simulation reads `parameter.json` or `parameter.toml` from the working directory, or the file given with `-p`. Generate one with default values with
```bash
./my_simulation --generate-parameter-file
```
and then add the parameters your own model defines. Any parameter can be overridden from the command line by its path, with `-sd` (double), `-si` (integer), `-sb` (bool) or `-ss` (string):
```bash
./my_simulation -sd /physical/Lambda=1.0
```
`./my_simulation --help` lists all options.

### Progress output

Set `/output/verbosity` (e.g. `-si /output/verbosity=1`). Levels 1–4 print aggregated progress at most once per second, adding solver diagnostics (2) and timings (3). Level 5 prints every event and can slow down the run noticeably.

### Restarting from snapshots

A run can save its complete state at chosen RG scales, and a later run can continue from such a snapshot instead of starting again at Λ:
```bash
./my_simulation --snapshots-k 2.0,1.0                   # write snapshots at k = 2.0 and 1.0
./my_simulation --restart output/output_snapshot_000.h5  # continue a run from its first snapshot
```
A restart takes its configuration from the snapshot, and `-sd`/`-si`/`-sb`/`-ss` can change it. This continues runs killed by a wall-time limit, and saves the UV part of the flow in parameter scans: one seed run above k ~ T, μ can be continued for every point of a phase diagram. Changed parameters must not matter above the snapshot scale for the result to be exact. See [Flow snapshots and restarts](https://satfra.github.io/DiFfRG/getting_started/snapshots.html).

### Which time stepper?

- **`TimeStepperSUNDIALS_IDA`**: the default for field-space PDEs, in particular flows with convexity restoration. It can also solve additional algebraic equations.
- **`TimeStepperBoost_RK45`, `_RK78`, `_ABM`**: for systems of momentum-dependent couplings only (no field-space discretisation). `Boost_ABM` suits very large systems without fast dynamics; for a fully momentum-dependent Yang-Mills flow it can be more than 10× faster than the RK steppers at the same accuracy.
- **`TimeStepperSUNDIALS_IDA_Boost_RK45`, `_RK78`, `_ABM`**: for systems with both. The field-space part is integrated implicitly, the vertex expansion explicitly.

## Citation

If you use DiFfRG in your scientific work, please cite:
```
@article{Sattler:2024ozv,
    author = "Sattler, Franz R. and Pawlowski, Jan M.",
    title = "{DiFfRG: A discretisation framework for functional renormalisation group flows}",
    eprint = "2412.13043",
    archivePrefix = "arXiv",
    primaryClass = "hep-ph",
    doi = "10.1016/j.cpc.2026.110262",
    journal = "Comput. Phys. Commun.",
    volume = "327",
    pages = "110262",
    year = "2026"
}
```

## Contributing

Bug reports, feature requests and contributions are welcome. Open an [issue](https://github.com/satfra/DiFfRG/issues), or fork the repository and open a [pull request](https://github.com/satfra/DiFfRG/pulls).

## License and acknowledgements

DiFfRG is distributed under the GNU General Public License v3 or later (see [LICENSE](LICENSE)), with an additional permission for linking against NVIDIA CUDA (see [LICENSE.exceptions](LICENSE.exceptions)). Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

DiFfRG builds on [deal.II](https://www.dealii.org/) (finite elements), [Kokkos](https://github.com/kokkos/kokkos) (CPU/GPU parallelism), [SUNDIALS](https://computing.llnl.gov/projects/sundials) (implicit time stepping), [Boost](https://www.boost.org/) (explicit time stepping, math), [autodiff](https://github.com/autodiff/autodiff) (Jacobians), [Eigen](https://eigen.tuxfamily.org/), [HDF5](https://www.hdfgroup.org/solutions/hdf5/), [spdlog](https://github.com/gabime/spdlog) and [Catch2](https://github.com/catchorg/Catch2).



---

## QG05 — piecewise-flat QG (Zenodo)
- Archive: https://doi.org/10.5281/zenodo.23547326
- Retrieved: 2026-12-01
- README: not fetched from GitHub; Zenodo record/archive documentation retrieval pending. Preserve as ARCHIVE_README_PENDING rather than claiming absence.
- ToV copy: https://github.com/IgorSabirov/vm-lab/tree/9f57d11a156bdccf9baeebb288989b3c75938ae1/third_party/piecewise_flat_qg


---

## QG06 — hilbert6/hilbert6 / web/README.md
- Repository: https://github.com/hilbert6/hilbert6
- Branch: main
- Commit: 833d80ea0ab6792a5b1ee1b013310f45c1c27d1e
- Retrieved: 2026-12-01
- README: web/README.md
- Git blob SHA: 34571e4b45f377d1756936bc2e83af7612baccf3

### Full README

# hilbert6 website, tutorial and reference manual

Three documents written with [Verso](https://github.com/leanprover/verso):

- the website: the hilbert6 landing page, in Verso's website (`VersoBlog`) genre, styled with
  [verso-web-components](https://github.com/leanprover/verso-web-components), the components behind
  lean-lang.org;
- the tutorial: a book in Verso's manual (`VersoManual`) genre, with one chapter per file;
- the reference manual: a second manual-genre book, with one chapter per section of Chapter 10 of
  the blueprint.

All three share one look: the verso-web-components design tokens with a deep-teal accent, and the
same header with the "hilbert6" wordmark and the navigation About, Tutorial, Roadmap, Get involved,
Reference manual, Blueprint, API docs.

This directory is a Lake package of its own. It requires hilbert6 from `..`, so the Lean
examples on the page are elaborated against the library itself.

## Layout

- `lakefile.toml`, `lean-toolchain`: the package and its pinned Verso and verso-web-components versions.
- `Main.lean`: the site structure and the `generate-site` executable.
- `Site/Links.lean`: the tagline, the navigation links of the website and the books, and the URLs
  of the blueprint and API docs (`apiDocsUrl` for one declaration).
- `Site/Theme.lean`: the website theme (header, footer, design tokens, accent colour, code colours).
  The header, the design tokens and the stylesheet are also used by the books.
- `Site/Components.lean`: the page directives (hero, sections, code gallery, the feature cards in
  grouped rails, `pageToc`,
  `anchoredHeading`, and the Get Involved page's `sideFigure`, `contributeSteps`, `contributeCards` and
  `callout`),
  built on verso-web-components.
- `Site/Diagram.lean`: the causal-diamond diagram, as inline SVG.
- `Site/CardArt.lean`: the illustrations of the feature cards (generated; see `static_files/`).
- `Site/FrontPage.lean`: the landing page.
- `Site/About.lean`, `Site/Roadmap.lean`, `Site/GetInvolved.lean`: the About, Roadmap and Get Involved
  pages, at `about/`, `roadmap/` and `get-involved/`.
- `Book/Theme.lean`: what the two books share: their stylesheet (the website's, plus `bookCss`, which
  restyles the manual genre), their HTML configuration `Book.config` and `Book.replaceHeader`,
  which puts the website header on every page.
- `Book/Meta.lean`: the role `apiDocs`, a link to the API docs of a declaration.
- `TutorialMain.lean`: the `generate-tutorial` executable.
- `Tutorial.lean`: the tutorial's title page; it includes the chapters.
- `Tutorial/AQFTInBrief.lean`: chapter 1, "AQFT in brief".
- `Tutorial/LeanInBrief.lean`: chapter 2, "Lean in brief".
- `Tutorial/WorkedExamples.lean`: chapter 3, "Worked examples".
- `Tutorial/DoingItYourself.lean`: chapter 4, "Doing it yourself".
- `Tutorial/FeatureTests.lean`: a draft-only chapter showing the markup for maths, exercises,
  figures and citations; built only with `--draft`.
- `Tutorial/Meta.lean`: the directives `exercise`, `solution` (collapsible), `figure`, and `goals`,
  which shows the proof state after every tactic of the Lean block it wraps.
- `Tutorial/Papers.lean`: the works cited with the manual genre's `citet`, `citep` and `citehere`.
- `Tutorial/Theme.lean`: the tutorial's configuration and header, built from `Book/Theme.lean`.
- `ManualMain.lean`: the `generate-manual` executable.
- `Manual.lean`: the reference manual's title page; it includes the chapters.
- `Manual/GNS.lean`: "The GNS construction" (blueprint Section 10.1).
- `Manual/Spectral.lean`: "Bounded spectral theory" (blueprint Section 10.2).
- `Manual/Unbounded.lean`: "Unbounded operators and their spectral theorem" (blueprint
  Section 10.3).
- `Manual/Stone.lean`: "Stone's theorem" (blueprint Section 10.4).
- `Manual/Spacetime.lean`: "Spacetime and geometry" (blueprint Section 10.5).
- `Manual/HaagKastler.lean`: "The Haag–Kastler axioms in Minkowski spacetime" (blueprint
  Section 10.6).
- `Manual/Curved.lean`: "The axioms in curved spacetime and general covariance" (blueprint
  Sections 10.7–10.8).
- `Manual/ReehSchlieder.lean`: "The Reeh–Schlieder theorem" (blueprint Section 10.9).
- `Manual/TomitaTakesaki.lean`: "Tomita–Takesaki theory" (blueprint Section 10.10).
- `Manual/BorchersWedges.lean`: "Borchers' theorem and the wedge modular group" (blueprint
  Section 10.11).
- `Manual/Conventions.lean`: "Conventions and design decisions", the library's conventions and
  design decisions, each stated once with links to where it matters.
- `Manual/NotProved.lean`: "Appendix: what the library does not prove", the standard facts the
  chapters mark as not proved, in one list.
- `Manual/FeatureTests.lean`: a draft-only chapter showing `{docstring}`, `#check` and `apiDocs`;
  built only with `--draft`.
- `Manual/Theme.lean`: the manual's configuration and header, built from `Book/Theme.lean`.
- `docs-theme/`: the header, stylesheet and theme script that `scripts/restyle_api_docs.py` puts on
  the API docs; see "The API docs" below.
- `static_files/`: the "h6" icons (favicon and Apple touch icon, drawn by `scripts/gen_favicon.py`
  from `favicon.svg`), used by all three, and
  the landing page's hero background `hero-wedge.svg` (boost orbits and the light cone, a CSS mask
  over the accent colour with holes over the hero's text and figure); `static_files/cards/` holds
  standalone copies of the card illustrations. These, and `Site/CardArt.lean` (the card
  illustrations as inline SVG, in `currentColor` with the accent colours `--card-accent-1` and
  `--card-accent-2`), are written by `scripts/gen_hero_background.py`: run it from the repository
  root after changing a drawing.
- `redirects/`: static pages copied over the root of the published site, with the same paths as
  there, so that links to these addresses keep working. `guide.html`, `axioms.html`, the eight
  `sec10-*.html` section pages and `site/index.html` each hold a page that redirects at once
  (`<meta http-equiv="refresh">`, with `<link rel="canonical">` and a link) to its place in the
  reference manual or, for `site/`, to the website at `../`. Their URLs are relative. `404.html` is the
  site's "page not found" page: GitHub Pages serves it at any depth, so it is self-contained (the
  design tokens, header rules and theme script of the web blueprint, inlined) and its links are
  absolute paths from the site root `/`.

## Writing the tutorial

A chapter is a module `Tutorial/<Name>.lean` with a `#doc (Manual) "<Title>" =>` document, included
from `Tutorial.lean` with `{include 1 Tutorial.<Name>}`. Each chapter is one HTML page.

- Maths: `` $`\mathfrak{U}(\mathbf{B})` `` inline and `` $$`\langle \Omega, \pi(a)\Omega\rangle` ``
  displayed, rendered by KaTeX, which Verso bundles (stylesheet, script and fonts in
  `-verso-data/katex/`, no CDN).
- Exercises: an `exercise` directive, with the solution in a nested `solution` directive, which is
  an HTML `<details>` element, collapsed until opened.

  ```
  :::::exercise
  Statement.

  ::::solution
  Solution.
  ::::
  :::::
  ```
- Figures: `:::figure "diamond"` followed by the caption and `:::` shows the causal-diamond diagram
  of the landing page (`Site/Diagram.lean`). Further diagrams are added to `Tutorial.diagrams`.
- Proof states: Verso shows the goal after a tactic when the reader clicks it. To show every goal
  without a click, as in a worked proof, wrap the Lean block in `goals`:

  ````
  :::goals
  ```lean
  example (a b : ℕ) : a + b = b + a := by
    rw [Nat.add_comm]
  ```
  :::
  ````
- Lean code: a chapter that elaborates library code imports the library modules it needs and
  opens `Verso.Genre.Manual.InlineLean`. A `lean` block containing `sorry` builds (the warning is
  shown, not fatal); `lean +error` marks a block that must fail; `leanOutput name` after
  `lean (name := name)` shows a message and fails the build if it changes; `lean -show` checks code
  without displaying it. Code lines are kept within 60 columns.
- Citations: `{citet haagKastler1964}[]` gives "Haag and Kastler (1964)" and
  `{citep brunettiFredenhagenVerch2003}[]` "(Brunetti, Fredenhagen, and Verch, 2003)", each with the
  full reference as a numbered margin note; `{citehere grossi2024}[]` gives the full reference
  inline. `citep` supplies its own leading space, so write it directly after the preceding word. The
  manual genre has types for articles, conference papers, theses and arXiv preprints but not for
  books, and it builds no collected bibliography: books, and a further-reading list, are written as
  ordinary Markdown lists with links.

## Writing the reference manual

A chapter is a module `Manual/<Name>.lean`, included from `Manual.lean` with
`{include 1 Manual.<Name>}`; each chapter is one HTML page. A chapter gives its page a readable file
name in its metadata (`file := "Haag-Kastler-axioms-in-Minkowski-spacetime"`); otherwise the name is
made from the title, with `___` for an en dash. The markup of the tutorial applies (maths, Lean
blocks, citations; the directives of `Tutorial.Meta` are available by importing it). Declarations
are shown in two ways, both elaborated against the library, so a renamed declaration breaks the
build:

- Definitions and structures: `{docstring Hilbert6.AQFT.HaagKastler.LocalNet}` on a line of its
  own shows a box with the signature, the docstring and, for a structure, the constructor and the
  fields with their types and docstrings. Fields inherited from a parent structure are hidden; the
  parent is listed under "Extends" with a checkbox that shows them. `+hideFields` and
  `+hideStructureConstructor` drop the fields and the constructor. Field types that do not fit wrap
  with a hanging indent. The docstring is rendered as Markdown, and its code spans are highlighted
  as Lean. Code spans are elaborated in the chapter's own scope, not the declaration's, so a name
  written relative to a library namespace (`QuasilocalAlgebra`, `HaagKastlerNet.quasilocal`) is
  resolved and linked only if the chapter opens that namespace: a chapter therefore opens the
  namespaces of the declarations it shows, before `#doc` (`open Hilbert6.AQFT.HaagKastler`).
  Field names and file names in code spans stay unresolved and are shown as plain code. A
  highlighted structure name or field name links to the anchor of the structure's constructor
  (`…___mk`) in the docstring box, not to the structure or the field; the hover text names the
  right declaration. This is Verso's behaviour and affects every structure shown.
- Theorems: `#check` in a named `lean` block, with its output in a `leanOutput` block and the
  manual's own prose around it. Verso prints messages 120 columns wide; longer lines wrap at the
  width of the text column. Opening the namespace shortens the names:

  ````
  ```lean (name := checkEinstein)
  open Hilbert6 AQFT HaagKastler in
  #check HaagKastlerNet.einstein_causality
  ```

  ```leanOutput checkEinstein
  ...
  ```
  ````

- Links to the API docs: `{apiDocs Hilbert6.AQFT.HaagKastler.LocalNet}[]` shows the name in code
  type, `{apiDocs Hilbert6.AQFT.HaagKastler.LocalNet}[the local net]` the given text. The link is
  `Site.apiDocsUrl`: doc-gen4's page of the declaring module, anchored by the full name, for example
  `https://hilbert6.org/docs/Hilbert6/AQFT/HaagKastler/LocalAlgebras.html#Hilbert6.AQFT.HaagKastler.LocalNet`.
  It works for Mathlib declarations too.

A chapter that uses library declarations imports the library modules it needs and opens
`Verso.Genre.Manual.InlineLean` and `Book`.

## Build and view locally

From the repository root:

```sh
cd web
lake exe cache get        # Mathlib build cache, first time only
lake build                # the three executables
lake exe generate-site --output _out/site
lake exe generate-tutorial --output _out/tutorial            # writes _out/tutorial/html-multi/
lake exe generate-tutorial --draft --output _out/tutorial-draft   # with the draft-only chapters
lake exe generate-manual --output _out/manual                # writes _out/manual/html-multi/
lake exe generate-manual --draft --output _out/manual-draft       # with the draft-only chapters
cd ..
```

The first `lake build` also builds hilbert6 if `../.lake` has no up-to-date build. A book's
generator adds to its output directory without clearing it, so delete the directory first after
renaming a chapter. The website links to the books through `tutorial/` and `manual/`, and the books
link back through `../`, so view them in the published layout, the website at the root:

```sh
rm -rf /tmp/srv && mkdir -p /tmp/srv
cp -R web/_out/site/. /tmp/srv/
cp -R web/_out/tutorial/html-multi /tmp/srv/tutorial
cp -R web/_out/manual/html-multi /tmp/srv/manual
cp -R blueprint/web /tmp/srv/blueprint   # optional, after `leanblueprint web`
cp blueprint/print/print.pdf /tmp/srv/blueprint.pdf   # optional, after `leanblueprint pdf`
cp -R web/redirects/. /tmp/srv/
python3 -m http.server -d /tmp/srv
```

and open <http://localhost:8000/>, <http://localhost:8000/tutorial/> and
<http://localhost:8000/manual/>. (`cp -R dir/. target/` copies the contents of `dir`;
the tutorial and manual targets are new directories, so `cp -R` creates them.) `http.server` answers
a missing page with its own error page, not `404.html`; open
<http://localhost:8000/404.html> to see the latter.

`.lake/` and `_out/` are ignored by git.

## Relative links

The website is published at the root of the domain, <https://hilbert6.org/>,
the tutorial at <https://hilbert6.org/tutorial/> and the reference manual at
<https://hilbert6.org/manual/>, beside the blueprint (`/blueprint/`,
with `/blueprint.pdf`) and the API docs (`/docs/`). The pages of
`redirects/` are copied over the root. The generated pages
contain no root-relative URLs: each page carries a relative `<base href>` pointing at the root of its
document (`./` on the website's landing page; in a book `./` on the title page and `./../` on a
chapter), and every local link and asset is relative to it. The website's Tutorial and Reference
manual links go to `tutorial/` and `manual/` (`Site.tutorialPath`, `Site.manualPath`); in each book
the wordmark goes to `../` (`Site.siteFromBook`) and the link to the other book to `../tutorial/` or
`../manual/` (`Site.tutorialFromBook`, `Site.manualFromBook`). They therefore work under any prefix,
provided the URL ends in `/`. The feature
cards link to the top of reference-manual chapters through `Site.manualChapterUrl`
(`manual/<chapter>/`); the caption links of the code gallery, plain text in `Site/FrontPage.lean`,
write the same paths directly. Links to the
blueprint and the API docs are absolute (`Site/Links.lean`).

The books use the manual genre's own page layout (title in the table of contents, search box,
previous and next links). `Book.replaceHeader`, a build step run after the HTML is written, swaps
the manual genre's header for the website header, with the book's own entry active. The books have
no footer.

## The web blueprint

The web blueprint (`leanblueprint web`, published at
<https://hilbert6.org/blueprint/>) carries the same header, fonts, colours and
light and dark theme. It is built by plasTeX, not Verso, so the header is kept in a second copy:

- `blueprint/src/webtheme/site-header.html`: the header, with Blueprint as the active entry. Its
  links are absolute URLs under `https://hilbert6.org/`, so they also work in
  `leanblueprint serve` and in a blueprint opened from disk; the Blueprint entry is `index.html`.
- `blueprint/src/webtheme/hilbert6web.py`: a plasTeX package, loaded by `web.tex` and found
  through `packages-dirs` in `plastex.cfg`, which puts the header on the chapter pages, the title
  page (the layouts in `webtheme/templates/`) and the dependency graph page (`webtheme/dep_graph.html`,
  selected by the `tpl=` option of the `blueprint` package). `blueprint/src/hilbert6web.sty` is
  its empty LaTeX counterpart, needed because plasTeX draws the pictures of the web version with
  LaTeX and the preamble of `web.tex`.
- `blueprint/src/webtheme/hilbert6-theme.js`: the theme switch, with the website's
  `localStorage` keys, so the three documents and the blueprint show the same theme.
- `blueprint/src/extra_styles.css`: the design tokens and the header rules of `Site.headerCss`,
  then the blueprint's own pages, theorem boxes, table of contents and dependency graph.

A change to the header in `Site/Theme.lean` (`headerWith`, `headerCss`) or to the design tokens is
copied to these files. The PDF (`print.tex`) loads none of them.

The layouts in `webtheme/` are copies of plasTeX's own, so CI builds the blueprint with the versions
pinned in `blueprint/requirements.txt` (step "Build the blueprint" in
`.github/workflows/blueprint.yml`). Raising a pin needs a local `leanblueprint web` check first.

## The API docs

The API docs (doc-gen4, published at <https://hilbert6.org/docs/>) carry the
same header, fonts, colours and light and dark theme. doc-gen4 has no theme mechanism, so
`scripts/restyle_api_docs.py DOCS_DIR` (Python 3, standard library only) rewrites its HTML after the
build. On every page it puts the header in place of doc-gen4's top bar, moves doc-gen4's search form
(with its autocomplete and its results page) into the header between the wordmark and the links,
and moves the module name to the top of a module page's text. Every page and the module list
(`navbar.html`, a frame) load the site's fonts and three files the script copies into `DOCS_DIR`.
The header is kept in a third copy:

- `docs-theme/site-header.html`: the header, with API docs as the active entry and links absolute
  paths from the site root, so that they work at any depth under `docs/`. In place of the blueprint's
  table-of-contents button it has the button for doc-gen4's module list on narrow screens (a label
  for doc-gen4's checkbox `nav_toggle`); the line `SEARCH_FORM` marks where the search form goes.
- `docs-theme/hilbert6-docs.css`: the design tokens and header rules, copied from
  `blueprint/src/extra_styles.css`, then doc-gen4's own CSS variables, fonts and colours mapped to
  the site's, and doc-gen4's rules for bare `header` and `nav` elements undone on the header.
- `docs-theme/hilbert6-docs.js`: keeps doc-gen4's colour scheme (the attribute `data-theme` and
  the key `theme`, read by doc-gen4's `color-scheme.js`) and the module-list frame in step with the
  site's theme, which `blueprint/src/webtheme/hilbert6-theme.js` (also copied) sets. doc-gen4's
  own colour-scheme picker at the foot of the module list is hidden: the header's switch takes its
  place.

A change to the header or the design tokens is copied to these files as well. The script marks the
pages it rewrites and leaves marked pages alone, so a second run changes nothing; it takes about a
second on the 5,904 pages of the API docs. To check it locally, run it on a copy of the API docs
placed at `/tmp/srv/docs` in the layout of "Build and view locally".

## Continuous integration

- `.github/workflows/blueprint.yml` (pushes to `main`, and manual runs) builds and publishes the
  whole site. Its `build` job:
  1. builds and lints hilbert6 with `lean-action`;
  2. step "Build the Verso site, tutorial and manual": runs `lake exe cache get`, `lake build`,
     `lake exe generate-site --output _out/site`, `lake exe generate-tutorial --output _out/tutorial`
     and `lake exe generate-manual --output _out/manual` in `web/`, then removes `web/.lake` to free
     disk space;
  3. builds the blueprint PDF and web version (`leanblueprint pdf`, `leanblueprint web`) in a
     TeX Live container, with the versions pinned in `blueprint/requirements.txt`;
  4. builds the API docs with doc-gen4 the way `leanprover-community/docgen-action` does: a
     `docbuild/` Lake package requiring hilbert6 from `../` and doc-gen4 at the tag matching
     `lean-toolchain`, sharing `../.lake/packages`, built with `lake build Hilbert6:docs` into
     `docbuild/.lake/build/doc`; the API docs are cached, keyed by `lake-manifest.json`. Swap and memory overcommit are switched on first, for doc-gen4's many
     `git` processes;
  5. step "Assemble the site": copies `web/_out/site/.` to `_site/`, `web/_out/tutorial/html-multi`
     to `_site/tutorial`, `web/_out/manual/html-multi` to `_site/manual`, `blueprint/web` to
     `_site/blueprint`, `blueprint/print/print.pdf` to `_site/blueprint.pdf` and the API docs to
     `_site/docs`, then `web/redirects/.` over `_site/`, and stops
     the run if the API docs lack the page of the library's root module or of a module it imports;
  6. step "Restyle the API docs": runs `python3 scripts/restyle_api_docs.py _site/docs` (see "The
     API docs"); it rewrites the copy in `_site/`, so the cached doc-gen4 output is not changed;
  7. uploads `_site/` with `actions/upload-pages-artifact`, which leaves out names starting with `.`.

  The `deploy` job publishes the artifact with `actions/deploy-pages`, on
  `main` only; a manual run on another branch builds and uploads the artifact without deploying
  it. The local check in "Build and view locally" uses the same copy commands.
- `.github/workflows/lean_action_ci.yml` (every push and pull request, when `web/`, the library or the
  toolchain changes), step "Build the Verso site, tutorial and manual": the same builds into
  `web/_out/`, with no deployment, followed by a check that no page of the three uses a
  root-relative `href` or `src`.

In both, `lake exe cache get` only unpacks Mathlib from the cache that `lean-action` has already
downloaded, and the hilbert6 build in `../.lake/build` is reused through the `path = ".."`
dependency, so neither Mathlib nor hilbert6 is rebuilt. `lake build` compiles Verso and
verso-web-components, and the native code of the modules that the three executables link (including
Mathlib's), which accounts for most of its time.



---

## QG07 — satfra/DiFfRG / containers/ci/README.md
- Repository: https://github.com/satfra/DiFfRG
- Branch: main
- Commit: c93b429393897f89f3411d66fc9e087f4beeff0a
- Retrieved: 2026-12-01
- README: containers/ci/README.md
- Git blob SHA: cab5ebf2aab5d2d22bf7a97bb828e55e67a61185

### Full README

# CI scripts

CI (`.github/workflows/ci.yml`) builds and tests the DiFfRG library against the
same pre-built dependency bundle users install (`containers/release/`,
`install-diffrg-deps.sh`), so the multi-hour dependency superbuild stays out of
the regular test path and CI tests exactly what users get.

## The dependency bundle in CI

`.github/deps-bundle-version` pins the `deps-v<X.Y.Z>` release CI uses (its
`linux-x86_64-v3-cpu` variant). The `Dependency bundle` job

1. hashes the dependency inputs of the checkout
   (`containers/release/deps-inputs-hash.sh`: the superbuild (`superbuild.cmake`),
   `dependencies/` without PETSc, `patches/`, and the CPU variant's recipe and
   post-processing);
2. downloads the pinned bundle and compares that hash with the
   `deps_inputs_hash` its `BUNDLE_MANIFEST.json` records;
3. on a mismatch, builds a bundle from the checkout with
   `containers/release/build-release.sh` (~3 h; version `0.0.0`) and caches it
   under the input hash, so further pushes with the same inputs reuse it;
4. hands the bundle to the build jobs, which install it with
   `install-diffrg-deps.sh --file` in a plain `ubuntu:24.04` container.

So a PR that changes dependencies is tested against bundles built from its own
inputs. Before merging it, cut a release with those inputs (see
`containers/release/README.md`) and bump `.github/deps-bundle-version`, so that
later runs download it instead of rebuilding. Fork PRs cannot build a bundle
(no cache writes); their dependency changes need a matching release first.

## Files

| File | Purpose |
|------|---------|
| `build-examples.sh` | Installs DiFfRG against the bundle at `$DiFfRG_BUNDLED_DIR` into `.ci/diffrg-install` and builds the current example CMake projects, with per-example logs. |
| `run-wolfram-checks.sh` | Runs the Wolfram checks on a host with `wolframscript`, FORM, FunKit and FormTracer, then builds the examples and runs the baseline regressions. |
| `wolfram-example-checks.sh` | Records Wolfram preflight, generator, and generated-flow-drift results. |
| `run-example-regressions.sh` | Runs selected built examples with short CI overrides and compares text outputs against `Examples/ci_baselines/`. |
| `compare-example-baseline.py` | Normalizes and compares or updates small text baselines for example regression outputs. |

The example and Wolfram jobs in `ci.yml` are currently disabled (`if: false`):
the examples are too slow for hosted runners, and the Wolfram job needs a
self-hosted runner with a Wolfram installation.

## Test-count badge (README)

The README shows a `tests N/M passing` badge (green when all pass, red otherwise).
GitHub doesn't expose the test count, so `ci.yml` publishes it to a Gist that
[shields.io](https://shields.io) renders. One-time setup:

1. **Create a public Gist** (gist.github.com) with a file named `diffrg-tests.json`
   (any placeholder content). Note its ID — the long hash in the Gist URL.
2. **Create a PAT** (classic) with **only** the `gist` scope, and add it as a repo
   secret named **`GIST_SECRET`** (Settings → Secrets and variables → Actions).
3. **Fill in the two placeholders:**
   - `.github/workflows/ci.yml` → `gistID: REPLACE_WITH_GIST_ID`
   - `README.md` badge URL → `REPLACE_WITH_GIST_OWNER` (the Gist owner's username)
     and `REPLACE_WITH_GIST_ID`.

The badge updates on every **push to `main`** (the `Update test-count badge` step,
which runs with `if: always()`). It shows `N/M passing` (green if all pass, red if
any fail), or red **`build failed`** if the library didn't compile — so a broken
build never leaves the badge stuck at a stale/placeholder value. PRs intentionally
skip the update — fork PRs can't read secrets — but PR runs still build and test.
The count comes from parsing ctest's `"<F> tests failed out of <T>"` summary line,
so it needs no extra tooling.

## Verifying the CI path locally

`containers/release/test-tarball.sh -f <tarball> -d ubuntu24.04` runs the same
install, library build and quick test suite in a clean `ubuntu:24.04` image.



---

## QG07 — satfra/DiFfRG / containers/release/README.md
- Repository: https://github.com/satfra/DiFfRG
- Branch: main
- Commit: c93b429393897f89f3411d66fc9e087f4beeff0a
- Retrieved: 2026-12-01
- README: containers/release/README.md
- Git blob SHA: 54553e8d7b7053032d66f42e53593751ca268c1a

### Full README

# Binary dependency releases

This directory builds, validates, and publishes the pre-built dependency
bundles that `install-diffrg-deps.sh` (repo root) installs for users: a
relocatable tarball of the full superbuild output (`bundled/`) attached to a
GitHub Release under a `deps-v<X.Y.Z>` tag.

CI builds and tests the library against these same bundles (see
`containers/ci/README.md`). A bundle force-bundles Boost/TBB/HDF5/SUNDIALS
(`-DBUILD_*=ON`), is compiled for the portable `x86-64-v3` ISA baseline
(`-DMARCH=x86-64-v3`), is built on Rocky 9 for a glibc 2.34 floor, and is
post-processed to be relocatable to any install prefix.

## Two equivalent build paths

Everything below can run **locally** (this walkthrough) or **on demand in CI**:
the `release-deps-linux` and `release-deps-macos` workflows
(`.github/workflows/`, `workflow_dispatch`) execute these same scripts on
GitHub runners, upload the tarball + sha256 + `.tested` stamp as a workflow
artifact, and can optionally attach everything to a **draft** release
`deps-v<version>` (input `draft_release`). Publishing is always manual: either
publish the draft in the Releases UI, or download the artifact into
`containers/release/dist/` and run `publish-release.sh`. The installers only
ever see *published* releases -- the GitHub API hides drafts -- so nothing is
user-visible until that manual step.

`dispatch-release-builds.sh -v <X.Y.Z> [-r <ref>] [-n]` triggers all five
variants at once into a single draft `deps-v<X.Y.Z>` (`-n` prints the `gh`
commands without running them).

## Release walkthrough

```bash
# 1. Build the tarball (in Docker; ~2-3h). Writes dist/diffrg-deps-<v>-linux-x86_64-v3-cpu.tar.zst
containers/release/build-release.sh -v 1.0.0

# 2. Validate on the distro matrix (Ubuntu 24.04, Debian 13, Fedora 41, Rocky 9):
#    install from the tarball, audit linkage, build the library, run the quick
#    test suite, and re-install at a second prefix (relocation test).
containers/release/test-tarball.sh -f containers/release/dist/diffrg-deps-1.0.0-linux-x86_64-v3-cpu.tar.zst

# 3. Tag deps-v1.0.0 and create the GitHub release with tarball + sha256 + manifest.
containers/release/publish-release.sh -v 1.0.0
```

Other variants take `-V <variant>` in `build-release.sh` and
`publish-release.sh` (which then adds them to the existing release), and their
flags in `test-tarball.sh` (`-g` for CUDA, `-m` for Open MPI). In CI the
`mpi` input of both Linux workflows selects the `-openmpi` variant.

## Versioning

Bundle versions are their own `deps-vX.Y.Z` counter, independent of the DiFfRG
version (one bundle serves many DiFfRG commits; the manifest inside records the
exact git SHA it was built from). Bump the patch level for a rebuild, minor for
a dependency version bump, major for a deal.II/Boost/Kokkos major change.

The manifest also records `deps_inputs_hash` (`deps-inputs-hash.sh`), the hash
of everything that variant is built from. CI uses the release pinned in
`.github/deps-bundle-version` while that hash matches the checkout, and builds
its own bundle otherwise -- so after publishing a bundle for new dependency
inputs, bump the pin.

`install_diffrg.sh` uses the same hash to choose a bundle: for the selected
release tag (or `main`) it computes `deps-inputs-hash.sh` from a sparse clone
and installs the newest `deps-v*` whose manifest matches, reading the manifest
from the first 256 KB of the tarball (it must stay the archive's second
entry). A tag with no matching bundle is refused, so publish the bundle before
tagging a release that changes the dependency inputs.

## What makes the tarball relocatable

Built at the canonical prefix `/opt/diffrg`, then post-processed
(`postprocess-bundle.sh`):

- every shared library gets `RUNPATH=$ORIGIN:$ORIGIN/../lib:$ORIGIN/../lib64`,
  so no binary patching is needed at install time (the superbuild pins
  `CMAKE_INSTALL_LIBDIR=lib` for a flat `lib/`; the lib64 leg and the scripts'
  lib64 handling are kept defensively for unforeseen layouts);
- deal.II's exported absolute system-library paths (`/usr/lib64/libz.so`, ...)
  are rewritten to plain `-l` flags so any distro's linker resolves them;
- the pin file `DiFfRG_bundled_config.cmake` is generated
  `${CMAKE_CURRENT_LIST_DIR}`-relative by the superbuild itself when all
  dependencies are bundled;
- the installer rewrites the remaining `/opt/diffrg` text occurrences (CMake
  configs, pkg-config files) to the user's prefix, and points deal.II's recorded
  compilers at the host toolchain.

Hard audits run before a tarball is produced: an ISA guard (no AVX-512
anywhere, AVX present in the heavyweight libraries -- catches both a
`-march=native` leak and dead `-march` plumbing), symbol-version caps
(`GLIBC_ <= 2.34`, el9 `GLIBCXX`/`CXXABI` baselines), a build-path leak scan,
and a linkage audit in a bare runtime container without any of the bundled
libraries' dev packages.

## Variants

The full set is `cpu` and `cuda12`, each also as an Open MPI build
(`cpu-openmpi`, `cuda12-openmpi`), plus the experimental macOS build.

- **cpu** (`linux-x86_64-v3-cpu`): the baseline, described above.
- **cuda12** (`linux-x86_64-v3-cuda12`, `build-release.sh -V ...`): CUDA-enabled
  Kokkos at the sm_70/Volta floor -- Kokkos allows exactly one CUDA arch per
  build, and sm_70 embeds compute_70 PTX so every newer GPU runs the bundle's
  own kernels via JIT (cached after first launch); libDiFfRG and applications
  compile for the local GPU through `DiFfRG_CUDA_ARCH`. Consumers need the CUDA 12 toolkit anyway (their
  apps compile device code), so the bundle resolves the host's libcudart. The
  host compiler must be **GCC 12 or >= 14** (never 13: nvcc's frontend
  miscompiles GCC 13's libstdc++ in C++20 mode -- the `iterator_traits<char*>`
  bug; both 12 and 14 are validated). On gcc-13 distros install g++-14 and run
  the installer with `CXX=g++-14`. The deal.II nvcc-wrapper shim ships in
  `bundled/bin` and self-relocates. The CPU bundles have no such constraint:
  any C++20 compiler, GCC >= 12, works.
  GPU-executed validation needs a GPU host: `test-tarball.sh -g` (uses the
  `*-cuda` test images; CI does build-only).
- **openmpi** (`<cpu|cuda12>-openmpi`, `build-release.sh -V linux-x86_64-v3-cpu-openmpi`):
  the superbuild's `MPI=ON` configuration -- MPI-enabled deal.II and SUNDIALS
  plus PETSc with hypre and MUMPS -- linked against EL9's Open MPI 4.1. Open
  MPI itself is not bundled: consumers compile with the host's `mpicc` anyway,
  and need Open MPI's development package (`libopenmpi-dev openmpi-bin`,
  `openmpi-devel` + `module load mpi/openmpi-x86_64`, `openmpi`). Every Open
  MPI library the bundle links (`libmpi`, `libmpi_mpifh`, `libmpi_usempif08`,
  `libmpi_usempi_ignore_tkr`) keeps soname `.40` from 4.x through 5.x, so 4.1
  is the floor and newer hosts work; a hard audit rejects any other Open MPI
  library (`libmpi_cxx`, `libopen-pal`, ...), which is renamed or gone on one
  side. Open MPI keeps the C ABI from 4.x to 5.0, but PETSc's `petscsys.h`
  refuses any newer Open MPI major at compile time; postprocessing removes
  exactly that check (a host *older* than the build's 4.1.1 is still refused).
  EL9's 4.1 wrappers are also stripped of the MPI-2 C++ bindings
  (`-lmpi_cxx`, which Open MPI 5 dropped) before the superbuild sees them.
  Two deal.II patches matter here (`patches/`): `mumps-parmetis` makes
  deal.II's MUMPS interface list ParMETIS and the Fortran runtime after
  PETSc's *static* MUMPS archives (Debian/Ubuntu link `--as-needed` and fail
  otherwise), and `vector-pool-teardown` stops a PETSc run from segfaulting
  at exit after `DiFfRG::Init()`. The installer rewrites the recorded `/usr/lib64/openmpi` paths to the
  host's Open MPI, and a library build picks MPI up from the bundle's pin file
  without `-DMPI=ON`. Other MPIs (Intel MPI, Cray MPICH, MVAPICH -- i.e. most
  clusters with a fabric- and Slurm-integrated site MPI) are ABI-incompatible
  and stay a source build (the wizard's self-build path with MPI on).
  Validate with `test-tarball.sh -m` (adds `-g` for the CUDA one): the distro
  matrix covers Open MPI 4.1 (Ubuntu 24.04, Rocky 9) and 5.x (Debian 13,
  Fedora 41), and ctest includes the multi-rank `mpi`-labelled tests.
- **macOS arm64** (`macos-arm64-cpu.sh`): experimental, see above; no `-march`
  pinning needed (all M-series share Apple clang's arm64 baseline).

