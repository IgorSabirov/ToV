# 04_QUANTUM_GEOMETRY — README corpus

Retrieval date: 2026-12-01
Scope: repository README files only. No Wiki, documentation pages, papers, source code, or other files are included or substituted.
Inventory basis: ToV computational donor inventory, QG01–QG07. Internal ToV implementations excluded.

## Collection manifest

| ID | Donor | Branch / version | README status |
|---|---|---|---|
| QG01 | qg-cpt-marseille/sl2cfoam-next | master | README_RETRIEVED |
| QG02 | ThiagoLMGuedes/Canonical_LQG | main | NO_README_IN_REPOSITORY |
| QG03 | Quantum-Cosmos-Lab/Ising-spin-networks | main | README_RETRIEVED |
| QG04 | Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks | main | README_RETRIEVED |
| QG05 | Zenodo: piecewise-flat QG archive | DOI 10.5281/zenodo.23547326 | NON_GITHUB_ARCHIVE |
| QG06 | hilbert6/hilbert6 | main | README_RETRIEVED |
| QG07 | satfra/DiFfRG | main | README_RETRIEVED |

---

## QG01 — qg-cpt-marseille/sl2cfoam-next

- Source: https://github.com/qg-cpt-marseille/sl2cfoam-next/blob/master/README.md
- Branch / version: master
- README file: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED

# SL2Cfoam-next

*A high performance code for EPRL spin foam amplitudes*

**SL2Cfoam-next** is a library for computing spin foam amplitudes of covariant Loop Quantum Gravity. The library is optimized for computing the Lorentzian EPRL vertex amplitude [Engle et al., 2008] for all possible boundary intertwiners at fixed boundary spins. The amplitudes are stored in 5-dimensional arrays of double-precision numbers and can be manipulated using the provided C bindings or a convenient Julia module.

## Quickstart
To start computing spin foam amplitudes immediately, follow the new [quickstart guide](https://github.com/qg-cpt-marseille/sl2cfoam-next/blob/b0ac46961e10db551753586f1fa8aa0a9377b91b/QUICKSTART.md).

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

## QG02 — ThiagoLMGuedes/Canonical_LQG

- Source: https://github.com/ThiagoLMGuedes/Canonical_LQG
- Branch / version: main
- README file: README absent
- Retrieved: 2026-12-01
- Status: NO_README_IN_REPOSITORY

No README.md, README.rst, or README file exists in the repository tree (recursive tree inspected). No documentation substituted.

---

## QG03 — Quantum-Cosmos-Lab/Ising-spin-networks

- Source: https://github.com/Quantum-Cosmos-Lab/Ising-spin-networks/blob/main/README.md
- Branch / version: main
- README file: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED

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

## QG04 — Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks

- Source: https://github.com/Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks/blob/main/README.md
- Branch / version: main
- README file: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED

# Tensor network representation of Ising spin networks

This repository contains materials related to the article: G. Czelusta, J. Mielczarek, From $SU(2)$ holonomies to holographic duality via tensor networks, [arXiv:2410.18812](https://arxiv.org/pdf/2410.18812)
- **BlocksDefinitions.py** - explicit definitions of the operators $A, B, C, D, E, A', B'$ in the PennyLane framework
- **BlocksTests.ipynb** - tests of agreement between circuits and analitically obtained tensors
- **Functions.py** - additional functions
- **Pentagram.ipynb** - example of construction and transfer of spin network as a quantum circuit
- **BulkBoundaryMap.ipynb** - example of application our method to computations in the bulk-boundary map framework

---

## QG05 — Zenodo: piecewise-flat QG archive

- Source: https://doi.org/10.5281/zenodo.23547326
- Branch / version: DOI 10.5281/zenodo.23547326
- README file: not applicable
- Retrieved: 2026-12-01
- Status: NON_GITHUB_ARCHIVE

This donor is a Zenodo source archive, not a GitHub repository. There is no GitHub README to collect. No README from another project, paper, or documentation substituted.

---

## QG06 — hilbert6/hilbert6

- Source: https://github.com/hilbert6/hilbert6/blob/main/README.md
- Branch / version: main
- README file: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED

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

## QG07 — satfra/DiFfRG

- Source: https://github.com/satfra/DiFfRG/blob/main/README.md
- Branch / version: main
- README file: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED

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

DiFfRG is distributed under the GNU General Public License v3 or later (see [LICENSE](https://github.com/satfra/DiFfRG/blob/c93b429393897f89f3411d66fc9e087f4beeff0a/LICENSE)), with an additional permission for linking against NVIDIA CUDA (see [LICENSE.exceptions](https://github.com/satfra/DiFfRG/blob/c93b429393897f89f3411d66fc9e087f4beeff0a/LICENSE.exceptions)). Changes between versions are listed in [CHANGELOG.md](https://github.com/satfra/DiFfRG/blob/c93b429393897f89f3411d66fc9e087f4beeff0a/CHANGELOG.md).

DiFfRG builds on [deal.II](https://www.dealii.org/) (finite elements), [Kokkos](https://github.com/kokkos/kokkos) (CPU/GPU parallelism), [SUNDIALS](https://computing.llnl.gov/projects/sundials) (implicit time stepping), [Boost](https://www.boost.org/) (explicit time stepping, math), [autodiff](https://github.com/autodiff/autodiff) (Jacobians), [Eigen](https://eigen.tuxfamily.org/), [HDF5](https://www.hdfgroup.org/solutions/hdf5/), [spdlog](https://github.com/gabime/spdlog) and [Catch2](https://github.com/catchorg/Catch2).

