# 01 — Spatial donors (S)

Primary-source README collection. Text is reproduced verbatim from upstream files; metadata is added outside the source text.


---

## S01 — YaHMC

- Repository: https://github.com/mrlhansen/YaHMC
- Branch: `master`
- Commit: `3116679b34834fda03e87e0516666be482fd3bbc`
- Retrieved: 2026-12-01
- README path: `README.md`
- README source: https://github.com/mrlhansen/YaHMC/blob/master/README.md
- SHA-256: pending local byte-level verification
- ToV mapping from source register: Q01
- Listed computational role: SU(N), HMC, Wilson flow, Polyakov loops

### Full README (README.md)

# YaHMC simulation code
**YaHMC** is a code for numerical simulations of SU(N) gauge theories with fermions in different representations. The main features of the code include:

* 4-dimensional parallelization with MPI and/or OpenMP
* Wilson-Clover fermions and Symanzik gauge action
* Minimal norm integrators (2nd and 4th order)
* Even-odd and mass preconditioned actions
* Rational approximations for single flavours
* Supported inverters
  * BiCGstab
  * CG with multishift support
  * MINRES
* Supported fermion representations
  * Fundamental
  * Two-index symmetric
  * Two-index antisymmetric
  * Adjoint
* Supported boundary conditions
  * Periodic
  * Open
  * SF
* Default observables
  * Wilson flow
  * Meson two-point functions
  * Polyakov loops

## Usage
The code has several compile flags in *programs/Makefile* that determine the simulated model. In this file it is possible to specify the number of colors, the fermion representation, the use of even/odd preconditioning, the use of clover improvement, the type of boundary conditions, the use of MPI parallelization, and the use of OpenMP. The main simulation program accepts two options:

```sh
./hmc -i config_file -o log_file
```

When running the program without any options, the configuration will be read from *hmc.cfg* and the log is written to *stdout*. The table below describes the possible settings in the configuration file, but in some cases additional knowledge of the code might be necessary to fully understand the consequences of the variables, especially in relation to the integration scheme and the action.

| Section       | Variable     | Description |
| ------------- | ------------ | ----------- |
| lattice       | dim_t        | Global dimension of lattice in the T direction. |
| lattice       | dim_x        | Global dimension of lattice in the X direction. |
| lattice       | dim_y        | Global dimension of lattice in the Y direction. |
| lattice       | dim_z        | Global dimension of lattice in the Z direction. |
| parallel      | threads      | Number of threads used for OpenMP parallelization. A value of 0 means that the default number of threads will be used. Ignored when OpenMP is disabled. |
| parallel      | np_t         | Number of MPI processes in the T direction. Ignored when MPI is disabled. |
| parallel      | np_x         | Number of MPI processes in the X direction. Ignored when MPI is disabled. |
| parallel      | np_y         | Number of MPI processes in the Y direction. Ignored when MPI is disabled. |
| parallel      | np_z         | Number of MPI processes in the Z direction. Ignored when MPI is disabled. |
| log           | level        | Specifies the amount of information written to the log file (higher number means more information). |
| rand          | seed         | Seed for the random generator. A value of 0 means that a random seed is chosen automatically. |
| cnfg          | dir          | Directory where the configurations should be saved. |
| cnfg          | prefix       | Prefix used for the configuration file names. |
| cnfg          | freq         | Specifies how often the configurations should be saved. A value of 0 means never. |
| cnfg          | start        | Starting configuration for the gauge field. Either `random` or a `unit` or the filename of an existing configuration to load. |
| cnfg          | last         | Number of configurations generated before the program exits. |
| clover        | csw          | Improvement coefficient for the clover term. Ignored when clover term is disabled. |
| clover        | cf           | Improvement coefficient used in the Dirac operator for Open and SF boundary conditions. Only used when clover improvement is enabled. |
| traj          | length       | Trajectory length for each configuration. |
| observables   | plaq_freq    | Specifies how often the Plaquette should be measured. A value of 0 means never. |
| observables   | poly_freq    | Specifies how often the Polyakov loops should be measured. A value of 0 means never. |
| observables   | mes_freq     | Specifies how often the meson two-point functions should be measured. A value of 0 means never. |
| observables   | mes_hits     | Number of sources used for calculating the meson two-point functions. |
| observables   | mes_prec     | Precision used for inverting the propagator when calculating the meson two-point functions. |
| observables   | mes_mass     | Mass used for the propagator when calculating the meson two-point functions. |
| observables   | mes_method   | Use either point sources (2) or stochastic Z2 semwall sources (1) when calculating the meson two-point functions. |


### Action
The action and the integrator structure is also defined in the configurationf file. Below is an example with a two-level integration scheme where the gauge is being integrated on the inner level and the fermions on the outer level. The code is currently written such that the gauge must be integrated on level 0 and the fermions on level 1 or higher.

```
[integrator]
level = 0
type = o2mn
steps = 1

[integrator]
level = 1
type = o2mn
steps = 10

[monomial]
level = 0
type = gauge
beta = 5.6
c0 = 1.0

[monomial]
level = 1
type = hmc
mass = -0.750
dm = 0
prec = 1e-14
mre_past = 5
```

#### Integrator
The integrator section has the following variables.

| Variable     | Description |
| ------------ | ----------- |
| level        | Integrator level with 0 being the inner most level. |
| type         | Options are `o2lf` for leapfrog and `o2mn` and `o4mn` for the 2nd and 4th order minimal norm integrators. |
| steps        | Number of integration steps. |


#### Monomials
The `gauge` monomial has the following variables.

| Variable     | Description                               |
| ------------ | ----------------------------------------- |
| type         | Monomial type `gauge`.                    |
| level        | Integrator level for this monomial.       |
| beta         | Bare coupling for the gauge field.        |
| c0           | Parameter for the improved gauge action.  |

The `hmc` monomial simulates two mass degenerate fermions.

| Variable     | Description                                                  |
| ------------ | ------------------------------------------------------------ |
| type         | Monomial type `hmc`.                                         |
| level        | Integrator level for this monomial.                          |
| mass         | Bare mass for the fermion doublet.                           |
| dm           | Mass shift when combined with the `hasenbusch` monomial.     |
| prec         | Inverter precision.                                          |
| mre_past     | Number of past solutions used in the MRE algorithm.          |

The `hasenbusch` monomial is used in combination with the `hmc` monomial as a way to precondition the action.

| Variable     | Description                               |
| ------------ | ----------------------------------------- |
| type         | Monomial type `hasenbusch`.               |
| level        | Integrator level for this monomial.       |
| mass         | Bare mass for the fermion doublet.        |
| dm           | Mass shift for the `hmc` monomial.        |
| prec         | Inverter precision.                       |


The `rhmc` monomial simulates a single fermion using rational approximations.

| Variable     | Description                               |
| ------------ | ----------------------------------------- |
| type         | Monomial type `rhmc`.                     |
| level        | Integrator level for this monomial.       |
| mass         | Bare mass for the fermion.                |
| prec         | Inverter precision.                       |
| rprec        | Precision for the rational approximation. |


## Comments
The following things might be useful to know before using the simulation code.

* Mixing OpenMP and MPI does not yield the desired performance. When running simulations on a single node, the use of OpenMP works well, but when using multiple nodes, it is recommended to use MPI only, as this gives a significantly higher performance.
* The code is not optimised when using real representations (such as the Adjoint representation). Even when the representation is real, the matrices in the Dirac operator are complex (but with the imaginary part being zero).
* It is possible to run some check routines by adding the `--run-checks` argument to the main simulation program. The program exits when the checks have finished.
* All inverter precisions are specified in terms of the squared relative error, hence the maximal precision is around 1e-30.
* When using SF boundary conditions, in the configuration file, the time direction should be T+2 to accommodate the boundary time slice.


## Disclaimer
The code is provided "as-is" without warranty of any kind. Under no circumstance does the author guarantee that the code produce useful or even correct results. However, if you discover a bug in the code, feel free to report it.



---

## S02 — MILC QCD

- Repository: https://github.com/milc-qcd/milc_qcd
- Branch: `develop`
- Commit: `551dc47950876bda2ff784dde86eff0d861b6997`
- Retrieved: 2026-12-01
- README path: `README.md`
- README source: https://github.com/milc-qcd/milc_qcd/blob/develop/README.md
- SHA-256: pending local byte-level verification
- ToV mapping from source register: Q01/Q09
- Listed computational role: SU(3), static potential, hvy_qpot, string_break

### Full README (README.md)

milc_qcd
========

MILC collaboration code for lattice QCD calculations

The MILC Code is a body of high performance research software written
in C (with some C++) for doing SU(3) lattice gauge theory on high
performance computers as well as single-processor workstations.  A
wide variety of applications are included.  See NEWS for recent
important changes.



---

## S03 — HiRep

- Repository: https://github.com/claudiopica/HiRep
- Branch: `master`
- Commit: `57bac424dec078bbccb0d3eeb7e32a027d023685`
- Retrieved: 2026-12-01
- README path: `README.md`
- README source: https://github.com/claudiopica/HiRep/blob/master/README.md
- SHA-256: pending local byte-level verification
- ToV mapping from source register: Q01
- Listed computational role: SU(N), StaticPotential, PureGauge, WilsonFlow

### Full README (README.md)

This repository contains the HiRep simulation code.

![https://github.com/claudiopica/HiRep/actions?workflow=no-mpi](https://github.com/claudiopica/HiRep/workflows/no-mpi/badge.svg)
![https://github.com/claudiopica/HiRep/actions?workflow=mpi](https://github.com/claudiopica/HiRep/workflows/mpi/badge.svg)


---

## S04 — SIMULATeQCD

- Repository: https://github.com/LatticeQCD/SIMULATeQCD
- Branch: `main`
- Commit: `bc769586ab118c314b594d5963f7a2ac188949e3`
- Retrieved: 2026-12-01
- README path: `README.md`
- README source: https://github.com/LatticeQCD/SIMULATeQCD/blob/main/README.md
- SHA-256: pending local byte-level verification
- ToV mapping from source register: Q01
- Listed computational role: Parallel/GPU QCD calculations

### Full README (README.md)

# SIMULATeQCD


[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://latticeqcd.github.io/SIMULATeQCD)
[![Maintenance](https://img.shields.io/badge/Maintained%3F-yes-green.svg)](https://github.com/LatticeQCD/SIMULATeQCD/commits/main)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.7994982.svg)](https://doi.org/10.5281/zenodo.7994982)



*a SImple MUlti-GPU LATtice code for QCD calculations*


SIMULATeQCD is a multi-GPU Lattice QCD framework that makes it easy for physicists to implement lattice QCD formulas while still providing
competitive performance. 

## How to Build 

We highly recommend you [compile manually](#compile-manually). 
This README attempts to give a succinct overview of how to build and use SIMULATeQCD. If you run into problems building, first
please have a look at the [Getting Started](https://latticeqcd.github.io/SIMULATeQCD/01_gettingStarted/gettingStarted.html) section of the **[documentation](https://latticeqcd.github.io/SIMULATeQCD)**.

### Download SIMULATeQCD

You will need to install [`git-lfs`](https://git-lfs.github.com/) before continuing or you will need to use a git client which natively supports it.
This is needed for downloading configurations used in the unit tests. Then run 
```shell
git clone https://github.com/LatticeQCD/SIMULATeQCD.git -b v1.2.0
```

### Compile Manually

The following software is required to manually compile SIMULATeQCD:

- `cmake` (Some versions have the "--phtread" compiler bug. Versions that definitely work are [3.14.6](https://gitlab.kitware.com/cmake/cmake/tree/v3.14.6) or [3.19.2](https://gitlab.kitware.com/cmake/cmake/-/tree/v3.19.2?ref_type=tags).)
- `C++` compiler with `C++17` support.
- `MPI` (e.g. `openmpi-4.0.4`).
- `CUDA Toolkit` version 11+. 
- `pip install -r requirements.txt` to build the documentation.

To setup the compilation, create a folder outside of the code directory (e.g. `../buildSIMULATeQCD/`) and **from there** call the following example script: 
```shell
cmake ../SIMULATeQCD/ \
-DARCHITECTURE="80" \
-DUSE_GPU_AWARE_MPI=ON \
-DUSE_GPU_P2P=ON \
```
Here, it is assumed that your source code folder is called `SIMULATeQCD`. 
You can set the path to CUDA by setting the `cmake` parameter `-DCUDA_TOOLKIT_ROOT_DIR:PATH`.
`-DARCHITECTURE` sets the GPU architecture (i.e. [compute capability](https://en.wikipedia.org/wiki/CUDA#GPUs_supported) version without the decimal point). For example use "70" for Volta or "80" for Ampere.
Inside the build folder, you can now begin to use `make` to compile your executables, e.g.
```shell
make NameOfExecutable
```
If you would like to speed up the compiling process, add the option `-j`, which will compile in parallel using all available CPU threads. You can also specify the number of threads manually using, for example, `-j 4`.

Popular production-ready executables are:
```Shell
rhmc             # generate HISQ configurations
generateQuenched # generate quenched gauge configurations using HB and OR
gradientFlow     # Apply Wilson/Zeuthen flow and measure various observables
gaugeFixing      # Gauge fixing
```
Example parameter files for the above executables can be found in `parameter/applications/`.
In the [documentation](https://latticeqcd.github.io/SIMULATeQCD/03_applications/applications.html) you will find more information on how to execute these programs.

## Example: Plaquette action computation

Here we showcase a snippet of code. It is not important that you understand all details: We just
want to emphasize that these two blocks are roughly all that is required to compute the plaquette
at every site for every orientation. These blocks take care of periodic BCs, GPU parallelization,
and communication between neighboring GPUs behind the scenes.
See this [Full code example](https://github.com/LatticeQCD/SIMULATeQCD/blob/main/src/examples/main_plaquette.cu)
for a more detailed understanding.

```C++
template<class floatT, bool onDevice, size_t HaloDepth>
struct CalcPlaq {
  SU3Accessor<floatT> gaugeAccessor;
  CalcPlaq(Gaugefield<floatT,onDevice,HaloDepth> &gauge) : gaugeAccessor(gauge.getAccessor()){}
  __device__ __host__ floatT operator()(gSite site) {
    floatT result = 0;
    for (int nu = 1; nu < 4; nu++) {
      for (int mu = 0; mu < nu; mu++) {
        result += tr_d(gaugeAccessor.template getLinkPath<All, HaloDepth>(site, mu, nu, Back(mu), Back(nu)));
      }
    }
    return result;
  }
};

(... main ...)
gauge.updateAll()
latticeContainer.template iterateOverBulk<All, HaloDepth>(CalcPlaq<floatT, HaloDepth>(gauge))
latticeContainer.reduce(plaq, elems);
```


## Documentation

Please check out [the documentation](https://latticeqcd.github.io/SIMULATeQCD) to learn how to use SIMULATeQCD in detail,
including how to make contributions, details for installation, and to see what kinds of modules and applications are
already available.

## Getting help and bug report
Open an [issue](https://github.com/LatticeQCD/SIMULATeQCD/issues), if...
- you have troubles compiling/running the code.
- you have questions on how to implement your own routine.
- you have found a bug.
- you have a feature request.

If none of the above cases apply, you may also send an email to 
clarke(dot)davida(at)gmail.com.


## Contributors

[L. Mazur](https://github.com/lukas-mazur), 
[S. Ali](https://github.com/Sajidali1031), 
[L. Altenkort](https://github.com/luhuhis), 
[D. Bollweg](https://github.com/dbollweg), 
[D. A. Clarke](https://github.com/clarkedavida), 
[G. Curell](https://github.com/grantcurell/),
[H. Dick](https://github.com/redweasel),
[J. Goswami](https://github.com/jishnuxx),
[C. Hoying](https://github.com/goracle),
[O. Kaczmarek](https://github.com/olaf-kaczmarek),
[J. Kim](https://github.com/kimjangho1120),
[R. Larsen](https://github.com/RasmusNL),
[M. Neumann](https://github.com/mneumann177),
[M. Rodekamp](https://github.com/Marcel-Rodekamp), 
[H. Sandmeyer](https://github.com/hsandmeyer), 
[C. Schmidt](https://github.com/schmidt74), 
[P. Scior](https://github.com/philomat), 
[H.-T. Shu](https://github.com/haitaoshu)

## Citing SIMULATeQCD

If you are using this code in your research please cite:

- *L. Mazur, Topological aspects in lattice QCD, Ph.D. thesis, Bielefeld University (2021), [https://doi.org/10.4119/unibi/2956493](https://doi.org/10.4119/unibi/2956493)*
- *L. Mazur, D.Bollweg, D. A. Clarke, L. Altenkort et al., SIMULATeQCD: A simple multi-GPU lattice code for QCD calculations, [https://arxiv.org/abs/2306.01098](https://doi.org/10.1016/j.cpc.2024.109164)*

## Status as of 18/08/2026

Testing on the Bielefeld cluster, `make -j4 everything` compiles in about 110 minutes.
There appears to be no compilation errors. All tests of the `runTest*` suite pass.

## Acknowledgments
- This work was supported by the U.S. Department of Energy, Office of Science within the framework of Scientific Discovery through Advance Computing (SciDAC).
- We acknowledge support by the Deutsche Forschungsgemeinschaft (DFG, German Research Foundation) through the CRC-TR 211
'Strong-interaction matter under extreme conditions'– project number 315477589 – TRR 211.
- This work was partly performed in the framework of the PUNCH4NFDI consortium supported by DFG fund "NFDI 39/1", Germany.
- We would also like to acknowedge enlightening technical discussions with the ILDG team, in particular H. Simma.
- The authors gratefully acknowledge computing time provided to them on the high-performance computers Noctua2 at the NHR Center PC2. These are funded by the Federal Ministry of Education and Research and the state governments participating on the basis of the resolutions of the GWK for the national highperformance computing at universities (www.nhr-verein.de/unsere-partner).



---

## S06 — 2d-CDT

- Repository: https://github.com/JorenB/2d-cdt
- Branch: `main`
- Commit: `412d0b887532c46e4445581b1a2bd509f65aaaec`
- Retrieved: 2026-12-01
- README path: `README.md`
- README source: https://github.com/JorenB/2d-cdt/blob/main/README.md
- SHA-256: pending local byte-level verification
- ToV mapping from source register: dimension control
- Listed computational role: Dynamic geometry 1+1

### Full README (README.md)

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

## S07 — 3d-CDT

- Repository: https://github.com/JorenB/3d-cdt
- Branch: `main`
- Commit: `5720c0b98d809b35974d5c6fe067a828fe6b1267`
- Retrieved: 2026-12-01
- README path: `README.md`
- README source: https://github.com/JorenB/3d-cdt/blob/main/README.md
- SHA-256: pending local byte-level verification
- ToV mapping from source register: Q03/Q04
- Listed computational role: Dynamic geometry 2+1

### Full README (README.md)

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

## S08 — IsingCauset

- Repository: https://github.com/LisaGlaser/IsingCauset
- Branch: `master`
- Commit: `ebcca8bfd06ff61c11b8b84cc4abe9eb5a7dea17`
- Retrieved: 2026-12-01
- README path: `README`
- README source: https://github.com/LisaGlaser/IsingCauset/blob/master/README
- SHA-256: pending local byte-level verification
- ToV mapping from source register: matter/geometry
- Listed computational role: Spin dynamics with causal order

### Full README (README)

Requirements:
  CPU which supports AVX2 (Haswell or beyond)
   > Check with 'cat /proc/cpuinfo | grep avx2'
  g++ version 4.8.1 or greater
   > Check with 'g++ -v'
  Assembler version 2.24 or greater
   > Check with 'as --version'
  GSL version 1.13 or greater
   > Check with 'rpm -qa gsl' (RedHat) or 'apt-cache policy gsl' (Debian/Ubuntu)
  Boost version 1.55.0 or greater
   > Check with 'cat /usr/include/boost/version.hpp'

Install FastMath:
   > tar -zxvf fastmath.tar.gz -C /home/$USER/projects/fastmath
   > cd /home/$USER/projects/fastmath
   > sh ./bootstrap.sh
   > ./configure --prefix=/home/$USER/release/fastmath
   > make
   > make install

Install This Package:
   > ./install --with-fastmath=/home/$USER/release --with-platform=$HOSTNAME

Run This Package:
   > ./bin/Evolution_$HOSTNAME -h
   > ./test



---

## S09 — PointForge

- Repository: https://github.com/abstern/pointforge
- Branch: `master`
- Commit: `254502803d57cfe8467b72a4a85a455c719d6aaf`
- Retrieved: 2026-12-01
- README path: `README.md`
- README source: https://github.com/abstern/pointforge/blob/master/README.md
- SHA-256: pending local byte-level verification
- ToV mapping from source register: independent geometric length
- Listed computational role: Connes spectral distance

### Full README (README.md)

# Resource usage indication example: S2

On an ordinary desktop computer (Intel Core i5-4590S, 8GB RAM), state
generation is very much feasible (<6h / state) at Lambda = 16,
i.e. with matrices of size 612 and an operator space PAP consisting of
the spherical harmonics up to l = 33.

Distance calculation with the 'SCS' algorithm uses significant amounts
of memory, however: a single thread in dimension 312 (Lambda = 12)
uses around 7 GB, which limits feasibility of higher-precision graph
generation on typical desktop systems.



---

## S05 — Lattice QED Schwinger

- Listed repository: https://github.com/samuel-gythia/lattice-qed-schwinger-model
- Retrieval date: 2026-12-01
- Status: REPOSITORY_NOT_FOUND (GitHub API returned HTTP 404)
- README: README_NOT_FOUND — repository could not be resolved at the supplied URL. This is not evidence that the project or code does not exist elsewhere.
- Listed role: pair production and dynamical string breaking
- ToV mapping: Q01


---

## S10 — Area-Regge-Calculus

- Repository: https://github.com/sethkasante/Area-Regge-Calculus
- Branch: `master`
- Retrieval date: 2026-12-01
- Root README: not present in root directory listing.
- Status: README_NOT_FOUND_AT_REPOSITORY_ROOT; recursive search remains pending.
- Listed role: area variables and Pachner moves
- ToV mapping: discrete geometry dynamics


---

### Additional root README — MILC QCD (README)

- Repository: https://github.com/milc-qcd/milc_qcd
- Branch: `develop`
- Commit: `551dc47950876bda2ff784dde86eff0d861b6997`
- Retrieved: 2026-12-01
- README path: `README`
- README source: https://github.com/milc-qcd/milc_qcd/blob/develop/README
- Git blob SHA: `3df5e4fb5a1835077dbcd54162e3cfd77e1429e9`
- SHA-256: pending local byte-level verification

#### Full README (README)

````text
                          MILC Version 7

This code was developed by the MILC collaboration for simulations of
SU3 lattice gauge theory on MIMD parallel machines.  This code is
publicly available for research purposes.  Publications of work
done using this code or derivatives of this code should acknowledge
this use.  Development of this code was supported in part by grants
from the US Department of Energy and National Science Foundation.
Use this code at your own risk.

Since this is our working code, it is continually in a state of
development.  We will informally support the code as best we can by
answering questions and fixing bugs.  We will be very grateful for
reports of problems and suggestions for improvements.  These may be
sent to 

   detar@physics.utah.edu.

      or 

   doug@klingon.physics.arizona.edu 


Target architectures:

Currently code is supposed to run on:
1. Any scalar machine ("vanilla" version)
2. Linux/Unix switched clusters via MPI
3. MPP GigE mesh architectures

Overview of the code:

Each "application", or major variant of the code, has its own
directory.  For example, the ks_imp_dyn applications directory,
contains code for simulating full QCD in the staggered fermion scheme.
The compilation requires code from the "libraries", "generic", and
"generic_ks" directories, as well as the "ks_dynamical" directory
itself.  All applications share the "libraries" directory containing
low-level stuff, and the "generic" directory containing high level
stuff that is more or less independent of the physics.  The various
staggered fermion applications share the "generic_ks" directory.
Examples of "generic" code are the random number routines, the lattice
layout routines, routines to evaluate the plaquette or Polyakov loop,
etc.  Of the shared code, only the libraries must be built separately
before building any application code.  Code in the various generic
directories is compiled automatically as needed, and should not be
compiled separately.

doc:  More detailed documentation of the code

libraries:	Low level routines and include files
	
	complex.h:	Definitions and macros for complex numbers
	su3.h		Definitions and macros for SU(3)
	complex.1.a 	Routines for complex numbers (single precision)
	complex.2.a 	Routines for complex numbers (double precision)
	su3.1.a		Routines for SU(3) operations (single precision)
	su3.2.a		Routines for SU(3) operations (double precision)

include:   Header files required by the code

generic: High level code for generic SU(3) simulation. The other
	directories, which are for real applications, should use 
	the routines in this directory where possible, otherwise 
	copy routines from this directory and modify them or write 
	new routines.

generic_ks:     High level code shared by staggered fermion applications.

generic_wilson:   High level code shared by Wilson fermion applications.


The remaining directories are "applications" directories.  Most of the
application code can be built in various ways, depending on the
requirements of the project.  For example, the ks_imp_dyn directory
contains code for simulating full QCD in the staggered fermion scheme.
This code can be built to use the "R", "phi", and hybrid Monte Carlo
algorithms, and may also include measurements of the hadron spectrum.
These variants are obtained by selecting the appropriate compilation
target, as indicated in the application Make_template file.

arb_overlap
       Computes eigenvalues and eigenvectors of the overlap operator.

clover_dynamical
	Simulations with improved dynamical Wilson fermions.  Variants
	include the "R", "phi" and hybrid Monte Carlo updating
	algorithms.  Measurements include plaquette, Polyakof loop,
	psi-bar-psi and fermion energy and pressure.  Optional
	measurements include hadron spectrum, screening spectrum,
	axial current quark mass, and Landau gauge quark propagators.

clover_invert2
        Calculation of meson and baryon propagators with improved
        Wilson fermions or naive Dirac fermions.

ext_src
	Utility for extracting an extended source from a propagator file.

file_utilities
       A variety of utilities for converting lattice file formats, running
       a checksum of a gauge file, and  comparing some binary files.

gauge_utilities
        A variety of utilities for manipulating the gauge field, including
        coordinate translations, gauge fixing, and boundary twists.

gluon_prop
        Calculation of the gluon propagator in a specific gauge and
        the nonperturbative renormalization of the vector and axial
        vector current.

hvy_qpot
       Measures static quark potential as a function of separation.
       Also a variety of Wilson loops.

ks_eigen
	Eigenvalues of the staggered Dirac operator.

ks_imp_dyn
	Simulations with dynamical Kogut-Susskind fermions.  Variants
	include the "R", "phi" and hybrid Monte Carlo updating
	algorithms.  Measurements include plaquette, Polyakov loop,
	psi-bar-psi, and fermions energy and pressure.  Optional
	measurements include hadron spectrum, screening spectrum,
	and some wave functions. (includes FFT routines in wave function)

ks_imp_rhmc
        Simulations as above, but using the rational hybrid Monte
        Carlo method.

ks_imp_utilities
      Test code for the staggered fermion force and staggered inverter.

ks_measure
	Scalar operators, mainly used for the equation of state and
	quark number suscptibilities.

ks_spectrum
	Calculation of meson and baryon spectra from a wide variety of
	sources and sinks.  

pure_gauge
	Simulation of the pure gauge theory with the plaquette gauge action.

schroed_cl_inv
        Schroedinger functional computations with improved Wilson
        fermions.

smooth_inst
	Topological charge.

symanzik_sl32
	Pure gauge theory with the symanzik, 1-loop improved action.

Each directory should contain a README file which gives some further
information.

How to build the code:

1. Start with the particular application on a particular machine and
   edit the Makefile according to instructions there.

2. Edit the libraries/Make_vanilla make file as needed.

3. Select a particular make target by consulting the Make_template file
   in the desired applications directory.

4. Sample input and output files are provided for most targets.
   It is a good idea to run the compiled code with the sample input
   file and compare the results with the sample output.

Good luck!

References:

For documentation, see the directory doc.

Please also see the README files in various subdirectories.





````


---

### Additional root README — MILC QCD (README_CMAKE.md)

- Repository: https://github.com/milc-qcd/milc_qcd
- Branch: `develop`
- Commit: `551dc47950876bda2ff784dde86eff0d861b6997`
- Retrieved: 2026-12-01
- README path: `README_CMAKE.md`
- README source: https://github.com/milc-qcd/milc_qcd/blob/develop/README_CMAKE.md
- Git blob SHA: `faefa580f8a085d892576f8df231a9843af9394a`
- SHA-256: pending local byte-level verification

#### Full README (README_CMAKE.md)

````text
# Use CMake to Configure MILC Project

## Build `su3_rhmd_hisq` with MPI and OpenMP

```bash
cd milc_qcd
mkdir -p build && cd build
cmake .. -DMPP=ON -DOMP=ON -DSUBDIR=ks_imp_rhmc -DPRECISION=1
cmake --build . -j8 --target su3_rhmd_hisq
ldd ks_imp_rhmc/su3_rhmd_hisq
```

## Build `su3_rhmd_hisq` with MPI, OpenMP and QUDA

```bash
cd milc_qcd
mkdir -p build && cd build
cmake .. -DMPP=ON -DOMP=ON -DSUBDIR=ks_imp_rhmc -DPRECISION=1 \
    -DWANTQUDA=ON \
    -DGPU_FN_CG=ON \
    -DGPU_FL=ON \
    -DGPU_GF=ON \
    -DGPU_FF=ON \
    -DGPU_GA=ON \
    -DQUDA_DIR=/path-to-quda-build/lib/cmake/lib/QUDA
cmake --build . -j8 --target su3_rhmd_hisq
ldd ks_imp_rhmc/su3_rhmd_hisq
```

## Build `ks_spectrum_hisq` with MPI, OpenMP and QUDA

```bash
cd milc_qcd
mkdir -p build && cd build
cmake .. -DMPP=ON -DOMP=ON -DSUBDIR=ks_spectrum -DPRECISION=1 \
    -DWANTQUDA=ON \
    -DGPU_FN_CG=ON \
    -DGPU_FL=ON \
    -DGPU_GF=ON \
    -DGPU_FF=ON \
    -DGPU_GA=ON \
    -DQUDA_DIR=/path-to-quda-build/lib/cmake/lib/QUDA
cmake --build . -j8 --target ks_spectrum_hisq
ldd ks_spectrum/ks_spectrum_hisq
```

## Limitations

- QOP/QDP, Hadrons, and QPhiXJ dependency integration is not implemented.
  `WANTHADRONS` and `WANTQPHIXJ` are placeholders.
- Grid runtime settings are fixed in `CMakeLists.txt`, not cache options.
- Grid gauge-force sources are absent; use `GPU_GF=OFF` for CPU gauge force.
- There is no LAPACK option (Make uses a hand-set `LIBLAPACK`), so the eigCG
  targets cannot link unless LAPACK comes in through another package.
- `ARCH=native` is a CMake-only choice and adds no compiler flags.
- Some legacy applications still reference missing sources or have compilation
  errors; see [Known issues inherited from Make](#known-issues-inherited-from-make).

## Known issues inherited from Make

The CMake build mirrors `Makefile`, `Make_template_combos`, and each
application's `Make_template`, including their mistakes. The issues below
are known and intentionally left unchanged so that both build systems produce
the same programs. The build results below use the default CPU options
(`cmake -DSUBDIR=<dir>`).

### Build selection

- `WANTQUDA=ON` with `GPU_FN_CG=OFF` fails to compile. With QUDA, `KSCGSTORE`
  drops `DBLSTORE_FN`, but the CPU branch still selects
  `generic_ks/dslash_fn_dblstore.c`, which requires it.
- The multimass inverter selects QPhiX on `HAVE_QPHIX` (package enabled), while
  the single-mass CG selects it on `HAVE_FN_CG_QPHIX` (`WANT_FN_CG_QPHIX`). With
  `WANTQPHIX=ON` and `WANT_FN_CG_QPHIX=OFF`, single-mass CG uses MILC and
  multimass CG uses QPhiX.
- With Grid and `GPU_FF=ON`, only `hisq_force` is defined; asqtad targets have
  no `asq_force`.
- `ARCH=epyc` only affects `GRID_ARCH` in Make, so it adds no compiler flags.
- `crc32` and `get_qmp_node_number` are always defined, but they need the QIO
  and QMP headers (`WANTQIO`, `WANTQMP`).

### Targets that need optional packages

| Directory | Targets | Requires |
| --- | --- | --- |
| `ext_src` | `ext_src` | `WANTQIO` |
| `file_combine` | `su3_combine` | `WANTQIO` |
| `file_utilities` | `crc32`, `diff_wprop`, `lattice_to_scidac`, `make_modulation`, `scidac_2v5`, `v5_2scidac` | `WANTQIO` |
| `file_utilities` | `get_qmp_node_number` | `WANTQMP` |
| `ks_imp_utilities` | `check_reunit_deriv` | `WANTQIO` |
| `ks_imp_utilities` | `make_links_hisq` | `WANTQIO` or `WANTGRID` |
| `ks_measure` | `ks_measure_current_hisq`, `ks_measure_current_hisq_u1`, `ks_measure_current_hisq_u1_loop`, `ks_measure_current_eigcg_hisq` | `WANTQIO` |
| `ks_measure` | `ks_measure_eigcg_hisq` | LAPACK |
| `ks_spectrum` | `ks_spectrum_eigcg_asqtad`, `ks_spectrum_eigcg_hisq` | LAPACK |
| `u1_gauge` | `u1_g`, `u1_g_convert` | `WANTFFTW` |

### Targets that fail because of source or Make template errors

| Directory | Targets | Cause |
| --- | --- | --- |
| `arb_overlap` | `su3_ov_eig_cg_f_hyp`, `su3_ov_eig_cg_f_hyp_per`, `su3_ov_eig_cg_multi`, `su3_ov_eig_cg_multi_per` | `arb_ov_includes.h:176`: `#else HAVE_ARPACK` followed by a second `#else` |
| `clover_dynamical` | `su3_hmc_bi_screen`, `su3_hmc_spectrum`, `su3_rmd_spectrum` | Missing comma after `F_OFFSET(psi)` in `wilson_invert_site` calls (`s_props_cl.c:61`, `w_spectrum_cl.c:64`) |
| `clover_dynamical` | `su3_phi` | Defines `BI` but lists no `d_bicgilu_cl` object; `bicgilu_cl_site` is undefined |
| `file_utilities` | `ckpt1_to_v5` | Lists no generic I/O objects; `big_endian`, `complete_U`, and others are undefined |
| `file_utilities` | `diff_colormatrix`, `diff_ksprop`, `diff_ksvector` | Includes KS headers but sets no `QUARK`, so `quark_action.h` is missing |
| `gluon_prop` | `su3_asqtad_quark_prop`, `su3_fn_quark_prop`, `su3_ks_quark_prop` | `generic_ks/mat_invert.c` uses `eigVec`, `eigVal`, and `param`, which the application does not declare |
| `gluon_prop` | `su3_asqtad_renorm` | `quark_renorm.c:220`: `dslash_site(...` is not closed |
| `gluon_prop` | `su3_gluon_prop_imp` | `gaugefixfft.c:170`: `ftmp1` is undeclared |
| `gluon_prop` | `su3_p4_quark_prop` | `generic_ks/d_congrad5_eo.c`: prototypes conflict with the current headers |
| `hvy_qpot` | `su3_hqp_ape`, `su3_hqp_coulomb`, `su3_hqp_coulomb_plcor`, `su3_hqp_hyp`, `su3_hybrid_hqp_ape`, `su3_hybrid_hqp_hyp` | `generic/io_helpers.c:760` uses `site_prn`, which `lattice.h` does not declare |
| `ks_eigen` | `su3_eigen_p4fat3` | `generic_ks/fermion_links_milc.c`: `eo_links_t` has no `preserve` member |
| `ks_imp_dyn` | `su3_hmc_eo_symzk1_p4`, `su3_rmd_eo_symzk1_p4` | `generic_ks/fermion_links_milc.c`: `eo_links_t` has no `preserve` member |
| `ks_imp_dyn` | `su3_rmd_eo_symzk1_fat7tad` | `generic_ks/d_congrad5_eo.c`: prototypes conflict with the current headers |
| `ks_imp_rhmc` | `su3_rhmc_hisq_debug`, `su3_rhmc_hisq_su3_debug`, `su3_rhmc_hisq_tune`, `su3_rhmc_hisq_wrap_asq` | `update_h_rhmc.c:101` uses `fn_links.hl`; `fermion_links_t` is a pointer with no `hl` member |
| `ks_imp_rhmc` | `test_su3_mat_op_inverse` | `hisq/hisq_action.h` does not define `UNITARIZATION_GROUP` |
| `ks_imp_rhmc` | `test_su3_mat_op_unit`, `test_su3_mat_op_unit_der` | Calls `su3_unitarize_analytic` and `su3_unit_der_analytic`, which are declared only in some configurations |
| `ks_imp_utilities` | `check_fermion_force_asqtad`, `check_fermion_force_hisq` | `check_fermion_force.c:12` is a deliberate `BOMB` line |
| `ks_imp_utilities` | `check_link_fattening` | Make defines `CHECK_FATTENING`, but `setup.c` tests `CHECK_LINK_FATTENING` |
| `pure_gauge`, `pure_gauge_old` | `su3_ora_glue` | `generic/glueball_op.c:333`: `path_product` is called with 2 of 3 arguments |
| `rcorr` | `current_rcorr` | `lattice.h` uses `uint32_t` and `size_t` without including `<stdint.h>` |
| `schroed_cl_inv` | `su3_schr_cl_bi`, `su3_schr_cl_cg`, `su3_schr_cl_mr` | `generic/io_helpers.c:760` uses `site_prn`, which `lattice.h` does not declare |
| `schroed_ks_dyn` | `su3_schr_hmc`, `su3_schr_hmc_ph`, `su3_schr_rw_hmc` | `update.c:152`: missing `;` after `destroy_fn_links(fn)` |
| `schroed_ks_dyn` | `su3_schr_phi`, `su3_schr_phi_ph`, `su3_schr_rmd`, `su3_schr_rmd_ph`, `su3_schr_rw_phi`, `su3_schr_rw_rmd` | `generic_ks/mat_invert.c` uses `eigVec`, `eigVal`, and `param`, which the application does not declare |
| `schroed_ks_dyn` | `su3_schr_sw_hmc`, `su3_schr_sw_phi` | `update_hgh.c:92`: `get_fm_links` is called with 1 of 2 arguments |
| `smooth_inst` | `su3_ape`, `su3_fat`, `su3_hyp`, `su3_hyp2`, `su3_stout` | `save_topo.c` uses `int32type`, renamed to `u_int32type` upstream |

## Targets disabled because sources are missing

The following CMake target declarations are commented out, including targets
that inherit missing sources through shared groups. This inventory uses the
default CPU options; optional backend limitations above still apply. Paths are
relative to the application directory. The traditional Make templates retain their original
targets; restoring a source requires reviewing the corresponding CMake comments.

| Directory | Commented targets | Missing files |
| --- | --- | --- |
| `ks_imp_rhmc` | `test_su3_paranoid`, `test_su3_paranoid_der` | `control_test_su3_paranoid.c` |
| `ks_imp_utilities` | `check_ks_invert_hisq` | `control_ks_invert.c`, `setup_ks_invert.c` |

## Applications without CMake support

The following applications have no `CMakeLists.txt`. Upstream marked them
"unsuitable for use" (Carleton DeTar, 2011-11-29) or excluded them from the
supported list in `Make_test_all`. Except for `ks_dynamical`, they also do not
build with the traditional Make system because they reference removed sources.
`w_source.c` and `ks_source.c` were removed in 2011 in favor of the
`quark_source` API in `generic/quark_source*.c`; `layout_hyper.c` was removed
in 2005.

| Directory | Upstream status | Missing files |
| --- | --- | --- |
| `arb_dirac_eigen` | Commented out in `Make_test_all` | `../generic_wilson/w_source.c`, `layout_hyper.c` |
| `arb_dirac_invert` | Commented out in `Make_test_all` | `../generic_wilson/w_source.c`, `layout_hyper.c` |
| `clover_hybrids` | Commented out in `Make_test_all` | `../generic_wilson/w_source.c`, `ks_source.c` |
| `clover_invert` | Commented out in `Make_test_all` | `../generic_wilson/w_source.c`, `control_cl_hl_multi.c` |
| `dense_static_su3` | Not suitable for use (`bf46efc9`) | `layout_hyper.c`, `density_effective.c`, `external_field.c` |
| `h_dibaryon` | Not suitable for use (`e337ea6c`) | `../generic_wilson/w_source.c`, `dslash_lean.c`, `layout_hyper.c`, `make_clov.c`, `wilson_invert_lean.c` |
| `heavy` | Not suitable for use (`6e1587e1`) | `ks_source.c` |
| `hqet_heavy_to_light` | Unsuitable for use (`20be60d2`) | `../generic_wilson/w_source.c`, `dslash_lean.c`, `layout_hyper.c`, `make_clov.c`, `mrilu_w_or.c`, `wilson_invert_lean.c` |
| `ks_dynamical` | Unsuitable for use (`798d57f4`) | None |
| `ks_hl_spectrum` | Unsuitable for use (`8087531d`) | `../generic_wilson/w_source.c`, `ks_source.c` |
| `propagating_form_factor` | Unsuitable for use, not supported (`70779ccb`) | `../generic_wilson/w_source.c`, `d_w_meson.c`, `mrilu_w_or.c`, `wilson_invert_lean.c` |
| `pw_nr_meson` | Unsuitable for use (`d78be39a`) | `../generic_wilson/w_source.c`, `ks_source.c` |
| `schroed_pg` | Unsuitable for use (`a51332b2`) | `layout_hyper.c` |
| `string_break` | Unsuitable for use (`a51332b2`) | `layout_hyper.c` |
| `wilson_dynamical` | Unsuitable for use (`3dfc41a8`) | `d_congrad2.c`, `dslash_w.c`, `layout_hyper.c` |

````


---

### Additional root README — MILC QCD (README_RELEASE_NOTES)

- Repository: https://github.com/milc-qcd/milc_qcd
- Branch: `develop`
- Commit: `551dc47950876bda2ff784dde86eff0d861b6997`
- Retrieved: 2026-12-01
- README path: `README_RELEASE_NOTES`
- README source: https://github.com/milc-qcd/milc_qcd/blob/develop/README_RELEASE_NOTES
- Git blob SHA: `aeb8125d4b415b6abcf64f90d9de26746e89d2b0`
- SHA-256: pending local byte-level verification

#### Full README (README_RELEASE_NOTES)

````text
This is MILC Version 7 code

Please note that a few of the application directories contain code
that has not yet been ported to version 7.  The following are
supported application directories:

arb_overlap
clover_dynamical
clover_invert2
ext_src
file_utilities
gauge_utilities
gluon_prop
hvy_qpot
ks_eigen
ks_imp_dyn
ks_imp_rhmc
ks_imp_utilities
ks_measure
ks_spectrum
pure_gauge
schroed_cl_inv
schroed_ks_dyn
smooth_inst
symanzik_sl32
u1_gauge

The following are provided, but not supported:

arb_dirac_eigen
arb_dirac_invert
clover_hybrids
h_dibaryon
schroed_pg

Build the code with GNU make.  See the README file in this directory
for general instructions.

Here are highlights of the changes

For version 7.8.1

Added support for QPhiX single and multimass staggered inversions
Upgraded regression tests for ks_spectrum to allow QPhiX testing
Added path product optimization by Rama Maladi and Steve Gottlieb
Added improved QPhiX remapping
More threading
Restructured the top-level Makefile to provide variations for different architectures

For version 7.8.0

Added Hiroshi Ono's staggered CG deflation and eigcg support to ks_measure
Added Doug's updated random number generator for thread-safe operation and large lattices

For version 7.7.13

More quark source/sink operators
Added u1_gauge

For version 7.7.11

  Wilson flow code
  Clover and KS spectrum code supports linear combinations, extended sources,
     and extended propagation.
  Some Open MP threading.
  Support for QUDA-0.5.0 
     (Note: no multi-GPU support for the ks_imp_dyn/su3_rmd target)
  Quenched U(1) spectrum
  Quenched improved Fermilab (OK) action
  HYP smearing for hvy_qpot
  Variable stride for covariant Gaussian smearing
  KS and clover spectrum code supports time slice projection and sequential inversion
  Some bug fixes  

For version 7.7.5

  Add staggered/clover hopping matrix source/sink operator for
  spectrum calculations.
  Support for general interpolating operators for staggered mesons.
  GPU/QUDA support for single-GPU HISQ molecular dynamics.  multi-GPU
    support for asqtad (and HISQ) inverters.
  Consolidated support for clover and KS sources, allowing still more
    flexibility.
  Support for naive propagators arising from extended Dirac sources.
  New ks_measure for computing staggered scalar operators, such
    as psi-bar-psi, quark number susceptibilities, etc.
  Support for HISQ EOS, including Naik epsilon derivatives.
  Momentum twist and boundary twist capability.
  HISQ fermion force support in QOP plus some performance counters.
  Overhaul of the fermion links treatment.
  Added arb_overlap from DeGrand for computing eigenvalues and
   chirality of the overlap operator.

For version 7.6.3

  Standardization of byte counts for the header in the open-meson file
    generated by clover_invert2/su3_clov.
  Optimizations for memory and speed in clover_invert2 and ext_src
  Support multifile sources in ext_src.
  Latest updates of HISQ code from Alexei Bazavov.
  Further changes in metadata for FNAL correlator files
  Support open meson correlators for B_K project
  Add several new clover sources
  Add FFTW support
  Add gauge_utilities for translating the gauge field and 
    standalone gauge fixing
  Add support for internal translation of sources for clover_invert*
  Updated MILC HISQ treatment

For version 7.6.2

  Revise metadata for FNAL correlator files in clover_invert2
  Add QOP and QDP support for clover inversions.
  Add heavy-light-light baryon code from Heechang Na.
  Add ks_eigen code from version 6 and fix QDP support.
  Add ext_src for generating extended source from propagators
  Add some spectrum calculations to HISQ targets in ks_imp_rhmc
  Add HISQ fermion code from Doug and Alexei
  Add link and action coeffs to all fermion_force calls.
    Remove global accessor calls for these coeffs.
  Change normalization of point sink props in ks_hl_spectrum
    fix seg fault, and allow suppression of correlators in log file.
  Fix nrestart treatment in QOP inverter calls.

For version 7.6.0

  Adds pw_nr_meson. Does P-wave charmonium.
  Support for FNAL correlator format for ks_hl_spectrum.
  Support for double-precision NERSC archive lattices.
  clover_invert2 enlarges the capabilities of clover_invert.
  Support for changed QOPQDP Asqtad inverter conventions
     in qopqdp-0.10.1 with a backward compatibility option in Makefile.
  Partial preparation for HISQ: move calls for fat link creation out of
     all staggered dslash and congrad.  Changes API for all ks_congrad
     and dslash calls - hence a new minor version number.
  Fix bugs in io_source_w_fm.c and in io_helpers_w.c.
  Add capability of reading a sink smearing function.

For version 7.5.0

  Precision selection for QOP and QDP Asqtad fermion force 
     (single & multisource)
  Change to true residual stopping condition in single mass staggered
     and clover inverters.  Prepare for supporting FNAL relative residual.
  Support for fixed mesh layouts (e.g. BG/L and QCDOC)
  Support a variety of FNAL Wilson sources and propagator formats.
  Support for USQCD/SciDAC gauge file format in some applications.
  Dcache I/O support (FNAL)
  Drop site structure temps from gaugefix args.
  Drop site structure args from restrict_fourier args
  New interface for clover inverters.
  Z2 random number support in f_meas
  Support qopqdp-0.7.7 and later for fermion force.
  EVENANDODD KS matrix inversion now does odd-site polish
  Support for QCDOC multi Asqtad force and multi Asqtad inverter
  A few more less-used version 6 apps upgraded to version 7.

For version 7.4.0

  Mixed precision for QOP and QDP inverters, dslash, and supporting
  fermion links.
  Introduced precision selection "prec_pbp" for f_meas.c inversions.
  Made multicg option choice available to applications other than RHMC.
  Support qopqdp-0.7.7 including FNMAT version of multi fermion force
  "initialize_machine" now takes pointers to argc and **argv.
  Support USQCD metadata in SciDAC file output
  Print list of selected options during setup.
  Segregate inclusion of SciDAC headers for faster compilation times
  Libraries "make" builds both precisions independently.
  Make reporting of remapping time optional with macro REMAP.

For version 7.3.1

  Polished the parameter input format for the RHMC.
  Now allow comment lines beginning with # in parameter input.
  Added NERSC checksum to link trace.
  Added more precise timing to the QOP and QDP modules
  including remapping times.

For version 7.3.0

  Nearly complete QOP and QDP support for all major components of
  Asqtad molecular dynamics, including Doug's new multi fermion force.
  Reworked RHMC parameter input and Remez parameter output.
  Added support for more than two pseudofermion fields in RHMC
  Support different CG residuals for RHMC MD, FA, GR.
  Changed inline global make macros to C_GLOBAL_INLINE and
  SSE_GLOBAL_INLINE.
  Added file pointer to get_i, get_f, etc.
  Added nrestart to KS CG routines throughout.
  (These last changes affect most application subdirectories.)

For version 7.2.2

  Upgrade RHMC code to do concurrent EOS calculations
  Fix p4 capability in ks_imp_dyn.
  Distinguish inverter residuals for mol dyn and action.

For version 7.2.1

  Start supporting the QOP/QDP package
  Split out fermion_links_fn from quark_stuff but no QOP support
    for fat and long link generation, yet.
 
  Make sample files precision-specific

For version 7.2.0.1

  Correct the weights for QOP_asqtad_force_multi in fermion_force_asqtad_qop.c
  Restore clobbered sse directory.

For version 7.2.0

  Port clover_dynamical to Version 7
 
  Add RHMC code and rearrange multicg and multi fermion force procedures
 
  Add Level 3 wrappers for Level 3 multicg and multi fermion force
 
  Begin adding plaquette and link trace to MILC file metadata.
 
  Add Urs's gluon_prop

For version 7.1.12

  Fix Level 3 fermion force coef usage

  Support new level 3 interface for asqtad_invert and asqtad_force

  Add clover_invert to Version 7.

For version 7.1.11

  Support new Level 3 API for Asqtad fermion force and inverter
    Support for QOP/QDP awaits upgrade.

  Change write_ksprop_info_item to use fwrite instead of fprintf

  Add MILC imitations of Level 3 force and inverter for testing

  Make dummy QCDML be legitimate XML

For previous versions 7

    Unified Makefile replaces Make_vanilla Make_linux_mpi, etc.
    See various macros in Makefile, including MPP.
    Requires GNU make.
   
    Unified support for single and double precision
    See the PRECISION macro in Makefile.
   
    Support for SciDAC QIO
    See the WANTQIO macro in Makefile
   
    Support for SciDAC QDP
    See the WANTQDP macro in Makefile
   
    Support for single and double precision SSE
    Uses the same SSE and SSE_INLINE macros as in version 6,
    except that P3 or P4 compiler macros are not used.
   
    Standalone MILC/FNAL to SciDAC file conversion in file_utilities.
   
    Uses only temp vectors for dslash_fn and d_congrad5_fn.
   
    New applications:
   
    ks_hl_spectrum: Ludmila's MILC version for the clover heavy
      staggered light spectrum.
    ks_imp_invert_multi: multimass inversion
    ks_imp_utilities: for checking fermion force and inverter
   
    New file_utilities
    Conversion among binary file types for KS and Wilson propagators.
    Differencing for propagator files.
   
    Unified I/O for KS propagators supporting Wingate, Fermilab
    and SciDAC formats.
   
    Unified I/O for Wilson propagators supporitng MILC, Fermilab,
    and SciDAC formats.
   
    Time-slice checksums for Fermilab KS and Wilson propagators.
   
    QCDOC support - including the SciDAC Level 3 inverter
   
    C-coded optimized fermion force term for QCDOC
   
    An assortment of C-inline routines
   
    Support for SciDAC Level 3 QOP for QCDOC
   
    Support for ILDG lattice formats and QIO parallel I/O.
   
    Few-gather and few-sum versions of the MILC inverter.
   
    Support for parallel I/O and ILDG LFN
   
    Modified multimass inverter to allow arbitrary source points.
   
    Add C versions of MILC QOP wrappers.  Make wrappers support QOP/QDP.


C. DeTar, Utah
15 February 2016


````


---

### Additional root README — MILC QCD (README_UNPACK)

- Repository: https://github.com/milc-qcd/milc_qcd
- Branch: `develop`
- Commit: `551dc47950876bda2ff784dde86eff0d861b6997`
- Retrieved: 2026-12-01
- README path: `README_UNPACK`
- README source: https://github.com/milc-qcd/milc_qcd/blob/develop/README_UNPACK
- Git blob SHA: `1249388cb82cf1e3ba1bb9110124eae8270afad7`
- SHA-256: pending local byte-level verification

#### Full README (README_UNPACK)

````text
MILC Version 7

July 13, 2005

There are so many applications in the MILC code suite that the code is
packaged in several tar files.  You may unpack selectively to get only
a portion of the code that interests you, or you may unpack the entire
code.

If you are reading this file, you have probably already completed the
first step in extracting the tar files containing the components of
the code.  There should also be a Make_unpack and a Make_contents file.

From here you may either do

 make -f Make_unpack all

or select an application <app> from the list below and

 make -f Make_unpack <app>

This process should unpack the components needed for the requested
application.  If you later decide to select another application, you
may use the same procedure.  However, if you switch to unpacking
"all", be advised that the reunpacking will undo any changes you may
have made to the code files.

----------------------------------------------------------------------

Current application directories

arb_dirac_eigen
arb_dirac_invert
clover_dynamical
clover_hybrids
clover_invert
dense_static_su3
h_dibaryon
heavy
hqet_heavy_to_light
hvy_qpot
include
ks_eigen
ks_imp_dyn
ks_imp_invert_multi
ks_imp_utilities
propagating_form_factor
pure_gauge
schroed_cl_inv
schroed_ks_dyn
schroed_pg
smooth_inst
string_break
symanzik_sl32
wilson_dynamical
wilson_static

````


---

## S02 — MILC QCD: nested README

- Repository: https://github.com/milc-qcd/milc_qcd
- Branch: `develop`
- Commit: `551dc47950876bda2ff784dde86eff0d861b6997`
- Retrieved: 2026-12-01
- README path: `smooth_inst/README.smooth_inst.04oct01`
- README source: https://github.com/milc-qcd/milc_qcd/blob/551dc47950876bda2ff784dde86eff0d861b6997/smooth_inst/README.smooth_inst.04oct01
- Git blob SHA: `2f109390a48cd4e2c3fdd5bb1d35f57727f39eb1`
- SHA-256: pending byte-level verification

### Full README (smooth_inst/README.smooth_inst.04oct01)

```text
README.smooth_inst.04oct01

Updated:  C. DeTar 10/04/01

This directory contains source code and example input and output files
for six programs for smoothing SU(3) gauge configurations and analyzing
their instanton content:

su3_hyp   - smooths gauge configurations with HYP smearing sweeps
	    (See Anna Hasenfratz hep-lat/0104015)

su3_ape   - smooths gauge configurations with APE smearing sweeps
            and SU(3) projection and calculates topological charge density.

su3_fat   - same as su3_ape but without SU(3) projection

inst_size -  determines the locations and sizes of instantons in
             a topological charge density file.

topo_info -  reports bookkeeping information about a topological
             charge density file.

instant   - creates an SU(3) instanton configuration

su3_hyp, su3_ape, and su3_fat are MIMD version 6 programs and should
run on any supported architecture. instant, inst_size and topo_info
are standalone programs that run serially.

To build su3_XXX, copy the appropriate machine dependent makefile
(e.g., Make_vanilla) from the v6/ directory to this subdirectory, and use

make -f Make_vanilla su3_smooth

To build instant, inst_size and topo_info, use the Make_utilities makefile

make -f Make_utilities inst_size
make -f Make_utilities topo_info

To run su3_XXX, prepare an input file (which is very similar to
other MIMD input files) and use, for example,

su3_hyp < in.sample.su3_hyp > out.test.su3_hyp &

The input file can contain multiple stanzas for measuring and saving
topological density files and for saving gauge configuration files at
various stages of smoothing.

To run topo_info, include the filename of the input density file on
the command line, for example

topo_info topo.sample

To run inst_size, include the input filename and also the "shift" value
on the command line, for example

inst_size topo.sample 0

The code instant takes no command-line arguments, but prompts for the
lattice file name and dimensions and instanton size.

The program su3_ape is based on Tom DeGrand's rg_map program.
It uses a factor ape_weight that specifies the weight of the links
and the staples.  The link weight is (1.0 - ape_weight), and the
staple weight is (ape_weight / 6.0).  This factor was named ape_rg
in the rg_map program.  A suitable choice of ape_weight (approximately
0.45) leads to RG mapping.  In the program, projection onto SU(3) is done
with SU(2) subgroup hits, as found in the source file project_su3_hit.c.
An alternative source file project_su3_direct.c could be used if desired.
Like other MIMD version 6 programs, su3_smooth can read and write
configuration files from older MIMD versions, and handles byte ordering
automatically.

The program inst_size is a revision of Anna Hasenfratz's inst_min_q20
program, that now reads a binary topological density file generated
with su3_XXX and calculates and reports instanton locations and sizes.
The output format is the same as that of the inst_min_q20 program.
The program now handles byte ordering and lattice size automatically.
To work properly, a 32-bit type must be defined; for most machines this
type should be int, but for some machines, the type must be short int.
THE config.h file MUST BE HAND-EDITED TO SPECIFY THIS TYPE.

The program topo_info reads a density file generated by su3_XXX
and echoes the header information.

The format of the topological density file is

int32    magic_number (66051)
int32    nx ny nz nt
char[80] startfile
int32    total_sweeps
float    ape_weight
float    for(t)for(z)for(y)for(x){ Q(x,y,z,t) }

where Q(x,y,z,t) is the topological density in single precision.
(Within su3_XXX, the density is kept in double precision,
but for further processing, single precision should be adequate).

```
