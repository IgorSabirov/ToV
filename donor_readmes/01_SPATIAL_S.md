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
