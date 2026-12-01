# 02 — Gravity donors (G)

Verbatim upstream README texts with separate retrieval metadata.

---

## G01 — GRChombo
- Repository: https://github.com/GRTLCollaboration/GRChombo
- Branch: main
- Commit: 37e659523830418b210acea1661dac0e00bb1b75
- Retrieved: 2026-12-01
- README: README.md
- SHA-256: pending local verification

### Full README

# GRChombo

[![status](https://joss.theoj.org/papers/af52e7f1b7637bfa68818fde7c1a34de/status.svg)](https://joss.theoj.org/papers/af52e7f1b7637bfa68818fde7c1a34de)
[![DOI](https://zenodo.org/badge/118786602.svg)](https://zenodo.org/badge/latestdoi/118786602)

GRChombo is an open-source code for numerical relativity simulations.
It is developed and maintained by a collaboration of numerical relativists with a
wide range of research interests, from early universe cosmology to astrophysics
and mathematical general relativity, and has been used in many papers since its
first release in 2015.

GRChombo is written entirely in C++14, using hybrid MPI/OpenMP parallelism and
vector intrinsics to achieve good performance on the latest architectures.
Furthermore, it makes use of the Chombo library for adaptive mesh refinement
to allow automatic increasing and decreasing of the grid resolution in regions
of arbitrary shape and topology.

Please visit www.grchombo.org for the full list of developers and their
institutions, a list of publications using GRChombo, and some videos.

## Getting started
Detailed installation instructions and usage examples are available in
our [wiki](https://github.com/GRChombo/GRChombo/wiki), with the home page giving guidance on where to start.

## Contributing
We welcome feedback, bug reports, and contributions. Please consult the [wiki](https://github.com/GRChombo/GRChombo/wiki)
for our coding style and testing policy before filing a pull request.

## License
GRChombo is licensed under the BSD 3-Clause License. Please see LICENSE for details.

## Citation
If you use GRChombo as part of a paper, please cite our JOSS publication which
you can do using the following BibTeX entry:

```
@article{Andrade2021,
  doi = {10.21105/joss.03703},
  url = {https://doi.org/10.21105/joss.03703},
  year = {2021},
  publisher = {The Open Journal},
  volume = {6},
  number = {68},
  pages = {3703},
  author = {Tomas Andrade and Llibert Areste Salo and Josu C. Aurrekoetxea and Jamie Bamber and Katy Clough and Robin Croft and Eloy de Jong and Amelia Drew and Alejandro Duran and Pedro G. Ferreira and Pau Figueras and Hal Finkel and Tiago Fran\c{c}a and Bo-Xuan Ge and Chenxia Gu and Thomas Helfer and Juha Jäykkä and Cristian Joana and Markus Kunesch and Kacper Kornet and Eugene A. Lim and Francesco Muia and Zainab Nazari and Miren Radia and Justin Ripley and Paul Shellard and Ulrich Sperhake and Dina Traykova and Saran Tunyasuvunakool and Zipeng Wang and James Y. Widdicombe and Kaze Wong},
  title = {GRChombo: An adaptable numerical relativity code for fundamental physics},
  journal = {Journal of Open Source Software}
}
```



---

## G02 — SpECTRE
- Repository: https://github.com/sxs-collaboration/spectre
- Branch: develop
- Commit: 275a4ae341c150e0b51b89007b3f1f52f1283a1b
- Retrieved: 2026-12-01
- README: README.md
- SHA-256: pending local verification

### Full README

[//]: # (Distributed under the MIT License.)
[//]: # (See LICENSE.txt for details.)

[![license](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/sxs-collaboration/spectre/blob/develop/LICENSE.txt)
[![Standard](https://img.shields.io/badge/c%2B%2B-20-blue.svg)](https://en.wikipedia.org/wiki/C%2B%2B#Standardization)
[![Build Status](https://github.com/sxs-collaboration/spectre/workflows/Tests/badge.svg?branch=develop)](https://github.com/sxs-collaboration/spectre/actions)
[![codecov](https://codecov.io/gh/sxs-collaboration/spectre/graph/badge.svg?token=yyJ3uBPUE2)](https://codecov.io/gh/sxs-collaboration/spectre)
[![release](https://img.shields.io/badge/release-v2026.11.17-informational)](https://github.com/sxs-collaboration/spectre/releases/tag/v2026.11.17)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.24326626.svg)](https://doi.org/10.5281/zenodo.24326626)

![banner](docs/Images/banner.png)

## What is SpECTRE?

SpECTRE is an open-source code for multi-scale, multi-physics problems in
astrophysics and gravitational physics. It is based on high-order spectral
finite element methods and massive parallelism. In the future, we hope that
it can be applied to problems across discipline boundaries in fluid
dynamics, geoscience, plasma physics, nuclear physics, and
engineering. It runs at petascale and is designed for future exascale
computers.

SpECTRE is being developed in support of our collaborative Simulating
eXtreme Spacetimes (SXS) research program into the multi-messenger
astrophysics of black hole and neutron star mergers, core-collapse supernovae,
and gamma-ray bursts.

## Gallery

For an overview of some of SpECTRE's features and some simulations performed
with SpECTRE, visit the gallery:

- Gallery: https://spectre-code.org/gallery

## Documentation

You find instructions on installing and running the code, as well as many guides
and tutorials, in the documentation:

- Documentation: https://spectre-code.org/

## Citing SpECTRE

Please cite SpECTRE in any publications that make use of its code or data. Cite
the latest version that you use in your publication. The DOI for this version
is:

- DOI: [10.5281/zenodo.24326626](https://doi.org/10.5281/zenodo.24326626)

You can cite this BibTeX entry in your publication:

<!-- The BibTeX entry below is updated automatically at releases -->
<!-- BIBTEX ENTRY -->
```bib
@software{spectrecode,
    author = "Deppe, Nils and Throwe, William and Kidder, Lawrence E. and Vu,
Nils L. and Nelli, Kyle C. and Scheel, Mark A. and Armaza, Crist\'obal and
Bonilla, Marceline S. and Carpenter, Alexander and Foucart, Francois and
H\'ebert, Fran\c{c}ois and Kim, Yoonsoo and Kumar, Prayush and Lara, Guillermo
and Lovelace, Geoffrey and Macedo, Alexandra and Moxon, Jordan and Murphy,
Michael and O'Shea, Eamonn and Pfeiffer, Harald P. and Teukolsky, Saul A. and
Wittek, Nikolas A. and others",
    title = "\texttt{SpECTRE v2026.11.17}",
    version = "2026.11.17",
    publisher = "Zenodo",
    doi = "10.5281/zenodo.24326626",
    url = "https://spectre-code.org",
    howpublished =
"\href{https://doi.org/10.5281/zenodo.24326626}{10.5281/zenodo.24326626}",
    license = "MIT",
    year = "2026",
    month = "11"
}
```
<!-- BIBTEX ENTRY -->

To aid reproducibility of your scientific results with SpECTRE, we recommend you
keep track of the version(s) you used and report this information in your
publication. We also recommend you supply the YAML input files and, if
appropriate, any additional C++ code you wrote to compile SpECTRE executables as
supplemental material to the publication.

See our [publication policy](https://spectre-code.org/publication_policies.html)
for more information.

## Logos and visuals

You can find logos and other visuals (e.g. to put on slides) in various formats,
colors, and sizes here:

- [Logos and visuals](https://drive.google.com/drive/folders/1GEvVrXNqlGojr3NBf7RMFo6BzFmf9Ww7?usp=share_link)



---

## G03 — Engrenage
- Repository: https://github.com/GRTLCollaboration/engrenage
- Branch: main
- Commit: c32b7723e95e43024453e708cba61ea915433b1a
- Retrieved: 2026-12-01
- README: README.md
- SHA-256: pending local verification

### Full README

![](papers/engrenage.png "")

# Engrenage (the code formerly known as BabyGRChombo)

Engrenage is a code for solving 1D problems in Numerical Relativity (NR), which is the solution of the Einstein Equations of General Relativity (GR) using numerical methods.

It uses the reference metric framework in BSSN, where one evolves the deviations (which can be large) from a specific background metric.

The code currently includes:

    - backgrounds: a flat spherically symmetric background.
    - matter: a scalar field (obeying the [Klein Gordon equation](https://en.wikipedia.org/wiki/Klein–Gordon_equation) for a minimally coupled spin 0 field) as the matter source of the metric curvature.
    - examples - a black hole and a real scalar boson star (or oscillaton).

Warning: This code was not designed to be a good example of optimised python usage or even of numerical relativity. The goal was to write a code where some non trivial physical examples could be studied and users could get an overview of the different parts of a numerical relativity code in action, without the optimisation and level of detail that exists in a typical research code like its parent [GRChombo](https://github.com/GRTLCollaboration/GRChombo). It turns out that it is also pretty useful for research!

For more information and learning resources see the [wiki](https://github.com/GRChombo/engrenage/wiki).

<img align="right" src="papers/cogs.jpeg" width="200">
(Engrenage is the French word for a system of gears. Understanding any code is very much like understanding how the parts of a mechanical system fit together. It is also very common when coding to be "pris dans l'engrenage".)

# Installation : choose your level

For all levels you need to have a python installation like [Anaconda](https://www.anaconda.com/download) that contains Jupyter notebooks. Please refer to [Useful resources](https://github.com/GRTLCollaboration/engrenage/wiki/Useful-Resources) for some tips on using anaconda to manage packages and getting the dependencies needed for engrenage to work.

**Level 1**: If you just want to play around with the code and don't expect to save any edits back to the repository, then just press the green "Code" button on the main repository page and download the zip of all the files - this is the simpler option if you are not too familiar with git. You should then unzip them, and navigate to the base directory in the terminal before you run `jupyter notebook` to see and edit the files.

**Level 2**: Use GitHub to fork and clone the repository. Please refer to [Useful resources](https://github.com/GRTLCollaboration/engrenage/wiki/Useful-Resources) for some tips if you are not familiar with the command line or GitHub.

1. [Fork and clone](https://docs.github.com/en/get-started/quickstart/fork-a-repo)
   this repository (or just download the zipped files). 

2. Having obtained a python distribution on your computer, create a [Python environment](https://docs.python.org/3/tutorial/venv.html) (e.g. in `./env`) using the terminal command:

    ```sh
    python3 -m venv ./env
    ```

3. Activate the environment and install the Python requirements:

    ```sh
    # Activate the Python environment
    . ./env/bin/activate
    # Install the requirements
    pip install -r ./requirements.txt
    ```

4. Run the Jupyter notebook:

    ```sh
    jupyter notebook
    ```
    

# Acknowledgements

This code is based on a private spherically adapted (but not spherically symmetric) code by Thomas Baumgarte, and the NRpy code of Zac Etienne, in particular the formalism used closely follows that described in the papers [Numerical relativity in spherical polar coordinates: Evolution calculations with the BSSN formulation](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.87.044026) and [SENR/NRPy+: Numerical relativity in singular curvilinear coordinate systems](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.97.064036).

This code has also benefitted from input from Nils Vu @nilsvu ("You don't use python environments? I don't even know where to start..."), Leo Stein @duetosymmetry ("Why wouldn't you use the existing numpy functions for that?") and bug spotting from Cristian Joana @cjoana and Cheng-Hsin Cheng @chcheng3 when this code debuted at the ICERM Numerical Relativity Community Summer School in August 2022, and David Sola Gil @David-Sola-Gil in the London LTCC course February 2023. Thanks also to Marcus Hatton @MarcusHatton for the addition of animation to the figures in the oscillaton example. A major upgrade to the grid and derivative classes was performed by Maxence Gerard @maxencegerard in 2024, and his contributions to the code strongly influenced the subsequent rewrite.

Currently the main developers of engrenage are Katy Clough at QMUL and Josu Aurrekoetxea at MIT.



---

## G04 — GRDzhadzha
- Repository: https://github.com/GRTLCollaboration/GRDzhadzha
- Branch: main
- Commit: 9928bcdb75b7a665a365b8726a7005a5e0582fea
- Retrieved: 2026-12-01
- README: README.md
- SHA-256: pending local verification

### Full README

# GRDzhadzha

[![DOI](https://zenodo.org/badge/524111965.svg)](https://zenodo.org/doi/10.5281/zenodo.10839755)

GRDzhadzha is an open-source code for general relativity simulations 
of matter fields on a fixed black hole background, based on the publicly available 
3+1D numerical relativity code GRChombo.
It is developed and maintained by a collaboration of numerical relativists with a
wide range of research interests, from early universe cosmology to astrophysics
and mathematical general relativity.

GRDzhadzha is written entirely in C++14, using hybrid MPI/OpenMP 
parallelism to achieve good performance on the latest architectures.
It inherits all of the capabilities of the main [GRChombo](https://github.com/GRChombo/GRChombo) 
code, which makes use of the Chombo library for adaptive mesh refinement.

## Getting started
Detailed installation instructions and usage examples are available in
our [wiki](https://github.com/GRChombo/GRDzhadzha/wiki), with the home page giving guidance on where to start.

## Contributing
We welcome feedback, bug reports, and contributions. Please consult the [wiki](https://github.com/GRChombo/GRDzhadzha/wiki)
for our coding style and testing policy before filing a pull request.

## License
GRDzhadzha is licensed under the BSD 3-Clause License. Please see LICENSE for details.

## Citation
If you use GRDzhadzha as part of a paper, please cite our paper which has been submitted for review in the Journal of Open Source Software:

```
@article{Aurrekoetxea:2023fhl,
    author = "Aurrekoetxea, Josu C. and Bamber, Jamie and Brady, Sam E. and Clough, Katy and Helfer, Thomas and Marsden, James and Traykova, Dina and Wang, Zipeng",
    title = "{GRDzhadzha: A code for evolving relativistic matter on analytic metric backgrounds}",
    eprint = "2308.08299",
    archivePrefix = "arXiv",
    primaryClass = "gr-qc",
    month = "8",
    year = "2023"
}
```
as well as the GRChombo JOSS publication, which has the following BibTeX reference:
```
@article{Andrade2021,
  doi = {10.21105/joss.03703},
  url = {https://doi.org/10.21105/joss.03703},
  year = {2021},
  publisher = {The Open Journal},
  volume = {6},
  number = {68},
  pages = {3703},
  author = {Tomas Andrade and Llibert Areste Salo and Josu C. Aurrekoetxea and Jamie Bamber and Katy Clough and Robin Croft and Eloy de Jong and Amelia Drew and Alejandro Duran and Pedro G. Ferreira and Pau Figueras and Hal Finkel and Tiago Fran\c{c}a and Bo-Xuan Ge and Chenxia Gu and Thomas Helfer and Juha Jäykkä and Cristian Joana and Markus Kunesch and Kacper Kornet and Eugene A. Lim and Francesco Muia and Zainab Nazari and Miren Radia and Justin Ripley and Paul Shellard and Ulrich Sperhake and Dina Traykova and Saran Tunyasuvunakool and Zipeng Wang and James Y. Widdicombe and Kaze Wong},
  title = {GRChombo: An adaptable numerical relativity code for fundamental physics},
  journal = {Journal of Open Source Software}
}
```



---

## G05 — GECo
- Repository: https://github.com/anderslogg/geco
- Branch: main
- Commit: 2a11e1b0eebab5fcc59be7b03d8f58c2b0d84758
- Retrieved: 2026-12-01
- README: README.md

### Full README

# GECo - Gothenburg Einstein solver Collection

GECo is a collection of solvers for the Einstein-Vlasov equations
developed at Chalmers University of Technology / University of
Gothenburg.

## Documentation

* [Introduction](./docs/introduction.md)
* [Installation](./docs/installation.md)
* [Usage](./docs/usage.md)

## Authors

GECo is written by Ellery Ames (<ellery.ames@humboldt.edu>) and Anders Logg (<logg@chalmers.se>)

with valuable theoretical / modeling / algorithmic input from Håkan Andreasson (<hand@chalmers.se>).

and contributions to postprocessing capabilities by Eric Malekos.

## Citing GECo

If you use GECo in your work please cite the following papers:

    @article{GECo2016,
        author = {Ames, Ellery and Andr{\\'e}asson, H{\\aa}kan and Logg, Anders},
        title = {{On axisymmetric and stationary solutions of the self-gravitating Vlasov system}},
        journal = {Class. Quantum Grav.},
        year = {2016},
        volume = {33},
        number = {15},
        pages = {155008},
        doi = {10.1088/0264-9381/33/15/155008}
    }

    @article{Ames_GECo_A_collection_2023,
        author = {Ames, Ellery and Logg, Anders},
        title = {{GECo: A collection of solvers for the self-gravitating Vlasov equations}},
        journal = {Journal of Open Source Software},
        year = {2023},
        volume = {8},
        number = {92},
        pages = {5979},
        month = dec,
        doi = {10.21105/joss.05979},
        url = {https://joss.theoj.org/papers/10.21105/joss.05979}
    }

[![DOI](https://joss.theoj.org/papers/10.21105/joss.05979/status.svg)](https://doi.org/10.21105/joss.05979)

## License

GECo is licensed under the
[GNU GPL v3](https://www.gnu.org/licenses/gpl-3.0.html).

## Community guidelines

Comments, contributions, and questions are welcome. Please engage with us
through Issues, Pull Requests, and Discussions on our GitHub page.


---

## G06 — IsingCauset
- Repository: https://github.com/LisaGlaser/IsingCauset
- Branch: master
- Commit: ebcca8bfd06ff61c11b8b84cc4abe9eb5a7dea17
- Retrieved: 2026-12-01
- README: README

### Full README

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

## G08 — Ising spin networks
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

In this article we present this construction on a quantum processor. We introduce operator $\\hat{W}$ which can be used to apply Gauss constraint. The obtained state is transferred to an ansatz. The state can be represented in the form of ansatz parameters and can be easily reconstructed for further purposes.

We also introduce a method of gluing smaller spin networks to obtain larger ones. This method uses fewer qubits than building from scratch.


---

## G09 — Tensor-network Ising spin networks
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

## G10 — GYOTO
- Repository: https://github.com/gyoto/Gyoto
- Branch: master
- Commit: 6ae21dad7748662f46cb694698405b9358b1b993
- Retrieved: 2026-12-01
- README: README.md

### Full README

# GYOTO: the General relativitY Orbit Tracer of Observatoire de Paris

## What Gyoto is

[Gyoto](http://gyoto.obspm.fr/) aims at providing a framework for
computing orbits and ray-traced images in General relativity. It
consists in a library (libgyoto), utility programs, and a plug-in for
the Yorick programing language.

We request that use of Gyoto in scientific publications be properly
acknowledged. Please cite:

    GYOTO: a new general relativistic ray-tracing code, F. H. Vincent,
    T. Paumard, E. Gourgoulhon & G. Perrin, Classical and Quantum
    Gravity 28, 225011 (2011) [arXiv:1109.4769]

    GYOTO 2.0: a polarized relativistic ray-tracing code, N. Aimar,
    T. Paumard, F. H.Vincent, É. Gourgoulhon, G. Perrin, Classical nd
    Quantum Graviry, submitted (2024) [arXiv:2311.18802]

    Gyoto, T. Paumard, F. H. Vincent, N. Aimar, O. Straub, F. Lamy,
    I. Urso, É. Gourgoulhon & G. Perrin, Zenodo,
    https://zenodo.org/doi/10.5281/zenodo.2540651 (2024) (or cite the
    version you are using, see Zenodo ecord).

We also request that Gyoto modifications, extensions or plug-ins
leading to a scientific publication be made public as free software
reasonably fast (within one year after publication of the scientific
paper), for instance by contributing it directly to the Gyoto
code base. Contributors will be listed in the relevant source files as
well as in the AUTHORS file in the package.

## Copyright information

Gyoto is Copyright 2011-2024 Thibaut Paumard, Frédéric Vincent,
Nicolas Aimar, Odele Straub, Frédéric Lamy and Irene Urso (To ease
reading on non-UTF8 systems, French accents are omitted in file
headers).

Gyoto is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your
option) any later version.

Gyoto is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
for more details.

You should have received a copy of the [GNU General Public
License](COPYING) along with Gyoto.  If not, see
<http://www.gnu.org/licenses/>.

File python/doxyfile.py is Copyright 2008 Prabhu Ramachandran under
BSD style license. File python/numpy.i is Copyright (c) 2005-2015,
NumPy Developers under BSD 3-clause license. File bin/optionparser.h
is Copyright (C) 2012 Matthias S. Benkmann. See each file for details.

## Installation instructions

Refer to the file [INSTALL.Gyoto.md](INSTALL.Gyoto.md) for building
and installing Gyoto.

Several sample files are provided in doc/examples. You can ray-trace
those sceneries with:

  gyoto <input-file.xml> <output-file.fits>

FITS files can be read by a variety of free and proprietary
software. See http://heasarc.gsfc.nasa.gov/docs/heasarc/fits.html.

## Extending Gyoto

Custom metrics and astronomical objects can be added fairly easily by
implementing them as a Gyoto plug-in. This, of course, requires
knowledge of the C++ language. The [user
manual](http://gyoto.obspm.fr/GyotoManual.pdf) contains detailed
instructions.
                        -- Thibaut Paumard, Thu, 10 Jan 2019.



---

## G11 — Holographic EE and Wilson loops
- Repository: https://github.com/vesofilev/holographic_ee_wl
- Branch: main
- Commit: d10f8a8c7a72b2e89de6ad0f840fb86a921f8ca4
- Retrieved: 2026-12-01
- README: README.md

### Full README

# Holographic Entanglement Entropy, Wilson Loops, and Neural Networks

PyTorch code accompanying the paper:

**"Holographic entanglement entropy, Wilson loops, and neural networks"**
by Veselin G. Filev

## Overview

This repository contains the code for computing Ryu-Takayanagi minimal surfaces and reconstructing bulk geometry from boundary entanglement entropy and Wilson loop data using artificial neural networks.

## Code Structure

### Forward Problem
- `ann_forward.py` — ANN with area-as-loss for single strip widths and conditional network z(x,l)
- `utils.py` — Grid generation and common utilities
- `pretrain_exact.py` — Pre-training on exact ODE solutions

### ODE Benchmarks
- `ode_benchmark.py` — ODE benchmark for AdS-Schwarzschild (`h=1`, `f=1-z^4`); generates `data/ode_benchmark.npz`
- `ode_benchmark_gr.py` — ODE benchmark for AdS-Schwarzschild (AdS5)
- `ode_benchmark_gr_d3.py` — ODE benchmark for AdS4 Gubser-Rocha
- `gubser_rocha.py` — Gubser-Rocha metric functions (AdS5)
- `gubser_rocha_d3.py` — Gubser-Rocha metric functions (AdS4)

### Inverse Problem
- `ann_inverse.py` — Inverse problem: recover f(z) from S_EE(l) (AdS-Schwarzschild)
- `ann_inverse_gr_d3.py` — Inverse problem for Gubser-Rocha (S_EE only; unstable due to exact metric degeneracy — see paper)
- `ann_inverse_gr_d3_wl.py` — Three-network inverse with Wilson loop data
- `ann_inverse_noise.py` — Noise robustness tests

### Robustness of the reconstruction (Sec. 5.3)
Reproduces the multi-seed and observational-noise studies. All runs minimize
**both** observables (entanglement entropy *and* Wilson loop) — the S_EE-only
loss has an exact flat direction and must not be used alone.
- `seed_study_wl.py` — three-network (S_EE + Wilson loop) inverse across random seeds; faithful checkpointing (model + optimizer + RNG) with resume
- `seed_study_wl_extend.py` — driver to extend the seed ensemble to 500k epochs
- `seed_study_wl_noise.py` — noise injected on the **observable data only** (S_EE and V(L)), σ = 0, 1%, 5%
- `seed_study_noise_fresh.py` — noise runs launched from a clean initialization
- `analyze_a_ci.py` — 95% confidence intervals for the boundary derivative `a` vs. noise level
- `aggregate_seed_study.py` — aggregate ensemble statistics across all runs
- `plot_paper_robustness.py` — figures `a_seed_convergence.pdf`, `noise_robustness_wl.pdf`

### AdS-Schwarzschild validation inverse (Sec. 5.1)
- `seed_study_h1v2.py` — `h=1` inverse with a well-conditioned structured encoding, boundary slope fixed by physics (`a=0`); multi-seed
- `plot_h1v2_paper.py` — figures `inverse_metric.pdf`, `accuracy_summary.pdf`

### Analytical Reconstruction (Bilson-Hashimoto)
- `generate_data_hp.py` — High-precision data generation with theta-substitution
- `full_reconstruction.py` — Complete non-circular Bilson-Hashimoto reconstruction
- `reconstruct_chi.py` — Chi(r) reconstruction with AdS subtraction
- `bilson_reconstruction_v3.py` — Non-circular Bilson inversion

### Appendix verification (symbolic / numerical)
- `verify_appendix_a.py` — Appendix A: flat-direction structure `g_n = f_n - n h_n + P_n` verified order-by-order through O(r^6), plus the Step-4 numerics
- `verify_appendix_ops.py` — Appendix B: Einstein-Maxwell-dilaton field equations for the Gubser-Rocha background, dual operator dimension from the linearized scalar, and the free-vs-fixed near-boundary coefficient count
- `check_bc_universality.py` — the encoded endpoint exponents (RT `1/d`, string `1/3`) and boundary values coincide with pure AdS for every geometry in the search class, i.e. they carry no interior information
- `review_appendix_symbolic.py` — independent symbolic re-derivation of every step of Appendices A and C (Bilson map, horizon conditions, UV structure through O(r^6), Nambu-Goto identities)
- `review_appendix_numeric.py` — end-to-end numerical check of the degeneracy theorem: deformed metrics reproduce (l, A_reg) to ~1e-13 while chi differs; Wilson-loop derivative identity verified

### Plotting
- `plot_a_drift.py` — Boundary derivative drift without Wilson loops
- `plot_comparison.py` — Comparison plots

## Requirements

- Python 3.8+
- PyTorch
- NumPy, SciPy, Matplotlib
- SymPy (for the Appendix A/B verification scripts)

## Usage

```bash
# Forward problem: single strip width
python code/ann_forward.py

# Three-network inverse with Wilson loops
python code/ann_inverse_gr_d3_wl.py

# Multi-seed robustness study (both observables)
python code/seed_study_wl.py --seed 2

# AdS-Schwarzschild validation inverse (physics-fixed boundary slope)
python code/seed_study_h1v2.py --seed 1 --encoding structured0

# Analytical Bilson-Hashimoto reconstruction
python code/generate_data_hp.py     # generate high-precision data
python code/full_reconstruction.py  # run full reconstruction

# Appendix verification (no data required)
python code/verify_appendix_a.py
python code/verify_appendix_ops.py
python code/check_bc_universality.py
```

## License

MIT



---

## G07 — CCC+TL (vm-lab)
- Repository: https://github.com/IgorSabirov/vm-lab
- Pinned commit: 9f57d11a156bdccf9baeebb288989b3c75938ae1
- Project directory: analysis/CCC_TL_REVIEW_20261112
- Retrieved: 2026-12-01
- README: README_NOT_FOUND in the immediate project directory listing. The repository-root README is captured separately under T09.


---

## G01 — additional README: Doxygen/README

- Repository: https://github.com/GRTLCollaboration/GRChombo
- Pinned commit: `37e659523830418b210acea1661dac0e00bb1b75`
- Retrieved: 2026-12-01
- README path: `Doxygen/README`
- Git blob SHA: `7b163a137997653f053faa81bcb6008b99083137`

### Full README

To create the doxygen documentation install doxygen and then execute doxygen doxygen_config in this directory.



---

## G01 — additional README: Examples/BinaryBH/README.md

- Repository: https://github.com/GRTLCollaboration/GRChombo
- Pinned commit: `37e659523830418b210acea1661dac0e00bb1b75`
- Retrieved: 2026-12-01
- README path: `Examples/BinaryBH/README.md`
- Git blob SHA: `9ed8368f6f03aa1372c0bd623605cc17252fd41b`

### Full README

# Using TwoPunctures initial data with this example

To build this example with [TwoPunctures](https://github.com/GRChombo/TwoPunctures)
initial data, set the environment variable `TWOPUNCTURES_SOURCE` to the Source
subdirectory of the local clone of the [TwoPunctures repository](https://github.com/GRChombo/TwoPunctures)
e.g.
```bash
export TWOPUNCTURES_SOURCE=/path/to/TwoPunctures/Source
```
Then, use `make` to build the `all-tp` target using a command such as
```bash
make all-tp -j 4
```
The created executable will have the filename
```
Main_BinaryBH_TP.<config>.ex
```

To stop using TwoPunctures, undefine the `TWOPUNCTURES_SOURCE` environment variable:
```bash
unset TWOPUNCTURES_SOURCE
```
Alternatively, you can avoid defining an environment variable by defining it in
the make command:
```bash
make all-tp -j 4 TWOPUNCTURES_SOURCE=/path/to/TwoPunctures/Source
```
Note that the parameter names for TwoPunctures initial data differ to that of
the vanilla example: see [params_two_punctures.txt](./params_two_punctures.txt)
for the parameter names.



---

## G01 — additional README: Examples/ScalarFieldBH/GRTresna_restart_setup/README.md

- Repository: https://github.com/GRTLCollaboration/GRChombo
- Pinned commit: `37e659523830418b210acea1661dac0e00bb1b75`
- Retrieved: 2026-12-01
- README path: `Examples/ScalarFieldBH/GRTresna_restart_setup/README.md`
- Git blob SHA: `fbafc535dc5e0e84bf07c0b4c6cb905781bd3bba`

### Full README

## Restarting from GRTresna and convergence testing 

GRTresna is the GRTL Collaboration code for solving the initial data constraints of GR. See [the GRTresna repository](https://github.com/GRTLCollaboration/GRTresna).

These parameters relate to the GRTresna [ScalarFieldBH example](https://github.com/GRTLCollaboration/GRTresna/tree/main/Examples/ScalarFieldBH). One should run the solver there, and use the output as a restart file for this evolution example. We also provide an example of how to perform a convergence test on the outputs, which is essential for verifying that things are working correctly. For more details see the [GRTresna wiki page](https://github.com/GRTLCollaboration/GRTresna/wiki/Convergence-testing).


---

## G01 — additional README: Examples/ScalarFieldCosmo/GRTresna_restart_setup/README.md

- Repository: https://github.com/GRTLCollaboration/GRChombo
- Pinned commit: `37e659523830418b210acea1661dac0e00bb1b75`
- Retrieved: 2026-12-01
- README path: `Examples/ScalarFieldCosmo/GRTresna_restart_setup/README.md`
- Git blob SHA: `42c9ef6ec3aa2e93b90bee566a66088a5e51491d`

### Full README

## Restarting from GRTresna and convergence testing 

GRTresna is the GRTL Collaboration code for solving the initial data constraints of GR. See [the GRTresna repository](https://github.com/GRTLCollaboration/GRTresna).

These parameters relate to the GRTresna [ScalarFieldCosmo example](https://github.com/GRTLCollaboration/GRTresna/tree/main/Examples/ScalarFieldCosmo). One should run the solver there, and use the output as a restart file for this evolution example. We also provide an example of how to perform a convergence test on the outputs, which is essential for verifying that things are working correctly. For more details see the [GRTresna wiki page](https://github.com/GRTLCollaboration/GRTresna/wiki/Convergence-testing).


---

## G02 — additional README: external/EffectiveSource/README.md

- Repository: https://github.com/sxs-collaboration/spectre
- Pinned commit: `275a4ae341c150e0b51b89007b3f1f52f1283a1b`
- Retrieved: 2026-12-01
- README path: `external/EffectiveSource/README.md`
- Git blob SHA: `8048ed412c3c09e2d9ccdeaac031921344836878`

### Full README

This is a modified version of https://github.com/barrywardell/EffectiveSource
(revision 07a31cedfcc895fbdaab47de88825234a03f7cec).
This code is licensed under MIT. The license can be found in LICENSE.md.

Summary of modifications:

- Added CMakeLists.txt.
- Added C++ compatibility header `effsource.hpp`.



---

## G02 — additional README: external/GravitationalEffectiveSource/README.md

- Repository: https://github.com/sxs-collaboration/spectre
- Pinned commit: `275a4ae341c150e0b51b89007b3f1f52f1283a1b`
- Retrieved: 2026-12-01
- README path: `external/GravitationalEffectiveSource/README.md`
- Git blob SHA: `9f0d74ca7bea82b3ae3c852f85c70acc0fb2fe02`

### Full README

This is a modified version of https://github.com/barrywardell/GravitationalEffectiveSource
(revision 4c73ea39b23bdf17bcc17dc28f980dabdd97dfec).
This repository is currently private (as of Jun 2025) and can be made available
upon request by the developers of the Black Hole Perturbation Toolkit
(https://bhptoolkit.org). A similar public repository but for the scalar (not
gravitational) effective source with more information is available at:
https://github.com/barrywardell/EffectiveSource.
This code is licensed under MIT. The license can be found in LICENSE.md.

Summary of modifications:

- Added CMakeLists.txt.
- Renamed `effsource.h` to `effsource_gr.h`.
- Added C++ compatibility header `effsource_gr.hpp`.



---

## G02 — additional README: external/SPHEREPACK/README.txt

- Repository: https://github.com/sxs-collaboration/spectre
- Pinned commit: `275a4ae341c150e0b51b89007b3f1f52f1283a1b`
- Retrieved: 2026-12-01
- README path: `external/SPHEREPACK/README.txt`
- Git blob SHA: `5fcae468d87c439c54cc38f2ff4a481d3bea5d84`

### Full README

This is a modified version of SPHEREPACK 3.2.
The SPHEREPACK 3.2 license can be found in LICENSE.txt.

Only 13 FORTRAN files, with the functionality we need for SpECTRE,
have been retained here.  The unmodified SPHEREPACK contains
additional files with more functionality than we need, and we do not
include these files, nor do we include the SPHEREPACK makefiles or
tests.

A summary of the modifications:

1) We have added our own Spherepack.hpp for #including SPHEREPACK
   subroutines into C/C++.
2) All computations were changed to double precision.
3) divgs, gradgs, shags, shsgs, slapgs, vhags, vhsgs, vrtgs, vtsgs now
   have the ability to loop over 'offsets' and do multiple
   computations at once with a single call to a SPHEREPACK function.
   This is useful if you have a (r,theta,phi) grid, and you need to do
   spherical transforms on (theta,phi) for multiple values of r.
4) Bugfix in vtsgs.f, where mmax was computed incorrectly if nlon is even.
5) shsgs and shags no longer have limitations on the size of the passed-in
   coefficient arrays 'a' and 'b'.  They also take additional arguments,
   'mdabmax, 'ndabmax'.  Coefficients that do not fit into the provided
   storage are ignored / treated as zero / not computed.   The same holds
   for coefficients with indices above {m,n}dabmax.  This allows for
   more efficient implementation of definite integrals, where now
   one can request computation of the l=0 coefficient only.   This also
   helps in changing resolution, since restriction or prolongation
   of the coefficient array is no longer (explicitly) needed.
6) Given that we so far do not need to call SPHEREPACK with symmetries
   (e.g. equatorial symmetry, octant symmetry, etc) enforced, the above
   changes were not tested with SPHEREPACK's symmetry options turned on.
   In order to avoid surprises, SPHEREPACK's symmetry options are disabled.
   If you need symmetries, please test them.



---

## G02 — additional README: external/brigand/README.md

- Repository: https://github.com/sxs-collaboration/spectre
- Pinned commit: `275a4ae341c150e0b51b89007b3f1f52f1283a1b`
- Retrieved: 2026-12-01
- README path: `external/brigand/README.md`
- Git blob SHA: `a05f5b450666d4572a5ea861bffc1936db4261dc`

### Full README

Brigand Meta-programming library
================================

![A brigand](https://raw.githubusercontent.com/wiki/edouarda/brigand/brigand_small.jpg)

[![Build Status](https://travis-ci.org/edouarda/brigand.svg?branch=master)](https://travis-ci.org/edouarda/brigand)

[![Build Status](https://ci.appveyor.com/api/projects/status/github/edouarda/brigand)](https://ci.appveyor.com/project/edouarda/brigand)

# Introduction

Brigand is a light-weight, fully functional, instant-compile time C++ 11 meta-programming library.

Everything you were doing with Boost.MPL can be done with Brigand. And if that's not the case, open an issue!

# Learning

Should you wish to learn more, feel free to [watch our Meeting C++ 2015 lightning talk](https://www.youtube.com/watch?v=B8XSDhWx7hY)!

Want more? Our [CppCon 2016 presentation](https://www.youtube.com/watch?v=ky0JdPh_LgE) explains in details the library concepts and goes through two concrete usages.

If you are looking to learn the concepts of metaprogramming, [have a look at our free e-book](http://www.oreilly.com/programming/free/practical-c-plus-plus-metaprogramming.csp).

# Tutorials

 * [Introduction](https://github.com/edouarda/brigand/wiki/Introduction)
 * [Algorithms](https://github.com/edouarda/brigand/wiki/Algorithms)
 * [Runtime](https://github.com/edouarda/brigand/wiki/Runtime)

# Documentation

The documentation is available [here](https://github.com/edouarda/brigand/wiki).

# Contributors

We'd like to thank the following contributors, in alphabetical order

 * Odin Holmes
 * Marek Kurdej
 * Jonathan Poelen


# Note:
The copy in this directory is based on upstream hash
9a86130c87479a38659edd7c0dda776a27f7077d.



---

## G02 — additional README: external/libsharp/README.md

- Repository: https://github.com/sxs-collaboration/spectre
- Pinned commit: `275a4ae341c150e0b51b89007b3f1f52f1283a1b`
- Retrieved: 2026-12-01
- README path: `external/libsharp/README.md`
- Git blob SHA: `8fc389389d24cbd22d9a7d984523254157f82ee7`

### Full README

# Development has moved

This repository has been archived and is only kept so that packages depending on
it have a cacnonical place to download the last version.

For new projects using spherical harmonic transforms we recommend to use
- `libsharp2` (https://gitlab.mpcdf.mpg.de/mtr/libsharp) if you need MPI
  functionality, or
- the `sht` component of https://gitlab.mpcdf.mpg.de/mtr/ducc if your project
  is written in modern C++ or Python, and you don't need MPI support within
  the transforms.

Both of the above libraries are successors to `libsharp` which are
significantly faster than the last `libsharp` version available here. Since the
switch to the new algorithms required slight changes to the API, we decided to
develop them in separate repositories and keep the original `libsharp`
repository unchanged.


# Libsharp

*IMPORTANT NOTE*: It appears that the default branch upon cloning from
github.com/dagss/libsharp was an outdated 'dagss' branch instead of
the 'master' branch. To get the latest copy,
please do `git checkout master; git pull`. New clones are no longer affected.

## Paper

https://arxiv.org/abs/1303.4945

## Compilation

GNU make is required for compilation.

Libsharp compilation has been successfully tested with GNU and Intel compilers.
When using gcc, version 4.x is required [1].
Since libsharp was written in standard C99, other compilers should work fine,
but SSE2/AVX support will most likely be deactivated.

If you obtained libsharp directly from the git repository, you will also
need a copy of the GNU autotools. In this case, run "autoconf" in libsharp's
main directory before any other steps.
For libsharp releases distributed as a .tar.gz file, this step is not necessary.

Afterwards, simply run "./configure"; if this fails, please refer to the output
of "./configure --help" for additional hints and, if necessary, provide
additional flags to the configure script.
Once the script finishes successfully, run "make"
(or "gmake"). This should install the compilation products in the
subdirectory "auto/".

Documentation can be created by the command "(g)make doc".
However this requires the doxygen application to be installed
on your system.
The documentation will be created in the subdirectory doc/.


[1] Some versions of the gcc 4.4.x release series contain a bug which causes
the compiler to crash during libsharp compilation. This appears to be fixed
in the gcc 4.4.7 release. It is possible to work around this problem by adding
the compiler flag "-fno-tree-fre" after the other optimization flags - the
configure script should do this automatically.



---

## G02 — additional README: external/libsharp/libfftpack/README

- Repository: https://github.com/sxs-collaboration/spectre
- Pinned commit: `275a4ae341c150e0b51b89007b3f1f52f1283a1b`
- Retrieved: 2026-12-01
- README path: `external/libsharp/libfftpack/README`
- Git blob SHA: `2c7e7cb4245476549f1be39ee92cea03db7ea1b6`

### Full README

ls_fft description:

This package is intended to calculate one-dimensional real or complex FFTs
with high accuracy and good efficiency even for lengths containing large
prime factors.
The code is written in C, but a Fortran wrapper exists as well.

Before any FFT is executed, a plan must be generated for it. Plan creation
is designed to be fast, so that there is no significant overhead if the
plan is only used once or a few times.

The main component of the code is based on Paul N. Swarztrauber's FFTPACK in the
double precision incarnation by Hugh C. Pumphrey
(http://www.netlib.org/fftpack/dp.tgz).

I replaced the iterative sine and cosine calculations in radfg() and radbg()
by an exact calculation, which slightly improves the transform accuracy for
real FFTs with lengths containing large prime factors.

Since FFTPACK becomes quite slow for FFT lengths with large prime factors
(in the worst case of prime lengths it reaches O(n*n) complexity), I
implemented Bluestein's algorithm, which computes a FFT of length n by
several FFTs of length n2>=2*n-1 and a convolution. Since n2 can be chosen
to be highly composite, this algorithm is more efficient if n has large
prime factors. The longer FFTs themselves are then computed using the FFTPACK
routines.
Bluestein's algorithm was implemented according to the description at
http://en.wikipedia.org/wiki/Bluestein's_FFT_algorithm.

Thread-safety:
All routines can be called concurrently; all information needed by ls_fft
is stored in the plan variable. However, using the same plan variable on
multiple threads simultaneously is not supported and will lead to data
corruption.



---

## G02 — additional README: external/libsharp/python/fake_pyrex/README

- Repository: https://github.com/sxs-collaboration/spectre
- Pinned commit: `275a4ae341c150e0b51b89007b3f1f52f1283a1b`
- Retrieved: 2026-12-01
- README path: `external/libsharp/python/fake_pyrex/README`
- Git blob SHA: `cf3f3ff2f1e93452ceb9ef1cee7c15724024ae54`

### Full README

This directory is here to fool setuptools into building .pyx files
even if Pyrex is not installed. See ../setup.py.


---

## G02 — additional README: external/slatec/README.txt

- Repository: https://github.com/sxs-collaboration/spectre
- Pinned commit: `275a4ae341c150e0b51b89007b3f1f52f1283a1b`
- Retrieved: 2026-12-01
- README path: `external/slatec/README.txt`
- Git blob SHA: `b4316868523b51e6aea3b61bd4dab07be72d47ac`

### Full README

These are routines from the public domain slatec library,
https://www.netlib.org/slatec

We include only routines that we use, not the entire library.

