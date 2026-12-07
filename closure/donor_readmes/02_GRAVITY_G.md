# 02_GRAVITY_G — README corpus

Retrieval date: 2026-12-01
Scope: only repository README files. No Wiki, documentation pages, papers, source code, or other files are included or substituted.
Inventory basis: `IgorSabirov/ToV/closure/donors.md`, gravity donor families; internal ToV implementation CCC+TL is excluded as requested.

## Collection manifest

| ID | Repository | Branch | README status |
|---|---|---|---|
| G01 | https://github.com/GRTLCollaboration/GRChombo | main | README_RETRIEVED |
| G02 | https://github.com/sxs-collaboration/spectre | develop | README_RETRIEVED |
| G03 | https://github.com/GRTLCollaboration/engrenage | main | README_RETRIEVED |
| G04 | https://github.com/GRTLCollaboration/GRDzhadzha | main | README_RETRIEVED |
| G05 | https://github.com/anderslogg/geco | main | README_RETRIEVED |
| G06 | https://github.com/LisaGlaser/IsingCauset | master | README_RETRIEVED |
| G08 | https://github.com/Quantum-Cosmos-Lab/Ising-spin-networks | main | README_RETRIEVED |
| G09 | https://github.com/Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks | main | README_RETRIEVED |
| G10 | https://github.com/gyoto/Gyoto | master | README_RETRIEVED |
| G11 | https://github.com/vesofilev/holographic_ee_wl | main | README_RETRIEVED |

---

## G01 — GRTLCollaboration/GRChombo

- Repository: https://github.com/GRTLCollaboration/GRChombo
- Branch: main
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/GRTLCollaboration/GRChombo/blob/main/README.md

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

## G02 — sxs-collaboration/spectre

- Repository: https://github.com/sxs-collaboration/spectre
- Branch: develop
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/sxs-collaboration/spectre/blob/develop/README.md

[//]: # (Distributed under the MIT License.)
[//]: # (See LICENSE.txt for details.)

[![license](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/sxs-collaboration/spectre/blob/develop/LICENSE.txt)
[![Standard](https://img.shields.io/badge/c%2B%2B-20-blue.svg)](https://en.wikipedia.org/wiki/C%2B%2B#Standardization)
[![Build Status](https://github.com/sxs-collaboration/spectre/workflows/Tests/badge.svg?branch=develop)](https://github.com/sxs-collaboration/spectre/actions)
[![codecov](https://codecov.io/gh/sxs-collaboration/spectre/graph/badge.svg?token=yyJ3uBPUE2)](https://codecov.io/gh/sxs-collaboration/spectre)
[![release](https://img.shields.io/badge/release-v2026.11.17-informational)](https://github.com/sxs-collaboration/spectre/releases/tag/v2026.11.17)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.24326626.svg)](https://doi.org/10.5281/zenodo.24326626)

![banner](https://raw.githubusercontent.com/sxs-collaboration/spectre/e11d217ffb0a6b570eaeb8f9205f489cd6522528/docs/Images/banner.png)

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

## G03 — GRTLCollaboration/engrenage

- Repository: https://github.com/GRTLCollaboration/engrenage
- Branch: main
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/GRTLCollaboration/engrenage/blob/main/README.md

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

## G04 — GRTLCollaboration/GRDzhadzha

- Repository: https://github.com/GRTLCollaboration/GRDzhadzha
- Branch: main
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/GRTLCollaboration/GRDzhadzha/blob/main/README.md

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

## G05 — anderslogg/geco

- Repository: https://github.com/anderslogg/geco
- Branch: main
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/anderslogg/geco/blob/main/README.md

# GECo - Gothenburg Einstein solver Collection

GECo is a collection of solvers for the Einstein-Vlasov equations
developed at Chalmers University of Technology / University of
Gothenburg.

## Documentation

* [Introduction](https://github.com/anderslogg/geco/blob/2a11e1b0eebab5fcc59be7b03d8f58c2b0d84758/docs/introduction.md)
* [Installation](https://github.com/anderslogg/geco/blob/2a11e1b0eebab5fcc59be7b03d8f58c2b0d84758/docs/installation.md)
* [Usage](https://github.com/anderslogg/geco/blob/2a11e1b0eebab5fcc59be7b03d8f58c2b0d84758/docs/usage.md)

## Authors

GECo is written by Ellery Ames (<ellery.ames@humboldt.edu>) and Anders Logg (<logg@chalmers.se>)

with valuable theoretical / modeling / algorithmic input from Håkan Andreasson (<hand@chalmers.se>).

and contributions to postprocessing capabilities by Eric Malekos.

## Citing GECo

If you use GECo in your work please cite the following papers:

    @article{GECo2016,
        author = {Ames, Ellery and Andr{\'e}asson, H{\aa}kan and Logg, Anders},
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

## G06 — LisaGlaser/IsingCauset

- Repository: https://github.com/LisaGlaser/IsingCauset
- Branch: master
- README path: README
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/LisaGlaser/IsingCauset/blob/master/README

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

## G08 — Quantum-Cosmos-Lab/Ising-spin-networks

- Repository: https://github.com/Quantum-Cosmos-Lab/Ising-spin-networks
- Branch: main
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/Quantum-Cosmos-Lab/Ising-spin-networks/blob/main/README.md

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

## G09 — Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks

- Repository: https://github.com/Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks
- Branch: main
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/Quantum-Cosmos-Lab/Tensor-network-representation-of-Ising-spin-networks/blob/main/README.md

# Tensor network representation of Ising spin networks

This repository contains materials related to the article: G. Czelusta, J. Mielczarek, From $SU(2)$ holonomies to holographic duality via tensor networks, [arXiv:2410.18812](https://arxiv.org/pdf/2410.18812)
- **BlocksDefinitions.py** - explicit definitions of the operators $A, B, C, D, E, A', B'$ in the PennyLane framework
- **BlocksTests.ipynb** - tests of agreement between circuits and analitically obtained tensors
- **Functions.py** - additional functions
- **Pentagram.ipynb** - example of construction and transfer of spin network as a quantum circuit
- **BulkBoundaryMap.ipynb** - example of application our method to computations in the bulk-boundary map framework

---

## G10 — gyoto/Gyoto

- Repository: https://github.com/gyoto/Gyoto
- Branch: master
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/gyoto/Gyoto/blob/master/README.md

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

Refer to the file [INSTALL.Gyoto.md](https://github.com/gyoto/Gyoto/blob/6ae21dad7748662f46cb694698405b9358b1b993/INSTALL.Gyoto.md) for building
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

## G11 — vesofilev/holographic_ee_wl

- Repository: https://github.com/vesofilev/holographic_ee_wl
- Branch: main
- README path: README.md
- Retrieved: 2026-12-01
- Status: README_RETRIEVED
- Source: https://github.com/vesofilev/holographic_ee_wl/blob/main/README.md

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

