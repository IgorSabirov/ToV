# M — Материя и многочастичные системы

README-only сборник пяти исходных проектов блока M. Дата получения всех материалов: 2026-12-01. Тексты ниже воспроизводятся полностью, без пересказа. Включены только README; исходный код и документация в этот файл не входят.

## Реестр источников

| ID | Проект | Репозиторий | Ветка / commit | README path | Blob SHA |
|---|---|---|---|---|---|
| M01 | Точная диагонализация и квантовая динамика | https://github.com/QuSpin/QuSpin | `master` / `5bf9e5b266e6d8b70e5cf5973c7c7d59d62e412f` | `README.md` | `d79f5bec7a2b2ccdbb92d4f89ed9c4bfbf70f946` |
| M02 | DMRG и матричные произведения состояний; официальный текущий репозиторий проекта ITensorMPS | https://github.com/ITensor/ITensorMPS.jl | `main` / `2a98a9902948f8e07bc52dcf07a8a81a9f3caac5` | `README.md` | `e20b1da707a6815019c2d74af15455a1ee910d23` |
| M03 | Атомные синтетические измерения | https://github.com/dgenkina/Synthetic-Dimensions | `master` / `3ef97e80985c638bf29f76491a498c5fd7af891a` | `README.md` | `e88424f63dc7513c8e96ab2d1aeca0b9035428be` |
| M05 | Римановы многообразия, геодезические и метрики | https://github.com/geomstats/geomstats | `main` / `a426b2d27c499cc2450cc3e486fbbfe4544eae1b` | `README.rst` | `86460985929573361b795dd94f4a7a787cdc333c` |
| M04 | D. Genkina Thesis — гамильтонианы, расчёты зон, массивы и скрипты | https://github.com/dgenkina/Thesis | `master` / `6f04e52e197cd7d30f7519fd61f9c739dbef5e5d` | `README_NOT_FOUND` | — |

## M01 — QuSpin

**Repository:** https://github.com/QuSpin/QuSpin  
**Branch:** `master`  
**Commit:** `5bf9e5b266e6d8b70e5cf5973c7c7d59d62e412f`  
**Retrieved:** 2026-12-01  
**README:** `README.md`  
**Blob SHA:** `d79f5bec7a2b2ccdbb92d4f89ed9c4bfbf70f946`

# **QuSpin**

QuSpin is an open-source Python package for exact diagonalization and quantum dynamics of arbitrary boson, fermion and spin many-body systems. QuSpin supports the use of various (user-defined) symmetries for one and higher-dimensional lattice systems, (imaginary) time evolution following arbitrary user-specified driving protocols, constrained Hilbert spaces, and parallel sparse linear algebra tools.

The complete ***Documentation*** for QuSpin (including a number of recent tutorials) can be found at 

[http://quspin.github.io/QuSpin/](http://quspin.github.io/QuSpin/)

***Examples*** with python scripts and Jupyter notebooks which show how to use QuSpin can be downloaded at 

http://quspin.github.io/QuSpin/Examples.html

For an ***indepth introduction*** to the package, check out the following papers:
* [SciPost Phys. __2__, 003 (2017)](https://scipost.org/10.21468/SciPostPhys.2.1.003)
* [SciPost Phys. __7__, 020 (2019)](https://scipost.org/10.21468/SciPostPhys.7.2.020)

QuSpin wraps Scipy, Numpy, and custom C++/Cython libraries together to offer state-of-the art exact diagonalization calculations. The interface allows the user to define any many-body (and single particle) Hamiltonian which can be constructed from local single-particle operators. It also gives the user the flexibility of accessing many pre-defined symmetries in 1d (e.g. translation, reflection, spin inversion), as well as user-defined symmetry based on elementary transformations, such as site and spin flips. Moreover, there are convenient built-in ways to specify the time and parameter dependence of operators in the Hamiltonian, which is interfaced with user-friendly routines to solve the time dependent Schrödinger equation numerically. All the Hamiltonian data is stored either using Scipy's [sparse matrix](http://docs.scipy.org/doc/scipy/reference/sparse.html) library for sparse Hamiltonians or dense Numpy [arrays](http://docs.scipy.org/doc/numpy/reference/index.html) which allows the user to access any powerful Python scientific computing tools.


# **Contents**
--------
* [Installation](#installation)
  * [automatic install](#automatic-install)
  * [developer install](#developer-install)
  * [updating the package](#updating-the-package)
* [Documentation](#documentation)


# **Installation**

### **automatic install**

The latest version of the package has the compiled modules written in [Cython](cython.org) which has made the code far more portable across different platforms. We will support precompiled version of the package for Linux, OS X and Windows 64-bit systems. The automatic installation of QuSpin requires the [pip](https://pypi.org/project/pip/) package manager for Python. Once pip has been installed, all one has to do to install QuSpin is run:
```
$ pip install quspin
```
This will install the latest version on your computer. Right now the package is in its beta stages and so it may not be available for installation on all platforms using this method. In such a case one can also manually install the package.

OpenMP support is automatically built in starting from QuSpin 1.0.0. 


### **developer install**


Clone the [QuSpin Workspace](https://github.com/QuSpin/QuSpin-workspace) repository:
```
$ git clone https://github.com/QuSpin/QuSpin-workspace
```

Initialize the submodules to pull the code:
```
$ git submodule init 
$ git submodule update
```
  
You will see three directories, each pointing to its own repository:
  * [sparse parallel tools extension](https://github.com/QuSpin/parallel-sparse-tools) which contains the cpp code for the `tools` module;
  * [QuSpin extension](https://github.com/QuSpin/QuSpin-Extensions) which contains the cpp code for the basis modules;
  * [QuSpin](https://github.com/QuSpin/QuSpin) with the quspin python package that uses the other two modules. 

Create a python>3.9 virtual environment. This can be done using [miniconda](http://conda.pydata.org/miniconda.html), or using python itself:
```
$ cd QuSpin-workspace/
$ python3 -m venv .quspin_env
```

Activate the environment:
```
$ source .quspin_env/bin/activate 
```

Double check if the python and pip binaries point to the environment path:
```
$ which python
$ which pip
```

Install extension modules (may take a bit of time to build the cpp code):
```
$ pip install -e parallel-sparse-tools/ -v
$ pip install -e QuSpin-Extensions/ -v
$ pip install -e QuSpin/ -v
```

**NOTE:** you don't necessarily need to install all three extension modules: e.g., if you only want to contribute changes to the main QuSpin module which requires just `python`, you can simply run `pip install -e QuSpin/ -v` and ignore the other two.  


Make sure you add an exhaustive test to test any code you want to add to the package. To run unit tests, you can use pytest:
```
$ pip install pytest
$ cd QuSpin-workspace/QuSpin/tests
$ pytest  `# runs all tests in all subdirectories`
$ pytest test_specific.py
```

Make sure you also comment your code and add a your new public functions to the documentation. For the documentation, you need to install in addition:
```
$ pip install -U sphinx
$ pip install numpydoc
$ pip install sphinx-rtd-theme
$ pip install sphinx-rtd-size
```

To build the documentation, do:
```
$ cd QuSpin-workspace/QuSpin/sphinx/
$ rm ./source/generated/*   `# removes previously generated doc files`
$ make clean
$ make html
$ open _build/html/index.html
```


### **updating the package**

To update the package with pip, all one has to do is run the command.
```
$ pip install --upgrade quspin
```

# **Documentation**

The complete QuSpin documentation can be found under

[http://quspin.github.io/QuSpin/](http://quspin.github.io/QuSpin/)


---

## M02 — ITensorMPS

**Originally listed repository:** https://github.com/ITensor/ITensorMPS  
**Original URL status:** repository path returns HTTP 404; no README can be retrieved from that exact repository name.  
**Current upstream repository used for the README:** https://github.com/ITensor/ITensorMPS.jl  
**Branch:** `main`  
**Commit:** `2a98a9902948f8e07bc52dcf07a8a81a9f3caac5`  
**Retrieved:** 2026-12-01  
**README:** `README.md`  
**Blob SHA:** `e20b1da707a6815019c2d74af15455a1ee910d23`

# ITensorMPS.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://docs.itensor.org/ITensorMPS/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://docs.itensor.org/ITensorMPS/dev/)
[![Build Status](https://github.com/ITensor/ITensorMPS.jl/actions/workflows/Tests.yml/badge.svg?branch=main)](https://github.com/ITensor/ITensorMPS.jl/actions/workflows/Tests.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/ITensor/ITensorMPS.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/ITensor/ITensorMPS.jl)
[![Code Style](https://img.shields.io/badge/code_style-ITensor-purple)](https://github.com/ITensor/ITensorFormatter.jl)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

Finite MPS and MPO methods based on the Julia version of [ITensor](https://www.itensor.org) ([ITensors.jl](https://github.com/ITensor/ITensors.jl)). See the [ITensorMPS.jl documentation](https://docs.itensor.org/ITensorMPS) for more details.

## Support

<picture>
  <source media="(prefers-color-scheme: dark)" width="20%" srcset="docs/src/assets/CCQ-dark.png">
  <img alt="Flatiron Center for Computational Quantum Physics logo." width="20%" src="docs/src/assets/CCQ.png">
</picture>


ITensorMPS.jl is supported by the Flatiron Institute, a division of the Simons Foundation.

## News

### ITensorMPS.jl v0.4 release notes

#### Breaking changes

`TimeDependentSum` and `to_vec` have been removed. Most users should not be affected, as these were experimental/internal helpers used together with external ODE solvers.

### ITensorMPS.jl v0.3 release notes

All MPS/MPO code from [ITensors.jl](https://github.com/ITensor/ITensors.jl) and [ITensorTDVP.jl](https://github.com/ITensor/ITensorTDVP.jl) has been moved into this repository and this repository now relies on ITensors.jl v0.7 and above. All of the MPS/MPO functionality that was previously in ITensors.jl and ITensorTDVP.jl will be developed here from now on. For users of this repository, this change should not break any code, though please let us know if you have any issues.

#### Upgrade guide

If you are using any MPS/MPO functionality of ITensors.jl, such as the `MPS` and `MPO` types or constructors thereof (like `random_mps`), `OpSum`, `siteinds`, `dmrg`, `apply`, etc. you should install the ITensorMPS.jl package with `import Pkg; Pkg.add("ITensorMPS")` and add `using ITensorMPS` to your code. Additionally, if you are currently using [ITensorTDVP.jl](https://github.com/ITensor/ITensorTDVP.jl), you should replace `using ITensorTDVP` with `using ITensorMPS` in your code.

### ITensorMPS.jl v0.2.1 release notes

#### New features

This release introduces a new (experimental) function `expand` for performing global Krylov expansion based on [arXiv:2005.06104](https://arxiv.org/abs/2005.06104). It is a re-export of the `expand` function introduced in ITensorTDVP.jl v0.4.1, see the [ITensorTDVP.jl v0.4.1 release notes](https://github.com/ITensor/ITensorTDVP.jl/tree/main?tab=readme-ov-file#itensortdvpjl-v041-release-notes) for more details.

### ITensorMPS.jl v0.2 release notes

#### Breaking changes

ITensorMPS.jl v0.2 has been released, which is a breaking release. It updates to using ITensorTDVP.jl v0.4, which has a number of breaking changes to the `tdvp`, `linsolve`, and `dmrg_x` functions. See the [ITensorTDVP.jl v0.4 release notes](https://github.com/ITensor/ITensorTDVP.jl/blob/main/README.md#itensortdvpjl-v04-release-notes) for details.

## Example DMRG Calculation

DMRG is an iterative algorithm for finding the dominant
eigenvector of an exponentially large, Hermitian matrix.
It originates in physics with the purpose of finding
eigenvectors of Hamiltonian (energy) matrices which model
the behavior of quantum systems.

````julia
using ITensorMPS
using ITensors
let
    # Create 100 spin-one indices
    N = 100
    sites = siteinds("S=1", N)

    # Input operator terms which define
    # a Hamiltonian matrix, and convert
    # these terms to an MPO tensor network
    # (here we make the 1D Heisenberg model)
    os = OpSum()
    for j in 1:(N - 1)
        os += "Sz", j, "Sz", j + 1
        os += 0.5, "S+", j, "S-", j + 1
        os += 0.5, "S-", j, "S+", j + 1
    end
    H = MPO(os, sites)

    # Create an initial random matrix product state
    psi0 = random_mps(sites)

    # Plan to do 5 passes or 'sweeps' of DMRG,
    # setting maximum MPS internal dimensions
    # for each sweep and maximum truncation cutoff
    # used when adapting internal dimensions:
    nsweeps = 5
    maxdim = [10, 20, 100, 100, 200]
    cutoff = 1.0e-10

    # Run the DMRG algorithm, returning energy
    # (dominant eigenvalue) and optimized MPS
    energy, psi = dmrg(H, psi0; nsweeps, maxdim, cutoff)
    println("Final energy = $energy")

    nothing
end

# output

# After sweep 1 energy=-137.954199761732 maxlinkdim=9 maxerr=2.43E-16 time=9.356
# After sweep 2 energy=-138.935058943878 maxlinkdim=20 maxerr=4.97E-06 time=0.671
# After sweep 3 energy=-138.940080155429 maxlinkdim=92 maxerr=1.00E-10 time=4.522
# After sweep 4 energy=-138.940086009318 maxlinkdim=100 maxerr=1.05E-10 time=11.644
# After sweep 5 energy=-138.940086058840 maxlinkdim=96 maxerr=1.00E-10 time=12.771
# Final energy = -138.94008605883985
````

You can find more examples of running `dmrg` and related algorithms [here](https://github.com/ITensor/ITensorMPS.jl/tree/main/examples).

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*



---

## M03 — Synthetic Dimensions

**Repository:** https://github.com/dgenkina/Synthetic-Dimensions  
**Branch:** `master`  
**Commit:** `3ef97e80985c638bf29f76491a498c5fd7af891a`  
**Retrieved:** 2026-12-01  
**README:** `README.md`  
**Blob SHA:** `e88424f63dc7513c8e96ab2d1aeca0b9035428be`

Raman


---

## M04 — D. Genkina Thesis

**Repository:** https://github.com/dgenkina/Thesis  
**Branch:** `master`  
**Commit:** `6f04e52e197cd7d30f7519fd61f9c739dbef5e5d`  
**Retrieved:** 2026-12-01  
**README status:** `README_NOT_FOUND`

Проверены корневые варианты `README.md`, `README.rst`, `readme.md` и `README.txt`; GitHub Contents API вернул 404 для каждого. Репозиторий доступен, но корневой README этими проверками не обнаружен. Поиск GitHub по индексируемым файлам не вернул README-путь; отсутствие вложенных README не объявляется доказанным без полного рекурсивного дерева.

---

## M05 — geomstats

**Repository:** https://github.com/geomstats/geomstats  
**Branch:** `main`  
**Commit:** `a426b2d27c499cc2450cc3e486fbbfe4544eae1b`  
**Retrieved:** 2026-12-01  
**README:** `README.rst`  
**Blob SHA:** `86460985929573361b795dd94f4a7a787cdc333c`

.. image:: logo.png
  :width: 730
  :alt: Geomstats logo

**Geomstats** is a Python package for computations, statistics, machine learning and deep learning on manifolds. 

The package is organized into two main modules: *geometry* and *learning*. 
The module *geometry* implements differential geometry: manifolds, Lie groups, fiber bundles, shape spaces, information manifolds, Riemannian metrics, and more. 
The module *learning* implements statistics and learning algorithms for data on manifolds. Users can choose between backends: NumPy, Autograd or PyTorch.

.. list-table::
   :header-rows: 0

   * - **Code**
     - |PyPI version|\ |Downloads|\  |Zenodo|\
   * - **Continuous Integration**
     - |Build Status|\ |python|\
   * - **Code coverage (np, autograd, torch)**
     - |Coverage Status np|\ |Coverage Status autograd|\ |Coverage Status torch|
   * - **Documentation**
     - |doc|\  |binder|\ |tutorial|\
   * - **Community**
     - |contributions|\  |Slack|\  |Twitter|\

Keep in touch with the community by joining us on our `slack workspace <https://join.slack.com/t/geomstats/shared_invite/zt-15t8k0q7r-Duxt6j6aA3rDOIms2Vd~RQ>`__!

**NEWS**:

- 2025: Discover our `shape module`, and its paper `Learning from landmarks, curves, surfaces, and shapes in Geomstats
 <https://arxiv.org/abs/2406.10437>`_ by Luis Pereira, Alice Le Brigant, Adele Myers, Emmanuel Hartman, Amil Khan, Malik Tuerkoen, Trey Dold, Mengyang Gu, Pablo Suárez-Serrato, and Nina Miolane, published in the ACM Transactions of Mathematical Software.

- 2023: Discover our `information_geometry module <https://github.com/geomstats/geomstats/tree/main/geomstats/information_geometry>`_ , and its paper `Parametric information geometry with the package Geomstats <https://dl.acm.org/doi/abs/10.1145/3627538>`_ by Alice Le Brigant, Jules Deschamps, Antoine Collas, and Nina Miolane, published in the ACM Transactions of Mathematical Software.

- 2023: Discover our foundational paper `Introduction to Riemannian Geometry and Geometric Statistics: From Basic Theory to Implementation with Geomstats <https://www.nowpublishers.com/article/Details/MAL-098>`_ by Nicolas Guigui, Nina Miolane and Xavier Pennec, published in Foundations and Trends in Machine Learning.

- 2021-2022: The white papers summarizing the findings from our ICLR 2021 and 2022 challenges of computational differential geometry and topology are available `here (2021) <https://arxiv.org/abs/2108.09810>`__ and `here (2022) <https://arxiv.org/abs/2206.09048>`_.

-  To get an overview of ``geomstats``, see our `introductory
   video <https://www.youtube.com/watch?v=Ju-Wsd84uG0&list=PLYx7XA2nY5GejOB1lsvriFeMytD1-VS1B&index=3>`__.
- To understand how ``geomstats`` is built, check out `these slides <https://drive.google.com/file/d/1YxeGeLXrJdVQLBJQ-SYPirQ7V_UisqUw/view?usp=sharing>`__.
-  To get started with ``geomstats``, see the
   `examples <https://github.com/geomstats/geomstats/tree/main/examples>`__
   and
   `notebooks <https://github.com/geomstats/geomstats/tree/main/notebooks>`__
   directories.
-  The documentation of ``geomstats`` can be found on the `documentation
   website <https://geomstats.github.io/>`__.
- Interested in information geometry? Go to our `information_geometry <https://github.com/geomstats/geomstats/tree/main/geomstats/information_geometry>`_ module.
-  To follow the scientific literature on geometric statistics, follow
   our twitter-bot `@geomstats <https://twitter.com/geomstats>`__!


Citing Geomstats
================

If you find ``geomstats`` useful, please kindly cite:

- `Geomstats: A Python Package for Riemannian Geometry in Machine Learning (JMLR 2020) <http://jmlr.org/papers/v21/19-027.html>`__

- `Introduction to Riemannian Geometry and Geometric Statistics: from Basic Theory to Implementation with Geomstats (FnT ML 2023) <https://www.nowpublishers.com/article/Details/MAL-098>`__

- `Parametric information geometry with the package Geomstats (ACM TOMS 2023) <https://arxiv.org/abs/2211.11643>`__

- `Learning from landmarks, curves, surfaces, and shapes in Geomstats (ACM TOMS 2025) <https://arxiv.org/abs/2406.10437>`__


::

    @article{JMLR:v21:19-027,
      author  = {Nina Miolane and Nicolas Guigui and Alice Le Brigant and Johan Mathe and Benjamin Hou and Yann Thanwerdas and Stefan Heyder and Olivier Peltre and Niklas Koep and Hadi Zaatiti and Hatem Hajri and Yann Cabanes and Thomas Gerald and Paul Chauchat and Christian Shewmake and Daniel Brooks and Bernhard Kainz and Claire Donnat and Susan Holmes and Xavier Pennec},
      title   = {Geomstats:  A Python Package for Riemannian Geometry in Machine Learning},
      journal = {Journal of Machine Learning Research},
      year    = {2020},
      volume  = {21},
      number  = {223},
      pages   = {1-9},
      url     = {http://jmlr.org/papers/v21/19-027.html}
    }

    @article{miolane2020introduction,
      title     = {Introduction to geometric learning in python with geomstats},
      author    = {Miolane, Nina and Guigui, Nicolas and Zaatiti, Hadi and Shewmake, Christian and Hajri, Hatem and Brooks, Daniel and Le Brigant, Alice and Mathe, Johan and Hou, Benjamin and Thanwerdas, Yann and others},
      journal   = {SciPy 2020-19th Python in Science Conference},
      pages     = {48--57},
      year      = {2020},
      url       = {https://proceedings.scipy.org/articles/Majora-342d178e-007.pdf}
    }

    @article{guigui2023introduction,
      author  = {Guigui, Nicolas and Miolane, Nina and Pennec, Xavier and others},
      title   = {Introduction to riemannian geometry and geometric statistics: from basic theory to implementation with geomstats},
      journal = {Foundations and Trends{\textregistered} in Machine Learning},
      volume  = {16},
      number  = {3},
      pages   = {329--493},
      year    = {2023},
      publisher = {Now Publishers, Inc.}
      url     = {https://www.nowpublishers.com/article/Details/MAL-098}
   }

    @article{le2023parametric,
      author  = {Le Brigant, Alice and Deschamps, Jules and Collas, Antoine and Miolane, Nina},
      title   = {Parametric information geometry with the package Geomstats},
      journal = {ACM Transactions on Mathematical Software},
      volume  = {49},
      number  = {4},
      pages   = {1--26},
      year    = {2023},
      publisher = {ACM New York, NY}
      
  }

    @article{pereira2025learning,
      title   = {Learning from landmarks, curves, surfaces, and shapes in Geomstats},
      author  = {Pereira, Lu{\'\i}s F and Brigant, Alice Le and Myers, Adele and Hartman, Emmanuel and Khan, Amil and Tuerkoen, Malik and Dold, Trey and Gu, Mengyang and Su{\'a}rez-Serrato, Pablo and Miolane, Nina},
      journal = {ACM Transactions on Mathematical Software},
      year    = {2025},
      publisher = {ACM New York, NY}

- and `Geomstats software version <https://doi.org/10.5281/zenodo.4624475>`__ (citation automatically generated by Zenodo at the bottom right of this link).

We would sincerely appreciate citations to both the original research paper and the software version, to acknowledge authors who started the codebase and made the library possible, together with the crucial work of all contributors who are continuously implementing pivotal new geometries and important learning algorithms, as well as refactoring, testing and documenting the code to democratize geometric statistics and (deep) learning and foster reproducible research in this field.

Install geomstats via pip3
--------------------------

From a terminal (OS X & Linux), you can install geomstats and its
requirements with ``pip3`` as follows:

::

    pip3 install geomstats

This method installs the latest version of geomstats that is uploaded on
PyPi. Note that geomstats is only available with Python3.

Install geomstats via conda
---------------------------

From a terminal (OS X & Linux) or an Anaconda prompt (Windows), you can install geomstats and its
requirements with ``conda`` as follows:

::

    conda install -c conda-forge geomstats

This method installs the latest version of geomstats that is uploaded on
conda-forge. Note that geomstats is only available with Python3.

Install geomstats via Git
-------------------------

From a terminal (OS X & Linux), you can install geomstats and its
requirements via ``git`` as follows:

::

    git clone https://github.com/geomstats/geomstats.git
    cd geomstats
    pip3 install .

This method installs the latest GitHub version of geomstats.


Note that this only installs the minimum requirements. To add the optional,
development, continuous integration and documentation requirements,
refer to the file ``pyproject.toml``.

Install geomstats : Developers
------------------------------

Developers should git clone the main branch of this repository, together with the development requirements
and the optional requirements to enable ``autograd`` and ``pytorch`` backends:

::

    pip3 install geomstats[dev,opt]

Additionally, we recommend installing our pre-commit hook, to ensure that your code
follows our Python style guidelines:

::

    pre-commit install


Choose the backend
------------------

Geomstats can run seamlessly with ``numpy``, ``autograd`` or
``pytorch``. Note that ``autograd`` and ``pytorch`` and requirements are
optional, as geomstats can be used with ``numpy`` only. By default, the
``numpy`` backend is used. The visualizations are only available with
this backend.

To get the ``autograd`` and ``pytorch`` versions compatible with
geomstats, install the optional requirements:

::

    pip3 install geomstats[opt]

To install only the requirements for a given backend do:

::

    pip3 install geomstats[<backend_name>]

You can choose your backend by setting the environment variable
``GEOMSTATS_BACKEND`` to ``numpy``, ``autograd`` or ``pytorch``, and
importing the ``backend`` module. From the command line:

::

    export GEOMSTATS_BACKEND=<backend_name>

and in the Python3 code:

::

    import geomstats.backend as gs

Getting started
---------------

To use ``geomstats`` for learning algorithms on Riemannian manifolds,
you need to follow three steps:

* instantiate the manifold of interest,
* instantiate the learning algorithm of interest,
* run the algorithm.

The data should be represented by a ``gs.array``. This structure
represents numpy arrays, autograd or pytorch tensors, depending on the
choice of backend.

The following code snippet shows the use of tangent Principal Component
Analysis on simulated ``data`` on the space of 3D rotations.

.. code:: python

    from geomstats.geometry.special_orthogonal import SpecialOrthogonal
    from geomstats.learning.pca import TangentPCA

    so3 = SpecialOrthogonal(n=3, point_type="vector")

    data = so3.random_uniform(n_samples=10)

    tpca = TangentPCA(space=so3, n_components=2)
    tpca = tpca.fit(data)
    tangent_projected_data = tpca.transform(data)

All geometric computations are performed behind the scenes. The user
only needs a high-level understanding of Riemannian geometry. Each
algorithm can be used with any of the manifolds and metric implemented
in the package.

To see additional examples, go to the
`examples <https://github.com/geomstats/geomstats/tree/main/examples>`__
or
`notebooks <https://github.com/geomstats/geomstats/tree/main/notebooks>`__
directories.

Contributing
------------

See our
`contributing <https://github.com/geomstats/geomstats/blob/main/docs/contributing/index.rst>`__
guidelines!

Interested? Contact us and join the next hackathons. Previous Geomstats events include:

-  January 2020: hackathon at Inria Sophia-Antipolis, Nice, France
-  April 2020: remote online hackathon
-  March - April 2021: hackathon, hybrid at Inria Sophia-Antipolis / remotely with contributors from around the world
-  July 2021: hackathon at the Geometric Science of Information (GSI) conference, Paris, France
-  August 2021: international Coding Challenge at the International Conference on Learning Representations (ICLR), remotely
-  December 2021: fixit hackathon at the Sorbonne Center for Artificial Intelligence, Paris, France.
-  February 2022: hackathon, hybrid at Inria Sophia-Antipolis / remotely with contributors from around the world
-  April 2022: in-person hackathon at the Villa Cynthia, Saint Raphael, France.
-  April 2022: international Coding Challenge at the International Conference on Learning Representations (ICLR), remotely.
-  June 2022: hackathon at the University of Washington (UW).
-  October 17-21, 2022: hackathon during the trimester `Geometry and Statistics in Data Sciences <https://indico.math.cnrs.fr/category/498/>`__, in Paris.


Acknowledgements
----------------

This work is supported by:

-  the National Science Foundation (grant 2313150).
-  the National Science Foundation (NSF CAREER award, grant 2240158).
-  the Inria-Stanford associated team `GeomStats <http://www-sop.inria.fr/asclepios/projects/GeomStats/>`__,
-  the European Research Council (ERC) under the European Union's Horizon 2020 research and innovation program (grant agreement `G-Statistics <https://team.inria.fr/epione/en/research/erc-g-statistics/>`__ No. 786854),
-  the French society for applied and industrial mathematics (`SMAI <http://smai.emath.fr/>`__),
-  the National Science Foundation (grant NSF DMS RTG 1501767).

.. |Twitter| image:: https://img.shields.io/twitter/follow/geomstats?label=Follow%20%40geomstats%20%20%20%20&style=social
   :target: https://twitter.com/geomstats
.. |PyPI version| image:: https://badge.fury.io/py/geomstats.svg
   :target: https://badge.fury.io/py/geomstats
.. |Build Status| image:: https://github.com/geomstats/geomstats/actions/workflows/test.yml/badge.svg
   :target: https://github.com/geomstats/geomstats/actions/workflows/test.yml
.. |Slack| image:: https://img.shields.io/badge/Slack-Join-yellow
   :target: https://join.slack.com/t/geomstats/shared_invite/zt-15t8k0q7r-Duxt6j6aA3rDOIms2Vd~RQ
.. |Coverage Status np| image:: https://codecov.io/gh/geomstats/geomstats/branch/main/graph/badge.svg?flag=numpy
   :target: https://codecov.io/gh/geomstats/geomstats
.. |Coverage Status autograd| image:: https://codecov.io/gh/geomstats/geomstats/branch/main/graph/badge.svg?flag=autograd
   :target: https://codecov.io/gh/geomstats/geomstats
.. |Coverage Status torch| image:: https://codecov.io/gh/geomstats/geomstats/branch/main/graph/badge.svg?flag=pytorch
   :target: https://codecov.io/gh/geomstats/geomstats
.. |Zenodo| image:: https://zenodo.org/badge/108200238.svg
   :target: https://zenodo.org/badge/latestdoi/108200238
.. |Downloads| image:: https://static.pepy.tech/personalized-badge/geomstats?period=total&units=international_system&left_color=grey&right_color=brightgreen&left_text=Downloads
   :target: https://pepy.tech/project/geomstats
.. |python| image:: https://img.shields.io/badge/python-3.11+-blue?logo=python
   :target: https://www.python.org/
.. |tutorial| image:: https://img.shields.io/youtube/views/Ju-Wsd84uG0?label=watch&style=social
   :target: https://www.youtube.com/watch?v=Ju-Wsd84uG0
.. |doc| image:: https://img.shields.io/badge/docs-website-brightgreen?style=flat
   :target: https://geomstats.github.io/?badge=latest
.. |binder| image:: https://mybinder.org/badge_logo.svg
   :target: https://mybinder.org/v2/gh/geomstats/geomstats/main?filepath=notebooks
.. |contributions| image:: https://img.shields.io/badge/contributions-welcome-brightgreen.svg?style=flat
   :target: https://geomstats.github.io/contributing.html

