Development
=============

SOURSOP was designed to be highly extendable. In particular, third
parties (that's YOU!) are invited to contribute plugins in the
``src/soursop/plugins`` directory. These can be simple stand-alone functions
or entire classes that implement stateless or stateful functionality.
The bar to developing and sharing a plugin is deliberately kept as low
as possible. If you have an analysis routine you think would be useful
to include, please consider making a pull request, or contact Alex or
Jared about integrating new code into SOURSOP.

.. contents:: On this page
   :local:
   :depth: 2


Setting up a development environment
----------------------------------------

To work on SOURSOP itself, clone the repository and perform an
*editable* install with the test dependencies. With an editable install,
changes you make to the source tree take effect immediately without
reinstalling.

Using pip:

.. code-block:: bash

   git clone https://github.com/holehouse-lab/soursop.git
   cd soursop

   python -m venv .venv
   source .venv/bin/activate
   pip install -e ".[test]"

Using `uv <https://docs.astral.sh/uv/>`_:

.. code-block:: bash

   git clone https://github.com/holehouse-lab/soursop.git
   cd soursop

   uv venv
   source .venv/bin/activate
   uv pip install -e ".[test]"

See the :doc:`installation` page for more installation options.


Repository layout
----------------------

The most relevant parts of the repository are:

* ``src/soursop/`` - the package source.

  * ``sstrajectory.py`` - the ``SSTrajectory`` class (system-level /
    multi-chain analysis and trajectory loading).
  * ``ssprotein.py`` - the ``SSProtein`` class (single-chain analysis).
  * ``ssnmr.py`` - random-coil chemical shifts, ³J(HN, Hα) scalar
    couplings, and NOE distances.
  * ``sspre.py`` - synthetic PRE profile calculations.
  * ``sssampling.py`` - sampling-quality / PENGUIN tools.
  * ``ssbme.py`` - Bayesian Maximum Entropy / iterative BME ensemble
    reweighting against experimental data.
  * ``sscoper.py`` - COPER / iterative COPER ensemble reweighting
    (convex-optimisation, hard chi-squared constraint). Shares its
    reweighting primitives (``ExperimentalObservable``, knee finding,
    chi-squared, ...) with ``ssbme`` via ``ssutils``.
  * ``sshdx.py`` - per-residue HDX protection factors via the
    Best-Vendruscolo formula (heavy-atom contacts + backbone H-bonds).
  * ``sstools.py`` - shared numerical helpers.
  * ``ssutils.py`` - validation and reduction helpers, including the
    package-wide ``weights`` validator and the reweighting primitives
    shared by ``ssbme`` and ``sscoper``.
  * ``ssdata.py`` - reference data tables (residue-name maps, the
    coarse-grained force-field bead sizes, the excluded-volume dihedral
    distributions).
  * ``sspolymer.py`` - polymer-physics relations.
  * ``ssmutualinformation.py`` - mutual-information helpers.
  * ``ssexceptions.py`` - ``SSException`` and the warning helper.
  * ``ped/`` - the ``soursop.ped`` sub-package, a client for the Protein
    Ensemble Database (searching, entry metadata, and loading ensembles
    as ``SSTrajectory`` objects).
  * ``data/`` - bundled data files, including ``data/cg/`` (the
    coarse-grained bead-size tables) and ``data/test_data/`` (the
    trajectories the test suite runs against).
  * ``plugins/`` - user-contributed analysis plugins.
  * ``tests/`` - the PyTest suite, including the parametrized
    regression suite that recomputes every public observable against
    stored reference values.

* ``docs/`` - the Sphinx documentation sources.

* ``tox.ini`` - runs the test suite on every supported Python version
  (see `Testing across Python versions`_).

* ``demo_examples/`` - worked Jupyter notebooks (SAXS reweighting with
  BME / COPER, and finding and analysing ensembles from the Protein
  Ensemble Database).


Running the tests
----------------------

SOURSOP ships with an extensive test suite. Any change to the codebase
should be validated against it before opening a pull request. From the
repository root:

.. code-block:: bash

   # run the full battery of tests (this can take several minutes)
   pytest -v

   # run a single module while iterating
   pytest src/soursop/tests/test_sstrajectory.py -v

   # quietly run the regression and trajectory suites
   pytest src/soursop/tests/test_reference_observables.py src/soursop/tests/test_sstrajectory.py -q

The regression suite (``test_reference_observables.py``) recomputes
every public observable against stored reference pickles, so it will
immediately surface any numerical drift introduced by a change. If you
intentionally change the numerical behaviour of an observable, the
reference pickles must be regenerated (see
``src/soursop/tests/build_reference/``).


.. _testing-across-python-versions:

Testing across Python versions
----------------------------------------

SOURSOP supports Python 3.9 to 3.14, but ``pytest`` on its own only
tests the Python you happen to be running. `tox <https://tox.wiki/>`_
runs the suite on each version in turn. For every version it builds a
clean virtual environment, installs SOURSOP and whatever dependency
versions ``pyproject.toml`` resolves to on that Python, and runs
``pytest`` in it. That's worth doing before a release: the dependencies
differ a lot between versions (Python 3.9 gets NumPy 2.0 and mdtraj
1.10, Python 3.14 the newest of everything), so a change that's fine on
one can break on another.

The setup lives in ``tox.ini`` at the repository root. You'll need tox
itself, plus an interpreter for each version you want to test:

.. code-block:: bash

   pip install tox        # or: uv pip install tox

   # if you're missing some interpreters, uv is an easy way to get them
   uv python install 3.9 3.10 3.11 3.12 3.13 3.14

Then, from the repository root:

.. code-block:: bash

   # every supported version, one after another
   tox

   # the same, but with the versions running side by side (much quicker)
   tox -p

   # just one version, or a few
   tox -e py312
   tox -e py310,py313

   # list the environments tox knows about
   tox list

Anything after ``--`` is handed to ``pytest``, so you can pick out tests
or spread each run over several cores:

.. code-block:: bash

   # one test module, verbosely, on Python 3.12
   tox -e py312 -- src/soursop/tests/test_sstrajectory.py -v

   # every version in parallel, each using 3 cores
   tox -p -- -n 3

A few things worth knowing:

* **Missing interpreters are skipped, not failed.** If you don't have a
  Python version installed, tox reports that environment as ``SKIP``
  and carries on with the rest.

* **The first run is slow, later ones aren't.** tox has to download and
  install NumPy, SciPy, mdtraj and friends once per version. The
  environments are kept in ``.tox/`` and reused after that. As a guide,
  ``tox -p -- -n 3`` takes about six minutes on a 2023 MacBook Pro once
  the environments exist.

* **The environments are big.** All six together come to about 2.4 GB.
  If your checkout sits in a synced folder (Dropbox, iCloud, ...) put
  them somewhere else with ``--workdir``:

  .. code-block:: bash

     tox --workdir /tmp/soursop-tox -p

* **Environments keep the versions they were built with.** To pick up
  newer releases of NumPy, mdtraj and so on (or to start again if an
  environment gets into a strange state), pass ``-r`` to rebuild from
  scratch:

  .. code-block:: bash

     tox -r -e py312

* **You're testing your working tree.** Each environment installs
  SOURSOP in editable mode, so the code under test is whatever is in
  your checkout, uncommitted changes included.

* **The PED tests stay offline.** As with plain ``pytest``, the tests
  that talk to the real PED server only run if you ask for them:

  .. code-block:: bash

     SOURSOP_PED_LIVE=1 tox -e py312 -- src/soursop/tests/test_ped.py

Continuous integration runs the same Python versions on Linux, macOS
and Windows for every push and pull request
(``.github/workflows/soursop-ci.yml``), so tox is the way to get the
same coverage locally before you push. If you add or drop a supported
Python version, change it in three places: the classifiers in
``pyproject.toml``, the CI matrix, and ``env_list`` in ``tox.ini``.


Coding and documentation conventions
----------------------------------------

To keep the codebase consistent and the API documentation usable:

* Public functions and methods use **numpy-style docstrings**: a
  one-line summary, an extended description, typed ``Parameters``,
  ``Returns`` (with array shapes where relevant), ``Raises`` where
  applicable, and a short ``Example``. See ``sstrajectory.py`` for the
  canonical style.

* Prefer ``numpy`` over ``pandas`` for large-scale numerical data.

* Add tests for new functionality. New observables should ideally be
  added to the regression suite so future changes cannot silently
  perturb them.

* Keep changes focused; behaviour-preserving cleanup should not change
  numerical results unless that is the explicit intent of the change.


General workflow for adding plugins
----------------------------------------

1. Fork the SOURSOP repository and add your code into the
   ``src/soursop/plugins`` directory.

2. Once your code is complete, write a set of stand-alone tests using
   PyTest. If this is challenging, please don't hesitate to reach out to
   Alex and Jared about how best to do this.

3. Once your code is working and the tests pass, open a pull request to
   merge your fork back into the main SOURSOP branch.


Plugin example
----------------------

By way of example, there is a simple demo plugin in the `src/soursop/plugins
<https://github.com/holehouse-lab/soursop/tree/master/src/soursop/plugins/>`_
directory. To use it:

.. code-block:: python

   from soursop.sstrajectory import SSTrajectory
   T = SSTrajectory('ntl9.xtc', 'ntl9.pdb')

   NTL9_CP = T.proteinTrajectoryList[0]

   # import the sparrow_plugin module
   from soursop.plugins import sparrow_plugin

   print(sparrow_plugin.get_protein_net_charge(NTL9_CP))

   spobj = sparrow_plugin.SparrowProtein(NTL9_CP)
   print(spobj.NCPR)


Reporting bugs and requesting features
------------------------------------------

If you find a bug, typo, or error, please `raise an issue on GitHub
<https://github.com/holehouse-lab/soursop/issues>`_. Feature requests
and pull requests are welcome - for larger contributions it is worth
contacting Alex or Jared first so we can help align the design with the
rest of the package.
