Installation
============

Requirements
------------

- MATLAB (R2021a or newer recommended)
- `COBRA Toolbox v3.0 <https://opencobra.github.io/cobratoolbox/stable/index.html>`_
- An optimization solver:

  - LP routines (``spectraCC``, ``minNetLP``, ``optimBiomass``) run on any
    LP solver supported by the COBRA Toolbox, including GLPK.
  - MILP routines (``minNetMILP``, ``tradeOff``, ``minimalReactome``,
    ``minimalMicrobiome``, and default ``gapfillForGrowth`` /
    ``gapfillForTasks`` / ``gapfillCommunity``) run on GLPK for small models,
    but Gurobi or IBM CPLEX is strongly recommended at genome scale.

Setup
-----

Clone only the latest commit of the ``main`` branch and add ``src`` to your
MATLAB path:

.. code-block:: bash

   git clone --depth 1 --single-branch --branch main https://github.com/bisect-group/SPECTRA.git

.. code-block:: matlab

   initCobraToolbox(false);
   changeCobraSolver('gurobi', 'all', 0);
   addpath(genpath('path/to/SPECTRA/src'));

Running the test suite
----------------------

.. code-block:: matlab

   addpath('path/to/SPECTRA/test');
   runSpectraTests('gurobi');

Solver tolerances
-----------------

SPECTRA passes tight solver tolerances directly to each ``solveCobraLP`` and
``solveCobraMILP`` call without modifying your global COBRA session settings:

- **LP solves** (:func:`~src.lpTolerances`): ``feasTol = 1e-9``,
  ``optTol = 1e-9``.
- **MILP solves** (:func:`~src.milpTolerances`): ``feasTol = 1e-8``,
  ``optTol = 1e-8``, ``intTol = 1e-9``.

You do not need to call ``changeCobraSolverParams`` manually. Pass a positive
scalar ``solverTol`` to override all active tolerances for a call, or pass
``solverTol = 'default'`` to use the active COBRA session tolerances (for
example, on severely ill-scaled forced-flux models where ``1e-9`` is
infeasible).
