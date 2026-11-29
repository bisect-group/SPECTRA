Network inference formulations
==============================

Defines the optimization problems solved during Stage 2 of model extraction:

- ``'minNetLP'``: Minimizes weighted total absolute flux using degree-2
  chain-length multipliers, median-normalized non-negative weights,
  warm-started Split-Variable iteratively reweighted :math:`\ell_1` (IRLS), and
  LP support consistency certification.
- ``'minNetMILP'``: Minimizes the weighted count of active binary indicators
  with non-negative weights.
- ``'tradeOff'``: Maximizes the net weight of active binary indicators,
  accepting signed real weights (positive rewards, zero neutral, negative
  penalties). Because ``tradeOff`` maximizes :math:`\sum_i w_i z_i` subject to
  mass balance and bounds, any disconnected internal stoichiometrically
  balanced cycle with net positive weight can circulate flux of at least
  ``tol`` independently of the core set and boundary exchanges.
- ``'optimBiomass'``: Maximizes weighted flux through objective reactions
  (``model.c ~= 0``) minus weighted absolute flux through all other reactions,
  followed by LP support consistency certification.

Warm-starting and MILP support certification
--------------------------------------------

When ``x0`` and ``prevSols`` are empty, both ``minNetMILP`` and ``tradeOff``
automatically compute a sparse ``minNetLP`` solution and polish it into a
feasible MIP start. After the MILP solve, when ``inclusionCutoff`` is omitted
(``[]``), support is certified from the switched-on binary indicators
(``z >= 0.5``) via an LP feasibility check plus a minimal-:math:`\ell_1` trace
rescue LP if sub-tolerance cofactor fluxes are required. Passing an explicit
scalar ``inclusionCutoff`` retains the union of ``z >= 0.5`` and reactions with
``|v| >= inclusionCutoff``. ``pathwayExclusion`` cuts always act over the
switched-on binary indicator sets.

Solver tolerances, indicator groups, and coupling
-------------------------------------------------

:func:`~src.lpTolerances` (default ``feasTol = 1e-9, optTol = 1e-9``) and
:func:`~src.milpTolerances` (default ``feasTol = 1e-8, optTol = 1e-8,
intTol = 1e-9``) pass tolerances per solve without modifying global COBRA
session settings; pass ``solverTol = 'default'`` to return ``{}`` and keep
session defaults.

:func:`~src.resolveIndicatorGroups` maps free reactions onto shared MILP
binaries when ``indicatorGroups`` is supplied (for multi-condition problems in
:func:`~src.minimalReactome` or organism-level binaries in
:func:`~src.minimalMicrobiome`); free reactions outside all groups receive no
binary and are retained unconditionally. :func:`~src.couplingRows` appends
``model.C``, ``model.d``, and ``model.dsense`` rows when ``useCoupling = true``.

.. automodule:: src
   :members: minNet, tradeOff, optimBiomass, resolveIndicatorGroups, couplingRows, milpTolerances, lpTolerances, assertCoreProgress
