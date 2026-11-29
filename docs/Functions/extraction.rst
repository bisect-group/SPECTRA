Model extraction
================

Extracts a context-specific metabolic model around a set of core reactions.
:func:`~src.spectraME` assumes the input model is already flux consistent,
:func:`~src.spectraCCME` performs consistency checking and extraction in a
single pass on potentially inconsistent models, and :func:`~src.spectraME2`
extracts on the pure thermodynamic cone (ignoring finite box bounds and solving
``minNetLP``).

Extraction runs in two stages:

1. **Core direction discovery.** Core reactions are classified by bound
   reachability at ``tol`` (skipping Stage-1 LPs when the core is empty or
   purely one-way). When two-way reversible core reactions coexist with fixed
   flux, a weight-aware ``minNetLP`` anchor LP steers directions along
   low-cost pathways, and any remaining unsettled two-way core reactions are
   resolved by sign-pinned :func:`~src.forward` (or :func:`~src.forwardcc`)
   and :func:`~src.reverse` LPs sharing a single random weight draw per round.
   Reverse-only irreversible reactions (``ub <= 0``) are oriented internally;
   the returned model always preserves the input model's original COBRA
   stoichiometries and bounds.
2. **Network inference.** Dispatches to ``'minNetLP'``, ``'minNetMILP'``,
   ``'tradeOff'``, or ``'optimBiomass'``. When ``nSol > 1`` and
   ``altSolMethod`` is empty, ``'coreDirection'`` is used for LP formulations
   and ``'pathwayExclusion'`` for MILP formulations.

For MILP formulations, ``indicatorGroups`` allows multiple reactions to share a
single binary variable (or restricts binaries to a subset of free reactions),
and the third output ``selection`` reports which binary groups were switched on.
``useCoupling`` defaults to ``false``; set ``useCoupling = true`` to enforce
``model.C``, ``model.d``, and ``model.dsense``.

.. automodule:: src
   :members: spectraME, spectraME2, spectraCCME, forward
