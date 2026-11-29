Consistency checking
====================

Identifies the flux-consistent reactions of a metabolic network, separating
active reactions from blocked ones that cannot carry flux.

In each iteration, :func:`~src.spectraCC` draws a single random weight vector
:math:`w \sim U(1, 1.1)` over the remaining unverified reactions and shares it
between :func:`~src.forwardcc` and :func:`~src.reverse` (after internally
orienting reverse-only irreversible reactions ``ub <= 0`` forward). Sharing the
weight vector cancels anti-parallel reversible terms across the forward/reverse
pair and ensures steady progress in each active round. Each LP is solved at
``solverTol = 1e-9`` by default via :func:`~src.lpTolerances` without mutating
global ``CBT_LP_PARAMS``; pass ``solverTol = 'default'`` to use the active
COBRA session tolerances instead.

By default (``useCoupling = false``), consistency is evaluated over
stoichiometry and box bounds alone (``S``, ``lb``, ``ub``). Pass
``useCoupling = true`` when linear coupling constraints (``C``, ``d``,
``dsense``) are part of the intended model specification, such as coupled
community or multi-tissue models intended for FBA.

.. automodule:: src
   :members: spectraCC, forwardcc, reverse
