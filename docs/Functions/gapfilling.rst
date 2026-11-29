Gap-filling
===========

Repairs a draft reconstruction by adding the lowest-cost set of reactions from
a universal model needed to satisfy growth or metabolic task requirements.

- :func:`~src.gapfillForGrowth` enforces growth (via ``minGrowth`` as a lower
  bound on the biomass reaction) across a panel of media, assigning zero cost
  to reactions already in the draft (and in ``freeRxns``) and carrying
  additions forward from one medium to the next. Supports ``'minNetMILP'``
  (default) and ``'minNetLP'``.
- :func:`~src.gapfillForTasks` repairs a draft until it performs a list of
  metabolic tasks in two steps: Step 1 extracts around task-essential reactions
  via :func:`~src.spectraCCME` using any of the four formulations
  (``'minNetMILP'``, ``'minNetLP'``, ``'tradeOff'``, or ``'optimBiomass'``),
  and Step 2 repairs any remaining failing tasks individually with
  ``'minNetMILP'`` (monotonically mapping signed ``'tradeOff'`` weights into
  non-negative repair penalties).
- :func:`~src.gapfillCommunity` gap-fills all units of a community
  simultaneously from their respective databases with biomass coupling enabled,
  allowing metabolic gaps in one organism to be satisfied by cross-feeding from
  another rather than by adding redundant pathways.

.. automodule:: src
   :members: gapfillForGrowth, gapfillForTasks, gapfillCommunity
