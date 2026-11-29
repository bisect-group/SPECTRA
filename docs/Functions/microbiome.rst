Minimal microbiomes
===================

Identifies a minimum-cardinality subset of organisms in a community that
maintains target fractions of the full community's growth and metabolite
production.

:func:`~src.minimalMicrobiome` maps organism selection directly onto
:func:`~src.spectraME` with ``probType = 'minNetMILP'``, ``useCoupling = true``,
and ``indicatorGroups`` set to the candidate organisms' anchor reactions (unit
weight 1 on candidate anchors, 0 on all other reactions). Biomass coupling
ensures that switching an organism's anchor binary off restricts all reactions
of that organism to ``couplingThreshold``.

Full-community growth and production capacities (holding each organism at
``growthOptimumFraction`` of its optimal growth) are measured first, and
``growthFraction`` / ``productFraction`` are imposed as linear constraints.
Organism membership is read directly from the selected MILP binary indicators.

Follows Raghu, A. K., Palanikumar, I., and Raman, K. (2024), Designing
function-specific minimal microbiomes from large microbial communities,
*npj Systems Biology and Applications* **10**, 46.

.. automodule:: src
   :members: minimalMicrobiome
