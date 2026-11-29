Communities and multi-tissue models
===================================

Joins multiple metabolic models into a single network whose units exchange
metabolites through shared compartments (*pools*). Units may represent
microbial species (:func:`~src.buildCommunityModel`) or tissues of an organism
(:func:`~src.buildMultiTissueModel`).

Each unit retains a tagged copy of its own reactions and intracellular
metabolites (suffixed ``__<unit>``). Pools are built in one of two modes:

``'pooled'`` (default)
   Each unit keeps a private external compartment connected to each pool it
   participates in by per-metabolite transport reactions
   (``TR_<metabolite>_<pool>__<unit>``). Supports multiple pools and per-unit
   uptake/secretion bounds via ``linkBounds``.

``'shared'``
   All units share a single external compartment directly without intermediate
   transport reactions, substantially reducing model size for large microbial
   communities.

Pools listed in ``environment`` receive ``EX_<metabolite>[<pool>]`` exchange
reactions (export-only unless opened via ``poolMedium``); unlisted interface
pools remain closed to the outside environment. When ``couple = true``
(default), every reaction in a unit is linearly coupled to that unit's anchor
reaction in ``model.C``, ``model.d``, and ``model.dsense`` following Raghu et
al. (2024), *npj Systems Biology and Applications* **10**, 46. Pass
``useCoupling = true`` when running ``spectraCC``, ``spectraME``, or
``minimalReactome`` directly on a coupled community; ``gapfillCommunity`` and
``minimalMicrobiome`` enable ``useCoupling`` automatically.

Helper functions inspect and reshape community structures:

- :func:`~src.communityOrganismOf`: returns the unit owning a tagged reaction
  or metabolite identifier.
- :func:`~src.couplingSummary`: formats anchor capacities and coupling caps per
  unit.
- :func:`~src.communitySubset`: restricts a community to a subset of units
  while preserving pool structure and environment bounds.
- :func:`~src.communityWithModel`: updates community bookkeeping after reaction
  removal.
- :func:`~src.communityDecompose`: splits a community back into standalone,
  untagged single-unit COBRA models.

.. automodule:: src
   :members: buildCommunityModel, buildMultiTissueModel, communityOrganismOf, couplingSummary, communitySubset, communityWithModel, communityDecompose
