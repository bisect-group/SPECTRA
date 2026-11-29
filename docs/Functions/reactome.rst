Minimal reactomes
=================

Reduces a metabolic network to the smallest reaction subset (or lowest-cost
weighted subset) that satisfies specified growth, product secretion, and
metabolic task requirements across one or more media.

Each medium (together with its growth and product floors) and each metabolic
task defines an independent flux condition. When multiple conditions are
supplied, :func:`~src.minimalReactome` replicates the network once per
condition and links corresponding reaction copies through shared MILP binary
indicators via ``indicatorGroups``:

.. math::

   \min_y \sum_j w_j y_j \quad\text{s.t.}\quad
   S^{(k)} v^{(k)} = 0, \;
   lb^{(k)}_j y_j \le v^{(k)}_j \le ub^{(k)}_j y_j
   \quad \forall k

Solving all conditions jointly finds a single minimal subnetwork that works
under every required environment, rather than taking a larger union of
per-condition solutions. By default (``preprocess = true``), reactions blocked
in all conditions are removed and reactions essential to at least one condition
are fixed active before solving the MILP.

.. automodule:: src
   :members: minimalReactome
