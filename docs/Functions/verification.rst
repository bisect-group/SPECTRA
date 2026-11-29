Verification
============

Independently verifies that an extracted model retains all requested core
reactions and is flux consistent.

Pass the same ``tol``, ``consType``, and ``useCoupling`` values used during
extraction. When ``method = 'fva'`` (default) and ``useCoupling = false``,
:func:`~src.checkExtraction` strips ``model.C`` on a temporary copy before
calling ``fluxVariability`` so stoichiometric extractions are checked under the
same constraints they were solved with.

.. automodule:: src
   :members: checkExtraction
