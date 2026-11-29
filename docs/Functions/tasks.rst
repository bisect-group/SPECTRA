Metabolic tasks
===============

Defines, evaluates, and extracts essential reactions for metabolic tasks—
functional specifications stating which substrates may enter, which products
must or may leave, and which temporary reaction equations must carry flux.

:func:`~src.essentialReactionsForTasks` identifies reactions whose deletion
renders at least one task infeasible, converting functional requirements into a
core reaction set for :func:`~src.spectraME`, :func:`~src.spectraCCME`, or
:func:`~src.gapfillForTasks`. :func:`~src.parseTaskList` loads published
tab-separated task sheets and resolves metabolites by name and compartment.

.. automodule:: src
   :members: metabolicTask, taskEquation, taskIsForced, taskConstraints,
             missingMetabolites, checkTask, checkTasks,
             essentialReactionsForTask, essentialReactionsForTasks,
             parseTaskList
