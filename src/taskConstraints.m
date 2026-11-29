function [constrained,addedRxns] = taskConstraints(model,task)
% Applies a metabolic task to a copy of a COBRA model.
%
% USAGE:
%   [constrained, addedRxns] = taskConstraints(model, task)
%
% INPUTS:
%   model:       COBRA model structure (not modified).
%   task:        Task structure returned by metabolicTask.
%
% OUTPUTS:
%   constrained: Copy of model with all existing boundary reactions closed,
%                task input/output reactions opened, and task equations added.
%   addedRxns:   Cell array of temporary reaction IDs added (prefixed ``'spectra_task_'``).
%
% NOTE:
%   Task inputs are added as '--> met' (stoichiometric coefficient +1) and
%   outputs as 'met -->' (coefficient -1), so uptake and production bounds are
%   both non-negative rates ([0, 1000] by default).
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras

absent = missingMetabolites(model,task);
if ~isempty(absent)
    error('taskConstraints:missingMetabolites', ...
        'Task ''%s'' names %d metabolite(s) the model does not have, for example %s.', ...
        task.id, numel(absent), strjoin(absent(1:min(5,end))', ', '));
end

constrained = model;

% Close every existing boundary reaction.
isExc = findExcRxns(constrained);
constrained.lb(isExc) = 0;
constrained.ub(isExc) = 0;

addedRxns = {};

for k = 1:numel(task.inputs)
    rxnID = sprintf('spectra_task_in_%d_%s', k, task.inputs{k});
    constrained = addReaction(constrained, rxnID, ...
        'metaboliteList', task.inputs(k), ...
        'stoichCoeffList', 1, ...
        'lowerBound', task.inputBounds(k,1), ...
        'upperBound', task.inputBounds(k,2), ...
        'checkDuplicate', false, ...
        'printLevel', 0);
    addedRxns{end+1,1} = rxnID; %#ok<AGROW>
end

for k = 1:numel(task.outputs)
    rxnID = sprintf('spectra_task_out_%d_%s', k, task.outputs{k});
    constrained = addReaction(constrained, rxnID, ...
        'metaboliteList', task.outputs(k), ...
        'stoichCoeffList', -1, ...
        'lowerBound', task.outputBounds(k,1), ...
        'upperBound', task.outputBounds(k,2), ...
        'checkDuplicate', false, ...
        'printLevel', 0);
    addedRxns{end+1,1} = rxnID; %#ok<AGROW>
end

for k = 1:numel(task.equations)
    equation = task.equations(k);
    rxnID = sprintf('spectra_task_equ_%d', k);
    constrained = addReaction(constrained, rxnID, ...
        'metaboliteList', equation.mets, ...
        'stoichCoeffList', equation.coeffs, ...
        'lowerBound', equation.bounds(1), ...
        'upperBound', equation.bounds(2), ...
        'checkDuplicate', false, ...
        'printLevel', 0);
    addedRxns{end+1,1} = rxnID; %#ok<AGROW>
end
end
