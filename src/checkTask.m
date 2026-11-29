function result = checkTask(model,task)
% Checks whether a COBRA model can perform a single metabolic task.
%
% USAGE:
%   result = checkTask(model, task)
%
% INPUTS:
%   model:  COBRA model structure (not modified).
%   task:   Task structure returned by metabolicTask.
%
% OUTPUTS:
%   result: Struct with fields taskID, feasible (whether the task-constrained LP
%           is feasible), ok (feasible ~= task.shouldFail), and missing
%           (metabolite IDs named by task that are absent from model).
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras

absent = missingMetabolites(model,task);
if ~isempty(absent)
    result.taskID   = task.id;
    result.feasible = false;
    result.ok       = task.shouldFail;
    result.missing  = absent;
    return
end

constrained = taskConstraints(model,task);
constrained.c(:) = 0;

solution = optimizeCbModel(constrained);
feasible = (solution.stat == 1);

result.taskID   = task.id;
result.feasible = feasible;
result.ok       = (feasible ~= task.shouldFail);
result.missing  = {};
end
