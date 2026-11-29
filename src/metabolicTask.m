function task = metabolicTask(id,varargin)
% Constructs a metabolic task specification structure.
%
% USAGE:
%   task = metabolicTask(id, 'name', value, ...)
%
% INPUTS:
%   id:           Non-empty task identifier (char).
%
% OPTIONAL INPUTS:
%   description:  Human-readable description of the task (Default: '').
%   inputs:       Cell array of metabolite IDs permitted as substrates (Default: {}).
%   inputBounds:  Uptake bounds [lower, upper] as an n-by-2 matrix or 1-by-2 row
%                 applied to all inputs (Default: [0, 1000]).
%   outputs:      Cell array of metabolite IDs permitted or required as products
%                 (Default: {}).
%   outputBounds: Production bounds [lower, upper] as an n-by-2 matrix or 1-by-2
%                 row; a positive lower bound requires production (Default: [0, 1000]).
%   equations:    Struct array of temporary reactions built by taskEquation
%                 (Default: []).
%   shouldFail:   Logical flag marking negative-control tasks expected to be
%                 infeasible (Default: false).
%
% OUTPUTS:
%   task:         Struct with fields id, description, inputs, inputBounds,
%                 outputs, outputBounds, equations, and shouldFail.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: taskEquation, checkTask, checkTasks, gapfillForTasks

if ~ischar(id) || isempty(id)
    error('metabolicTask:badId', 'id must be a non-empty char.');
end

p = inputParser;
p.addParameter('description','',@ischar);
p.addParameter('inputs',{});
p.addParameter('inputBounds',[]);
p.addParameter('outputs',{});
p.addParameter('outputBounds',[]);
p.addParameter('equations',[]);
p.addParameter('shouldFail',false);
p.parse(varargin{:});
r = p.Results;

[inputs,inputBounds]   = normaliseSide(r.inputs, r.inputBounds, 'inputs');
[outputs,outputBounds] = normaliseSide(r.outputs, r.outputBounds, 'outputs');

equations = r.equations;
if ~isempty(equations)
    needed = {'mets','coeffs','bounds'};
    if ~isstruct(equations) || ~all(isfield(equations,needed))
        error('metabolicTask:badEquations', ...
            'equations must be a struct array built by taskEquation.');
    end
    equations = equations(:);
end

task.id           = id;
task.description  = r.description;
task.inputs       = inputs;
task.inputBounds  = inputBounds;
task.outputs      = outputs;
task.outputBounds = outputBounds;
task.equations    = equations;
task.shouldFail   = logical(r.shouldFail);

if ~taskIsForced(task) && ~task.shouldFail
    warning('metabolicTask:notForced', ...
        ['Task ''%s'' has no positive lower bound on any output or ' ...
         'equation, so the all-zero flux vector satisfies it and it will ' ...
         'pass trivially.'], id);
end
end


function [mets,bounds] = normaliseSide(mets,bounds,side)
% Put one side of a task into cellstr plus an n-by-2 bounds matrix.
if ischar(mets)
    mets = {mets};
end
if isempty(mets)
    mets = {};
    bounds = zeros(0,2);
    return
end
if ~iscellstr(mets)
    error('metabolicTask:badSide', ...
        '%s must be a cell array of metabolite IDs.', side);
end
mets = mets(:);

if isempty(bounds)
    bounds = repmat([0 1000], numel(mets), 1);
elseif isequal(size(bounds),[1 2])
    bounds = repmat(bounds, numel(mets), 1);
elseif size(bounds,1) ~= numel(mets) || size(bounds,2) ~= 2
    error('metabolicTask:badSideBounds', ...
        ['%sBounds must be [lower upper] or an n-by-2 matrix with one ' ...
         'row per metabolite; got %d-by-%d for %d metabolites.'], ...
        side, size(bounds,1), size(bounds,2), numel(mets));
end
if any(bounds(:,1) > bounds(:,2))
    error('metabolicTask:emptySideBounds', ...
        'a lower bound in %sBounds is above its upper bound.', side);
end
end
