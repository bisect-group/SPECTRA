function report = checkExtraction(extracted,coreRxns,tol,consType,detectionCutoff,seed,method,useCoupling)
% Verifies that an extracted model retains all core reactions and is flux consistent.
%
% USAGE:
%   report = checkExtraction(extracted, coreRxns, tol, consType, detectionCutoff, seed, method, useCoupling)
%
% INPUTS:
%   extracted:       COBRA model structure returned by spectraME or spectraCCME.
%   coreRxns:        Expected core reaction IDs as a char or cell array of char
%                    (exclude any reactions spectraCCME reported in BlockedCoreRxns).
%
% OPTIONAL INPUTS:
%   tol:             Flux threshold used during extraction (Default: 1e-4).
%   consType:        'stoichiometry' (default) or 'topology' (requires method = 'spectra').
%   detectionCutoff: Minimum absolute flux counted as active (Default: active LP
%                    feasTol for method = 'fva', 0.99*tol for method = 'spectra').
%   seed:            RNG seed for method = 'spectra' (Default: []).
%   method:          'fva' (default: exhaustive per-reaction FVA check) or
%                    'spectra' (fast randomized consistency check via spectraCC).
%   useCoupling:     Honor linear coupling constraints model.C, d, dsense
%                    (Default: false; match the setting used during extraction).
%
% OUTPUTS:
%   report:          Struct with fields nReactions, missingCore, blocked,
%                    blockedCore, isConsistent, isValid, and summary.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras

if ~exist('tol', 'var') || isempty(tol)
    tol = 1e-4;
end
if ~exist('consType', 'var') || isempty(consType)
    consType = 'stoichiometry';
end
if ~exist('method', 'var') || isempty(method)
    method = 'fva';
end
if ~exist('useCoupling', 'var') || isempty(useCoupling)
    useCoupling = false;
end
if ~exist('seed', 'var')
    seed = [];
end

if ~any(strcmp(method,{'fva','spectra'}))
    error('checkExtraction:badMethod', ...
        'method must be ''fva'' or ''spectra'', not ''%s''.', method);
end
if strcmp(method,'fva') && ~strcmp(consType,'stoichiometry')
    % FVA always assumes a steady state, so it cannot answer the question
    % the accumulation condition asks. Saying so beats quietly checking
    % something other than what was requested.
    error('checkExtraction:fvaCannotDoTopology', ...
        ['method ''fva'' cannot check consType ''%s'', because flux ' ...
         'variability always assumes a steady state. Pass method ' ...
         '''spectra'' to check the accumulation condition.'], consType);
end

if ischar(coreRxns)
    coreRxns = {coreRxns};
end
if isnumeric(coreRxns)
    error('checkExtraction:numericCore', ...
        ['coreRxns must be reaction IDs, not indices. The extracted model ' ...
         'is smaller than the one you extracted from, so indices into it ' ...
         'no longer point at the same reactions. Pass model.rxns(coreRxns).']);
end
coreRxns = coreRxns(:);

present = ismember(coreRxns, extracted.rxns);
missingCore = coreRxns(~present);

if strcmp(method,'fva')
    if ~exist('detectionCutoff', 'var') || isempty(detectionCutoff)
        detectionCutoff = getCobraSolverParams('LP', 'feasTol');
    end
    % optPercentage 0 leaves the objective unconstrained, so this asks what
    % each reaction can carry at all rather than what it can carry at
    % optimal growth.
    % fluxVariability always applies C, so the fields come off when the
    % extraction did not use them. Otherwise the check would call a
    % reaction blocked for a constraint the extraction never saw.
    forFva = extracted;
    if ~useCoupling
        forFva = dropCoupling(forFva);
    end
    [minF,maxF] = fluxVariability(forFva, 0, 'max', forFva.rxns, 0);
    isBlocked = (abs(minF) < detectionCutoff) & (abs(maxF) < detectionCutoff);
    blocked = extracted.rxns(isBlocked);
else
    if ~exist('detectionCutoff', 'var') || isempty(detectionCutoff)
        detectionCutoff = 0.99*tol;
    end
    consIDs = spectraCC(extracted, tol, consType, seed, detectionCutoff, ...
        useCoupling);
    isBlocked = true(numel(extracted.rxns),1);
    isBlocked(consIDs) = false;
    blocked = extracted.rxns(isBlocked);
end
blocked = blocked(:);
blockedCore = coreRxns(ismember(coreRxns, blocked));

report.nReactions   = numel(extracted.rxns);
report.missingCore  = missingCore;
report.blocked      = blocked;
report.blockedCore  = blockedCore;
report.isConsistent = isempty(blocked);
report.isValid      = isempty(missingCore) && isempty(blocked);

lines = {sprintf('%d reactions in the extracted model', report.nReactions)};
if isempty(missingCore)
    lines{end+1} = '  every core reaction is present';
else
    lines{end+1} = sprintf('  %d core reaction(s) MISSING: %s', ...
        numel(missingCore), strjoin(missingCore(1:min(5,end))', ', '));
end
if isempty(blocked)
    lines{end+1} = '  flux consistent: every reaction can carry flux';
else
    lines{end+1} = sprintf('  %d reaction(s) cannot carry flux', numel(blocked));
    if ~isempty(blockedCore)
        lines{end+1} = sprintf('  %d of those are CORE reactions: %s', ...
            numel(blockedCore), strjoin(blockedCore(1:min(5,end))', ', '));
    end
end
report.summary = strjoin(lines, newline);

if ~report.isValid
    warning('checkExtraction:notValid', ...
        ['The extracted model is not valid: %d core reaction(s) missing, ' ...
         '%d reaction(s) blocked, %d of those core.'], ...
        numel(missingCore), numel(blocked), numel(blockedCore));
end
end


function model = dropCoupling(model)
% Returns the model without its coupling constraints.
%
% For handing to something that would otherwise apply them, when the
% question being asked is about the stoichiometry alone.
for field = {'C', 'd', 'dsense', 'ctrs'}
    if isfield(model, field{1})
        model = rmfield(model, field{1});
    end
end
end
