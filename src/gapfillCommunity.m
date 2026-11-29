function result = gapfillCommunity(community, varargin)
% Jointly gap-fills all units of a community model from their candidate databases.
%
% USAGE:
%   result = gapfillCommunity(community, varargin)
%
% INPUTS:
%   community:        Community structure returned by buildCommunityModel with
%                     'databases' supplied.
%
% OPTIONAL INPUTS:
%   coreRxns:         Additional unit-tagged reaction IDs forced to carry flux
%                     (Default: {}).
%   anchorsAreCore:   Require every unit's anchor reaction to carry at least tol
%                     of flux (Default: true).
%   weights:          Struct array with fields rxn and weight overriding
%                     non-negative reaction costs (Default: []).
%   exchangeWeight:   Cost assigned to community exchange reactions (Default: 1
%                     for 'minNetMILP', 0 for 'minNetLP').
%   tol:              Minimum absolute flux for core reactions (Default: 1e-4).
%   probType:         'minNetMILP' (default) or 'minNetLP'.
%   consistencyCheck: Remove blocked reactions from the joined community before
%                     gap-filling (Default: true).
%   keepDraft:        Retain all original draft reactions even if unused under
%                     the current medium (Default: true).
%   solveTime:        MILP time limit in seconds (Default: 300).
%   seed:             Optional RNG seed for reproducibility (Default: []).
%
% OUTPUTS:
%   result:           Struct with fields community, added, core, blockedCore,
%                     and summary.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: buildCommunityModel, communityDecompose, gapfillForGrowth

if ~isstruct(community) || ~isfield(community, 'units')
    error('gapfillCommunity:badCommunity', ...
        'community must be the structure buildCommunityModel returns.');
end

parser = inputParser();
parser.addParameter('coreRxns', {}, @(x) iscell(x) || ischar(x));
parser.addParameter('anchorsAreCore', true, @(x) islogical(x) || isnumeric(x));
parser.addParameter('weights', [], @(x) isstruct(x) || isempty(x));
parser.addParameter('exchangeWeight', [], @isnumeric);
parser.addParameter('tol', 1e-4, @isnumeric);
parser.addParameter('probType', 'minNetMILP', @ischar);
parser.addParameter('consistencyCheck', true, @(x) islogical(x) || isnumeric(x));
parser.addParameter('keepDraft', true, @(x) islogical(x) || isnumeric(x));
parser.addParameter('solveTime', 300, @isnumeric);
parser.addParameter('seed', [], @isnumeric);
parser.parse(varargin{:});
opt = parser.Results;

if ~ismember(opt.probType, {'minNetMILP', 'minNetLP'})
    error('gapfillCommunity:badProbType', ...
        ['probType must be ''minNetMILP'' or ''minNetLP'', not ''%s''. ' ...
         '''tradeOff'' requires every included reaction to carry at least ' ...
         'tol, while growth needs trace fluxes far below that, so it is ' ...
         'infeasible at every tolerance.'], opt.probType);
end

tol = opt.tol;
model = community.model;
nUnits = numel(community.organisms);

if all(cellfun(@isempty, community.databaseReactions))
    warning('gapfillCommunity:noDatabase', ...
        ['No unit of this community holds a database, so there is nothing ' ...
         'to fill a gap with and every reaction costs one. The result will ' ...
         'be an extraction of the community rather than a gap-fill. Pass ' ...
         '''databases'' to buildCommunityModel.']);
end

%% what the result must keep
core = opt.coreRxns;
if ischar(core)
    core = {core};
end
core = core(:);
if opt.anchorsAreCore
    core = [core; community.biomassReactions(:)];
end
core = unique(core, 'stable');
unknown = core(findRxnIDs(model, core) == 0);
if ~isempty(unknown)
    error('gapfillCommunity:unknownCore', ...
        ['These core reactions are not in the community model: %s. They ' ...
         'are named as the community model names them, that is tagged by ' ...
         'their unit.'], strjoin(unknown(1:min(5, end))', ', '));
end

%% what each reaction costs
exchangeWeight = opt.exchangeWeight;
if isempty(exchangeWeight)
    exchangeWeight = double(strcmp(opt.probType, 'minNetMILP'));
end
costOf = communityWeights(community, exchangeWeight, opt.weights);

%% drop what cannot carry flux
working = community;
blockedCore = cell(0, 1);
if opt.consistencyCheck
    % With coupling, because a community's whole point is that a unit
    % which cannot grow cannot run its metabolism either. A database
    % reaction that can only carry flux by ignoring that is not a
    % candidate.
    consistent = spectraCC(model, tol, 'stoichiometry', opt.seed, ...
        getCobraSolverParams('LP', 'feasTol'), true);
    keepIDs = model.rxns(consistent);
    fprintf(['gapfillCommunity: %d of %d reactions can carry flux in this ' ...
             'community.\n'], numel(keepIDs), numel(model.rxns));
    blockedCore = setdiff(core, keepIDs, 'stable');
    if ~isempty(blockedCore)
        warning('gapfillCommunity:blockedCore', ...
            ['%d core reactions cannot carry flux in this community and ' ...
             'were not required, for example %s.'], numel(blockedCore), ...
            strjoin(blockedCore(1:min(3, end))', ', '));
    end
    core = setdiff(core, blockedCore, 'stable');
    working = communityWithModel(community, rebuildModel(model, keepIDs));
end

%% the fill
present = working.model.rxns;
weights = zeros(numel(present), 1);
for i = 1:numel(present)
    weights(i) = costOf(present{i});
end
candidates = present(weights ~= 0);
if strcmp(opt.probType, 'minNetMILP')
    groups = candidates;
else
    % minNetLP has no binaries to group; a zero weight is how it is told
    % that a draft reaction is free.
    groups = {};
end

fprintf(['gapfillCommunity: filling %d units with %s; %d candidate ' ...
         'reactions, %d core.\n'], nUnits, opt.probType, numel(candidates), ...
        numel(core));
filled = spectraME(working.model, findRxnIDs(working.model, core), tol, ...
    'stoichiometry', weights, 1, [], opt.probType, ...
    opt.solveTime, false, {}, opt.seed, groups, [], [], true);

kept = filled.rxns;
if opt.keepDraft
    drafted = vertcat(working.units.draftRxns);
    if isempty(drafted)
        drafted = cell(0, 1);
    end
    fprintf('gapfillCommunity: keeping %d draft reactions the solution does not use.\n', ...
        numel(setdiff(drafted, kept)));
    kept = unique([kept(:); drafted(:)], 'stable');
end
result.community = communityWithModel(working, rebuildModel(working.model, kept));

%% what each unit took
added = cell(nUnits, 1);
for k = 1:nUnits
    organism = community.organisms{k};
    candidatesOfUnit = community.databaseReactions{k};
    if isempty(candidatesOfUnit)
        added{k} = cell(0, 1);
        continue
    end
    tagged = strcat(candidatesOfUnit(:), '__', organism);
    added{k} = sort(candidatesOfUnit(ismember(tagged, kept)));
    added{k} = added{k}(:);
end
result.added = added;
result.core = core;
result.blockedCore = blockedCore;
result.summary = buildSummary(result, community);
end


function costOf = communityWeights(community, exchangeWeight, overrides)
% Returns a map from every reaction of the community to what keeping it costs.
%
% What a unit already has costs nothing, so the fill is free to keep all of
% it; what only its database has costs one, so the solver adds as little as
% it can. Transports cost nothing because in 'shared' mode they do not
% exist, and charging for cross-feeding in one mode but not the other would
% make the two disagree.
rxns = community.model.rxns;
costOf = containers.Map(rxns, ones(numel(rxns), 1));

for k = 1:numel(community.units)
    for field = {'draftRxns', 'rxns'}
        ids = community.units(k).(field{1});
        for i = 1:numel(ids)
            if strcmp(field{1}, 'rxns') && ~startsWith(ids{i}, 'TR_')
                continue
            end
            if isKey(costOf, ids{i})
                costOf(ids{i}) = 0;
            end
        end
    end
end

for i = 1:numel(community.communityExchanges)
    id = community.communityExchanges{i};
    if isKey(costOf, id)
        costOf(id) = exchangeWeight;
    end
end

for i = 1:numel(overrides)
    id = overrides(i).rxn;
    if ~isKey(costOf, id)
        error('gapfillCommunity:unknownWeight', ...
            'No reaction %s in the community model, so it cannot be weighted.', id);
    end
    costOf(id) = overrides(i).weight;
end
end


function reduced = rebuildModel(model, keepIDs)
% Returns the model holding only the named reactions.
drop = setdiff(model.rxns, keepIDs);
if isempty(drop)
    reduced = model;
else
    reduced = removeRxns(model, drop);
end
end


function text = buildSummary(result, community)
% Returns a readable account of what the fill did.
total = sum(cellfun(@numel, result.added));
lines = {sprintf(['%d reactions across %d units; %d added, %d core ' ...
                  'required.'], numel(result.community.model.rxns), ...
                 numel(community.organisms), total, numel(result.core))};
if ~isempty(result.blockedCore)
    lines{end+1} = sprintf('  %d core reactions were blocked and not required.', ...
        numel(result.blockedCore));
end
for k = 1:numel(community.organisms)
    lines{end+1} = sprintf('  %-16s %d added', community.organisms{k}, ...
        numel(result.added{k})); %#ok<AGROW>
end
text = strjoin(lines, newline);
end
