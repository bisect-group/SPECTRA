function result = minimalMicrobiome(community, varargin)
% Identifies the smallest subset of community organisms satisfying growth and production targets.
%
% USAGE:
%   result = minimalMicrobiome(community, varargin)
%
% INPUTS:
%   community:             Structure returned by buildCommunityModel (built with
%                          couple = true so absent organisms carry no metabolic flux).
%
% OPTIONAL INPUTS:
%   products:              Target community exchange reaction IDs (cell array of char)
%                          or struct array with fields rxn and weight (Default: {}).
%   growthFraction:        Fraction of full-community growth required (Default: 0.8).
%   productFraction:       Fraction of full-community production required (Default: 0.8).
%   growthOptimumFraction: Per-organism growth fraction maintained while measuring
%                          full-community production capacity (Default: 0.99).
%   required:              Cell array of organism names forced to remain present
%                          (Default: {}).
%   tol:                   Flux threshold for extraction and required anchors
%                          (Default: 1e-4).
%   solveTime:             MILP time limit in seconds (Default: 300).
%   seed:                  Optional RNG seed (Default: []).
%
% OUTPUTS:
%   result:                Struct with fields community, present, absent,
%                          membership, growth, production, requiredGrowth,
%                          requiredProduction, fullGrowth, fullProduction,
%                          and summary.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: buildCommunityModel, communitySubset, gapfillCommunity

if ~isstruct(community) || ~isfield(community, 'units')
    error('minimalMicrobiome:badCommunity', ...
        'community must be the structure buildCommunityModel returns.');
end

parser = inputParser();
parser.addParameter('products', {}, @(x) iscell(x) || ischar(x) || isstruct(x));
parser.addParameter('growthFraction', 0.8, @isnumeric);
parser.addParameter('productFraction', 0.8, @isnumeric);
parser.addParameter('growthOptimumFraction', 0.99, @isnumeric);
parser.addParameter('required', {}, @(x) iscell(x) || ischar(x));
parser.addParameter('tol', 1e-4, @isnumeric);
parser.addParameter('solveTime', 300, @isnumeric);
parser.addParameter('seed', [], @isnumeric);
parser.parse(varargin{:});
opt = parser.Results;

if isempty(community.couplingFactor)
    warning('minimalMicrobiome:notCoupled', ...
        ['This community was built without coupling, so an organism can ' ...
         'run its metabolism while not growing. Switching its binary off ' ...
         'then stops nothing, and the result will claim organisms are ' ...
         'absent that are still feeding the rest. Build it with ''couple'' ' ...
         'true.']);
end

tol = opt.tol;
organisms = community.organisms(:);
anchors = community.biomassReactions(:);
model = community.model;

required = opt.required;
if ischar(required)
    required = {required};
end
required = unique(required(:), 'stable');
unknown = setdiff(required, organisms);
if ~isempty(unknown)
    error('minimalMicrobiome:unknownOrganism', ...
        'Not an organism of this community: %s.', strjoin(unknown(:)', ', '));
end

[products, productWeights] = resolveProducts(model, opt.products);

%% 1. what the whole community manages
full = optimizeCbModel(changeObjective(model, anchors));
if full.stat ~= 1 || full.f <= 0
    error('minimalMicrobiome:noGrowth', ...
        ['The full community cannot grow (status %d, growth %g), so no ' ...
         'subset of it can either. Check the medium before the ' ...
         'membership.'], full.stat, full.f);
end
fullGrowth = full.f;
perOrganism = full.x(findRxnIDs(model, anchors));

%% 2. how much it can produce while still growing
fullProduction = 0;
if ~isempty(products)
    held = model;
    at = findRxnIDs(held, anchors);
    held.lb(at) = max(held.lb(at), opt.growthOptimumFraction * perOrganism);
    held = changeObjective(held, products, productWeights);
    made = optimizeCbModel(held, 'max');
    if made.stat == 1
        fullProduction = made.f;
    else
        warning('minimalMicrobiome:noProduction', ...
            ['The full community cannot produce the requested metabolites ' ...
             'while every organism keeps %g of its growth (status %d). The ' ...
             'production requirement is therefore zero.'], ...
            opt.growthOptimumFraction, made.stat);
    end
end

requiredGrowth = opt.growthFraction * fullGrowth;
requiredProduction = opt.productFraction * fullProduction;
fprintf(['minimalMicrobiome: the full community grows at %.4g and produces ' ...
         '%.4g; requiring %.4g and %.4g.\n'], fullGrowth, fullProduction, ...
        requiredGrowth, requiredProduction);

%% 3. the smallest membership that still meets both
constrained = addCOBRAConstraints(model, anchors, requiredGrowth, ...
    'c', ones(1, numel(anchors)), 'dsense', 'G', ...
    'ConstraintID', 'spectraCommunityGrowth');
if ~isempty(products) && requiredProduction > 0
    constrained = addCOBRAConstraints(constrained, products, requiredProduction, ...
        'c', productWeights(:)', 'dsense', 'G', ...
        'ConstraintID', 'spectraCommunityProduction');
end

isRequired = ismember(organisms, required);
at = findRxnIDs(constrained, anchors);
constrained.lb(at(isRequired)) = max(constrained.lb(at(isRequired)), tol);

weights = zeros(numel(constrained.rxns), 1);
weights(at(~isRequired)) = 1;
candidates = anchors(~isRequired);

if isempty(candidates)
    selectedRxns = anchors;
else
    % With coupling, and it is not optional here: an organism whose binary
    % is off must be unable to carry flux anywhere, and the coupling is the
    % only thing that says so. The growth and production requirements this
    % call has to respect are coupling constraints too.
    [~, ~, selection] = spectraME(constrained, [], tol, 'stoichiometry', ...
        weights, 1, [], 'minNetMILP', opt.solveTime, false, ...
        {}, opt.seed, candidates, [], [], true);
    if isempty(selection)
        error('minimalMicrobiome:noSelection', ...
            ['The mixed-integer solve returned no membership. It was most ' ...
             'likely infeasible: the growth and production required of the ' ...
             'minimal community cannot both be met.']);
    end
    selectedRxns = selection.selectedRxns;
end

present = organisms(isRequired | ismember(anchors, selectedRxns));
absent = setdiff(organisms, present, 'stable');

%% 4. what the minimal community actually achieves
minimal = communitySubset(community, present);
kept = minimal.biomassReactions(:);
grown = optimizeCbModel(changeObjective(minimal.model, kept));
growth = 0;
if grown.stat == 1
    growth = grown.f;
end

production = 0;
keptProducts = products(ismember(products, minimal.model.rxns));
if ~isempty(keptProducts)
    % Measured the way the requirement was: the most it can produce while
    % still growing. Reading production off the growth optimum instead
    % would report whatever the solver happened to do with the slack,
    % which is usually nothing.
    checking = addCOBRAConstraints(minimal.model, kept, requiredGrowth, ...
        'c', ones(1, numel(kept)), 'dsense', 'G', ...
        'ConstraintID', 'spectraCheckGrowth');
    keptWeights = productWeights(ismember(products, minimal.model.rxns));
    made = optimizeCbModel(changeObjective(checking, keptProducts, keptWeights), 'max');
    if made.stat == 1
        production = made.f;
    end
end

result.community = minimal;
result.present = present;
result.absent = absent;
result.membership = struct('name', organisms, ...
    'present', num2cell(ismember(organisms, present)));
result.growth = growth;
result.production = production;
result.requiredGrowth = requiredGrowth;
result.requiredProduction = requiredProduction;
result.fullGrowth = fullGrowth;
result.fullProduction = fullProduction;
result.summary = sprintf(['%d of %d organisms; growth %.4g (needed %.4g), ' ...
    'production %.4g (needed %.4g)\n  kept:    %s\n  dropped: %s'], ...
    numel(present), numel(organisms), growth, requiredGrowth, ...
    production, requiredProduction, listOf(present), listOf(absent));
end


function [products, weights] = resolveProducts(model, given)
% Returns the product exchanges and their weights, checked against the model.
if isempty(given)
    products = cell(0, 1);
    weights = zeros(0, 1);
    return
end
if ischar(given)
    given = {given};
end
if isstruct(given)
    products = {given.rxn}';
    weights = reshape([given.weight], [], 1);
else
    products = given(:);
    weights = ones(numel(products), 1);
end
missing = products(findRxnIDs(model, products) == 0);
if ~isempty(missing)
    error('minimalMicrobiome:unknownProduct', ...
        ['No reaction %s in the community model. A product is named by its ' ...
         'community exchange reaction, which is the only place anything ' ...
         'leaves the system.'], missing{1});
end
end


function text = listOf(names)
% Returns a readable list, or 'none' for an empty one.
if isempty(names)
    text = 'none';
else
    text = strjoin(names(:)', ', ');
end
end
