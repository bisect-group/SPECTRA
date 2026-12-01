function [modelNew, unusedGenes] = fastRemoveUnusedGenes(model)
% Prunes genes not associated with any reaction in a COBRA model structure
% and renumbers GPR index references in model.rules in a single vectorized pass.
%
% USAGE:
%   [modelNew, unusedGenes] = fastRemoveUnusedGenes(model)
%
% INPUTS:
%   model:        COBRA model structure.
%
% OUTPUTS:
%   modelNew:     COBRA model structure with unused genes removed across all
%                 gene-indexed fields and updated x(i) indices in model.rules.
%   unusedGenes:  Cell array of removed gene identifiers.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras

modelNew = model;
if ~isfield(modelNew, 'genes')
    if isfield(modelNew, 'grRules')
        modelNew.genes = {};
        w = warning('off', 'all');
        Cleanup = onCleanup(@() warning(w));
        modelNew = generateRules(modelNew);
        clear Cleanup;
    else
        unusedGenes = {};
        return;
    end
end

nRxns  = numel(modelNew.rxns);
nGenes = numel(modelNew.genes);
if nGenes == 0
    unusedGenes = modelNew.genes;
    return;
end

if ~isfield(modelNew, 'rules') && isfield(modelNew, 'grRules')
    modelNew = generateRules(modelNew);
end

% Vectorized sparse triplet assembly when rxnGeneMat is absent or stale
if ~isfield(modelNew, 'rxnGeneMat') || size(modelNew.rxnGeneMat, 1) ~= nRxns || size(modelNew.rxnGeneMat, 2) ~= nGenes
    if isfield(modelNew, 'rules') && ~isempty(modelNew.rules)
        toks = regexp(modelNew.rules, 'x\((\d+)\)', 'tokens');
        lens = cellfun('length', toks);
        hasT = find(lens > 0);
        if isempty(hasT)
            modelNew.rxnGeneMat = sparse(nRxns, nGenes);
        else
            flatCell = [toks{hasT}];
            flatStrs = [flatCell{:}];
            colIdx   = sscanf(sprintf('%s ', flatStrs{:}), '%d');
            rowIdx   = repelem(hasT(:), lens(hasT));
            modelNew.rxnGeneMat = spones(sparse(rowIdx, colIdx, 1, nRxns, nGenes));
        end
    else
        modelNew.rxnGeneMat = sparse(nRxns, nGenes);
    end
end

keepGenes     = any(modelNew.rxnGeneMat, 1).';
genesToRemove = ~keepGenes;
unusedGenes   = modelNew.genes(genesToRemove);

if ~any(genesToRemove)
    return;
end

% Single-pass renumbering of x(oldIdx) -> x(newIdx) across non-empty rules
if isfield(modelNew, 'rules') && ~isempty(modelNew.rules)
    hasRule = ~cellfun('isempty', modelNew.rules);
    if any(hasRule)
        bigStr = strjoin(modelNew.rules(hasRule), newline);
        [matches, parts] = regexp(bigStr, '(?<=x\()\d+(?=\))', 'match', 'split');
        if ~isempty(matches)
            oldNums = sscanf(sprintf('%s ', matches{:}), '%d');
            if any(genesToRemove(oldNums))
                modelNew = removeFieldEntriesForType(modelNew, genesToRemove, 'genes', nGenes);
                return;
            end
            newIdxMap = zeros(nGenes, 1);
            newIdxMap(keepGenes) = 1:sum(keepGenes);
            newNums = newIdxMap(oldNums);
            numLUT  = compose('%d', (1:sum(keepGenes)).');
            repl    = numLUT(newNums).';
            interleaved = [parts(1:end-1); repl];
            rebuilt = [interleaved{:}, parts{end}];
            modelNew.rules(hasRule) = strsplit(rebuilt, newline, 'CollapseDelimiters', false).';
        end
    end
end

% Slice all gene-dimensioned fields on the COBRA model structure
[fields, dimensions] = getModelFieldsForType(modelNew, 'genes', nGenes);
for i = 1:numel(fields)
    f = fields{i};
    d = dimensions(i);
    val = modelNew.(f);
    if d == 1
        modelNew.(f) = val(keepGenes, :);
    elseif d == 2
        modelNew.(f) = val(:, keepGenes);
    end
end
end
