function res = q43_commit_core(models, DBs, mediaSpec, mode, nPerm, seed, strainScores, permMap, requireATPM, fixedOrder)
% Faithful implementation of Wendering & Nikoloski (2022) COMMIT
% (PLOS Comput. Biol. 18(3):e1009906, github.com/pwendering/COMMIT)
% supporting both:
%   - mode = 'actual'      : Native COMMIT (options.m weights, auxo_media for S(1),
%                            reversible expansion rev_cand, Lipinski permeability
%                            findPotentialExcMets sink LP + export_/sink_ additions, eps=1e-3)
%   - mode = 'safeguarded' : Safeguarded COMMIT (strict SAAC uptake bounds for all S(1..k),
%                            no non-SAAC exchange fallback, no rev_cand reversal of irreversible
%                            draft rxns, no artificial cytosolic diffusion export_/sink_ leaks,
%                            matched DIAMOND continuous weights & v_bio >= 0.1 threshold)
%
% Evaluates nPerm random species orderings (e.g. nPerm = 100) and extracts exact metrics
% at P = 1, P = 20, and P = nPerm (100).

rng(seed, 'twister');
tStartTotal = tic;
k = numel(models);

% Pre-normalize models and deduplicated DBs to bracket compartment notation [c], [e], [p]
% while preserving exact mapping back to original DB reaction IDs (avoids OOM in parfor!)
prepModels = cell(k, 1);
uniqueDBs = {};
uniqueDBKeys = {};
dbIdxPerModel = zeros(k, 1);
strainSeqCell = cell(k, 1);
strainContWCell = cell(k, 1);
auxoMedia = cell(k, 1);
saacMask = mediaSpec.lb < 0;
saacMetsBracket = unique(regexprep(mediaSpec.exc_mets(saacMask), '\((.)\)$', '[$1]'), 'stable');

for i = 1:k
    mOrig = models{i};
    m = struct();
    m.S = sparse(mOrig.S);
    m.rxns = mOrig.rxns(:);
    m.origRxns = mOrig.rxns(:);
    m.origMets = mOrig.mets(:);
    m.mets = regexprep(mOrig.mets(:), '\((.)\)$', '[$1]');
    m.lb = double(mOrig.lb(:));
    m.ub = double(mOrig.ub(:));
    m.c  = double(mOrig.c(:));
    if requireATPM
        atpmIdx = find(ismember(m.rxns, {'ATPM', 'R_ATPM'}));
        if ~isempty(atpmIdx)
            m.lb(atpmIdx) = max(m.lb(atpmIdx), 0.1);
        end
    end
    bioIdx = find(m.c ~= 0, 1);
    if isempty(bioIdx)
        bioIdx = find(contains(lower(m.rxns), 'bio'), 1);
        m.c(:) = 0;
        m.c(bioIdx) = 1;
    end
    prepModels{i} = m;

    if numel(DBs) == 1
        dbOrig = DBs{1};
    else
        dbOrig = DBs{i};
    end
    dbKey = sprintf('%d_%d_%s', numel(dbOrig.rxns), numel(dbOrig.mets), dbOrig.rxns{1});
    uLoc = find(strcmp(uniqueDBKeys, dbKey), 1);
    if isempty(uLoc)
        uLoc = numel(uniqueDBs) + 1;
        uniqueDBKeys{uLoc} = dbKey; %#ok<AGROW>
        uniqueDBs{uLoc} = prepare_commit_db(dbOrig, permMap); %#ok<AGROW>
    end
    dbIdxPerModel(i) = uLoc;
    dbRef = uniqueDBs{uLoc};

    % Attach lightweight strain-specific sequence vectors
    if ~isempty(strainScores) && ~isempty(strainScores{i})
        scTbl = strainScores{i};
        hasSeq = ismember(dbRef.rxns, scTbl.reaction(scTbl.normalized_score > 0));
        contW = 100 * ones(numel(dbRef.rxns), 1);
        [ia, ib] = ismember(scTbl.reaction, dbRef.rxns);
        contW(ib(ia)) = 100 ./ (1 + max(0, scTbl.normalized_score(ia)));
    else
        hasSeq = false(numel(dbRef.rxns), 1);
        contW = 100 * ones(numel(dbRef.rxns), 1);
    end
    strainSeqCell{i} = hasSeq;
    strainContWCell{i} = contW;
end

% Media lookup in bracket [e] format (keep most permissive uptake/secretion if aliases exist)
mediaMapLB = containers.Map('KeyType', 'char', 'ValueType', 'double');
mediaMapUB = containers.Map('KeyType', 'char', 'ValueType', 'double');
for j = 1:numel(mediaSpec.exc_mets)
    mb = regexprep(mediaSpec.exc_mets{j}, '\((.)\)$', '[$1]');
    if isKey(mediaMapLB, mb)
        mediaMapLB(mb) = min(mediaMapLB(mb), mediaSpec.lb(j));
        mediaMapUB(mb) = max(mediaMapUB(mb), mediaSpec.ub(j));
    else
        mediaMapLB(mb) = mediaSpec.lb(j);
        mediaMapUB(mb) = mediaSpec.ub(j);
    end
end

% For 'actual' COMMIT, pre-determine auxo_media{i} for first organism S(1)
nLPsAuxo = 0;
if strcmp(mode, 'actual')
    for i = 1:k
        dbTmp = uniqueDBs{dbIdxPerModel(i)};
        [auxM, lpUsed] = compute_auxo_medium(prepModels{i}, dbTmp, saacMetsBracket);
        auxoMedia{i} = auxM;
        nLPsAuxo = nLPsAuxo + lpUsed;
    end
else
    for i = 1:k
        auxoMedia{i} = saacMetsBracket;
    end
end

% Generate nPerm unique random permutations (or use fixedOrder if provided for fast replay)
if exist('fixedOrder', 'var') && ~isempty(fixedOrder)
    nPerm = 1;
    solutions = reshape(fixedOrder, 1, k);
else
    solutions = zeros(nPerm, k);
    for p = 1:nPerm
        cand = randperm(k);
        tries = 0;
        while p > 1 && any(all(solutions(1:p-1, :) == cand, 2)) && tries < 50
            cand = randperm(k);
            tries = tries + 1;
        end
        solutions(p, :) = cand;
    end
end

gfCounts = zeros(nPerm, k);
excCounts = zeros(nPerm, k);
bioFluxes = zeros(nPerm, k);
depScores = zeros(nPerm, 1);
permTimes = zeros(nPerm, 1);
permLPs = zeros(nPerm, 1);

tParStart = tic;
parfor p = 1:nPerm
    q43_init_cobra_gurobi();
    tP = tic;
    [gfRow, excRow, bioRow, depVal, lpCnt] = run_single_succession( ...
        prepModels, uniqueDBs, dbIdxPerModel, strainSeqCell, strainContWCell, ...
        solutions(p, :), saacMetsBracket, auxoMedia, ...
        mediaMapLB, mediaMapUB, mode, false);
    gfCounts(p, :) = gfRow;
    excCounts(p, :) = excRow;
    bioFluxes(p, :) = bioRow;
    depScores(p) = depVal;
    permTimes(p) = toc(tP);
    permLPs(p) = lpCnt;
end
tParWall = toc(tParStart);

% Helper to select optimal ordering among first P permutations (exact COMMIT tie-breaking lines 405-431)
P_list = unique([1, min(20, nPerm), nPerm]);
subResults = struct();
epsFeasSelect = 1e-3;
if ~strcmp(mode, 'actual')
    epsFeasSelect = 0.1 - 1e-6;
end

for idxP = 1:numel(P_list)
    Pcur = P_list(idxP);
    optIdx = select_best_commit_perm(gfCounts(1:Pcur, :), depScores(1:Pcur), ...
                                     excCounts(1:Pcur, :), bioFluxes(1:Pcur, :), epsFeasSelect);
    bestOrder = solutions(optIdx, :);

    tReplay = tic;
    [gfRow, excRow, bioRow, depVal, lpReplay, GF_raw, GF_clean, GF_with_export, EX_final, artStats] = ...
        run_single_succession(prepModels, uniqueDBs, dbIdxPerModel, strainSeqCell, strainContWCell, ...
                              bestOrder, saacMetsBracket, auxoMedia, ...
                              mediaMapLB, mediaMapUB, mode, true);
    replayTime = toc(tReplay);

    % Count newly added non-EX reactions using exact Query 2.4 normalize_nonex logic
    addedNonEx = zeros(k, 1);
    for i = 1:k
        origM = models{i};
        bioIdx = find(origM.c ~= 0, 1);
        if isempty(bioIdx), bioIdx = find(contains(lower(origM.rxns), 'bio'), 1); end
        bioID = origM.rxns{bioIdx};
        dr_ne = normalize_nonex_local(origM.rxns, bioID);
        gf_ne = normalize_nonex_local(GF_clean{i}.rxns, bioID);
        addedNonEx(i) = numel(setdiff(gf_ne, dr_ne));
    end

    tag = sprintf('P%d', Pcur);
    subResults.(tag).P = Pcur;
    subResults.(tag).optPermIdx = optIdx;
    subResults.(tag).bestOrder = bestOrder;
    subResults.(tag).addedNonExPerSpecies = addedNonEx;
    subResults.(tag).totalAddedNonEx = sum(addedNonEx);
    subResults.(tag).medianAddedNonEx = median(addedNonEx);
    subResults.(tag).iqrAddedNonEx = iqr(addedNonEx);
    subResults.(tag).commitInternalGfSum = sum(gfRow);
    subResults.(tag).exchangedMetsCount = numel(EX_final);
    subResults.(tag).bioFluxes = bioRow;
    subResults.(tag).depScore = depVal;
    subResults.(tag).artStats = artStats;
    % Wall time estimate for Pcur permutations on current worker pool + replay
    subResults.(tag).wallTimeSec = tParWall * (Pcur / nPerm) + replayTime;
    subResults.(tag).serialPermTimeSumSec = sum(permTimes(1:Pcur)) + replayTime;
    subResults.(tag).totalLPs = nLPsAuxo + sum(permLPs(1:Pcur)) + lpReplay;
    subResults.(tag).GF_clean = GF_clean;
    subResults.(tag).GF_with_export = GF_with_export;
    subResults.(tag).GF_raw = GF_raw;
end

res = struct();
res.mode = mode;
res.k = k;
res.nPerm = nPerm;
res.totalWallSec = toc(tStartTotal);
res.peakRSS_MB = read_peak_rss_mb();
res.permTotalAddedMatrix = sum(gfCounts, 2);
res.permTimes = permTimes;
res.permLPs = permLPs;
res.nLPsAuxo = nLPsAuxo;
res.sub = subResults;
end

%% ========================================================================
function db = prepare_commit_db(dbOrig, permMap)
% Remove EX_ reactions from universal DB (handled explicitly via medium & EX)
exMask = startsWith(dbOrig.rxns, 'EX_');
keepCols = find(~exMask);
db = struct();
db.S = sparse(dbOrig.S(:, keepCols));
db.rxns = dbOrig.rxns(keepCols);
db.origRxns = db.rxns;
db.origMets = dbOrig.mets(:);
db.mets = regexprep(dbOrig.mets(:), '\((.)\)$', '[$1]');
db.lb = double(dbOrig.lb(keepCols));
db.ub = double(dbOrig.ub(keepCols));
if isfield(dbOrig, 'metNames')
    tmpMetNames = dbOrig.metNames;
else
    tmpMetNames = {};
end

% Identify transport reactions (spanning >1 compartment)
nR = numel(db.rxns);
isTrans = false(nR, 1);
compsPerMet = regexp(db.mets, '\[[^\]]+\]$', 'match', 'once');
for r = 1:nR
    mIdx = find(db.S(:, r) ~= 0);
    if numel(unique(compsPerMet(mIdx))) > 1
        isTrans(r) = true;
    end
end
db.transport = isTrans;

% Identify Lipinski-permeable metabolites
nM = numel(db.mets);
metPerm = false(nM, 1);
for m = 1:nM
    base = lower(regexprep(db.mets{m}, '\[[^\]]+\]$', ''));
    base = regexprep(base, '^m_', '');
    if isKey(permMap, base)
        metPerm(m) = permMap(base);
    elseif ~isempty(tmpMetNames) && m <= numel(tmpMetNames) && ~isempty(tmpMetNames{m})
        nmKey = ['name:' lower(strtrim(tmpMetNames{m}))];
        if isKey(permMap, nmKey)
            metPerm(m) = permMap(nmKey);
        end
    end
end
db.metPermeability = metPerm;

% rxnPermeability: transport reactions touching a permeable metabolite (addNamesPermeabilityToGfDb.m)
permMetRows = find(metPerm);
if ~isempty(permMetRows)
    touchesPerm = any(db.S(permMetRows, :) ~= 0, 1)';
else
    touchesPerm = false(nR, 1);
end
db.rxnPermeability = db.transport & touchesPerm;
end

%% ========================================================================
function [auxM, nLPs] = compute_auxo_medium(model, db, saacMets)
% Determine auxotrophic medium for organism when placed first in COMMIT ordering
% If model + DB grows on SAAC alone, auxo_media = SAAC; otherwise add minimal [e] imports
nLPs = 0;
% Strip existing EX_ from model via direct column slicing
keepColsM = ~startsWith(model.rxns, 'EX_');
m = model;
m.S = model.S(:, keepColsM);
m.rxns = model.rxns(keepColsM);
m.origRxns = model.origRxns(keepColsM);
m.lb = model.lb(keepColsM);
m.ub = model.ub(keepColsM);
m.c  = model.c(keepColsM);
% Combine m and db on all extracellular [e] metabolites with high penalty on non-SAAC uptake
allMets = unique([db.mets; m.mets], 'stable');
extMets = allMets(endsWith(allMets, '[e]'));
% Check if SAAC alone supports growth >= 1e-3 in m U db
[~, okSAAC, lp1] = test_db_growth(m, db, saacMets);
nLPs = nLPs + lp1;
if okSAAC
    auxM = saacMets;
else
    % Open minimal additional extracellular metabolites via L1 penalty
    [extraMets, lp2] = find_minimal_auxo_mets(m, db, saacMets, extMets);
    nLPs = nLPs + lp2;
    auxM = unique([saacMets(:); extraMets(:)], 'stable');
end
end

function [vBio, ok, nLPs] = test_db_growth(m, db, medMets)
allMets = unique([db.mets; m.mets], 'stable');
[~, iaM] = ismember(m.mets, allMets);
[~, iaD] = ismember(db.mets, allMets);
[rM, cM, vM] = find(m.S);
S1 = sparse(iaM(rM), cM, vM, numel(allMets), numel(m.rxns));
[rD, cD, vD] = find(db.S);
S2 = sparse(iaD(rD), cD, vD, numel(allMets), numel(db.rxns));
medIn = intersect(medMets, allMets);
[~, iaE] = ismember(medIn, allMets);
S_ex = sparse(iaE, 1:numel(medIn), 1, numel(allMets), numel(medIn)); % import +1 into [e]
outRows = find(endsWith(allMets, '[e]') | contains(lower(allMets), 'biomass'));
S_out = sparse(outRows, 1:numel(outRows), -1, numel(allMets), numel(outRows));
lp.A = [S1, S2, S_ex, S_out];
lp.b = zeros(numel(allMets), 1);
lp.lb = [m.lb; db.lb; zeros(numel(medIn) + numel(outRows), 1)];
lp.ub = [m.ub; db.ub; 1000 * ones(numel(medIn), 1); 100000 * ones(numel(outRows), 1)];
bioIdx = find(m.c ~= 0, 1);
lp.lb(bioIdx) = 0;
lp.ub(bioIdx) = 2.81;
lp.c = zeros(size(lp.A, 2), 1);
lp.c(bioIdx) = 1;
lp.osense = -1;
lp.csense = repmat('E', numel(allMets), 1);
sol = solveCobraLP(lp, 'feasTol', 1e-8, 'optTol', 1e-8);
nLPs = 1;
if sol.stat == 1 && ~isempty(sol.full) && sol.full(bioIdx) >= 1e-3
    vBio = sol.full(bioIdx);
    ok = true;
else
    vBio = 0;
    ok = false;
end
end

function [extraMets, nLPs] = find_minimal_auxo_mets(m, db, saacMets, extMets)
allMets = unique([db.mets; m.mets], 'stable');
[~, iaM] = ismember(m.mets, allMets);
[~, iaD] = ismember(db.mets, allMets);
[rM, cM, vM] = find(m.S);
S1 = sparse(iaM(rM), cM, vM, numel(allMets), numel(m.rxns));
[rD, cD, vD] = find(db.S);
S2 = sparse(iaD(rD), cD, vD, numel(allMets), numel(db.rxns));
candMets = setdiff(extMets, saacMets);
medIn = intersect(saacMets, allMets);
[~, iaS] = ismember(medIn, allMets);
[~, iaC] = ismember(candMets, allMets);
S_saac = sparse(iaS, 1:numel(medIn), 1, numel(allMets), numel(medIn));
S_cand = sparse(iaC, 1:numel(candMets), 1, numel(allMets), numel(candMets));
outRows = find(endsWith(allMets, '[e]') | contains(lower(allMets), 'biomass'));
S_exp  = sparse(outRows, 1:numel(outRows), -1, numel(allMets), numel(outRows));
lp.A = [S1, S2, S_saac, S_cand, S_exp];
lp.b = zeros(numel(allMets), 1);
bioIdx = find(m.c ~= 0, 1);
lb = [m.lb; db.lb; zeros(numel(medIn), 1); zeros(numel(candMets), 1); zeros(size(S_exp, 2), 1)];
ub = [m.ub; db.ub; 1000 * ones(numel(medIn), 1); 1000 * ones(numel(candMets), 1); 1000 * ones(size(S_exp, 2), 1)];
lb(bioIdx) = 0.1;
lp.lb = lb;
lp.ub = ub;
lp.c = [zeros(numel(m.rxns) + numel(db.rxns) + numel(medIn), 1); ones(numel(candMets), 1); zeros(size(S_exp, 2), 1)];
lp.osense = 1;
lp.csense = repmat('E', numel(allMets), 1);
sol = solveCobraLP(lp, 'feasTol', 1e-8, 'optTol', 1e-8);
nLPs = 1;
if (sol.stat ~= 1 || isempty(sol.full))
    lp.lb(bioIdx) = 1e-3;
    sol = solveCobraLP(lp, 'feasTol', 1e-8, 'optTol', 1e-8);
    nLPs = nLPs + 1;
end
if sol.stat == 1 && ~isempty(sol.full)
    offset = numel(m.rxns) + numel(db.rxns) + numel(medIn);
    uFlux = sol.full(offset + 1 : offset + numel(candMets));
    extraMets = candMets(uFlux > 1e-6);
else
    extraMets = {};
end
end

%% ========================================================================
function [gfRow, excRow, bioRow, depVal, totalLPs, GF_raw, GF_clean, GF_with_export, EX, artStats] = ...
    run_single_succession(prepModels, uniqueDBs, dbIdxPerModel, strainSeqCell, strainContWCell, ...
                          S_order, medium, auxoMedia, mediaMapLB, mediaMapUB, mode, keepModels)

k = numel(prepModels);
gfRow = zeros(1, k);
excRow = zeros(1, k);
bioRow = zeros(1, k);
totalLPs = 0;
EX = {};

if keepModels
    GF_raw = cell(k, 1);
    GF_clean = cell(k, 1);
    GF_with_export = cell(k, 1);
else
    GF_raw = {};
    GF_clean = {};
    GF_with_export = {};
end

artStats = struct('nReversed', 0, 'nExUptakeAdded', 0, 'nExportAdded', 0, 'nSinkAdded', 0);

auxoFirst = auxoMedia{S_order(1)};
M_curr = auxoFirst;

for step = 1:k
    i = S_order(step);
    model = prepModels{i};
    db = uniqueDBs{dbIdxPerModel(i)};
    db.hasSeq = strainSeqCell{i};
    db.contWeight = strainContWCell{i};

    % Remove existing uptake / EX_ reactions from draft model (COMMIT gapFillSuccession.m lines 50-52)
    exMask = startsWith(model.rxns, 'EX_') | ((sum(model.S == 1, 1)' == 1) & (sum(model.S ~= 0, 1)' == 1));
    % Never remove biomass!
    exMask(model.c ~= 0) = false;
    if any(exMask)
        keepColsM = ~exMask;
        model.S = model.S(:, keepColsM);
        model.rxns = model.rxns(keepColsM);
        model.origRxns = model.origRxns(keepColsM);
        model.lb = model.lb(keepColsM);
        model.ub = model.ub(keepColsM);
        model.c  = model.c(keepColsM);
    end

    % Run conditional FastGapFilling for organism i given current M_curr and EX
    [gfM_irr, addedOrigDBRxns, revUsedRxns, vBioOpt, nRevUsed, nExUsed, lpUsed1] = ...
        cond_fast_gap_fill_single(model, db, M_curr, EX, mediaMapLB, mediaMapUB, mode);
    totalLPs = totalLPs + lpUsed1;
    bioRow(i) = vBioOpt;
    % Exact COMMIT gapFillSuccession.m line 117: numel(addedRxns) - sum(contains(addedRxns, 'sink_'))
    gfRow(i) = numel(addedOrigDBRxns) + nRevUsed + nExUsed;
    artStats.nReversed = artStats.nReversed + nRevUsed;
    artStats.nExUptakeAdded = artStats.nExUptakeAdded + nExUsed;

    % Determine newly exchangeable / secreted metabolites P to update EX
    exchCytMets = {};
    if strcmp(mode, 'actual')
        % Exact COMMIT findPotentialExcMets (alpha = 0.9) on Lipinski-permeable + transported [c] mets
        [exchCytMets, activeExtMets, lpUsed2] = commit_potential_exc_mets_actual(gfM_irr, M_curr, db, 0.9);
        totalLPs = totalLPs + lpUsed2;
        extFromCyt = regexprep(exchCytMets, '\[c\]$', '[e]');
        extFromCyt = setdiff(extFromCyt, M_curr, 'stable');
        P = unique([extFromCyt(:); activeExtMets(:)], 'stable');
        artStats.nExportAdded = artStats.nExportAdded + numel(exchCytMets);
        artStats.nSinkAdded = artStats.nSinkAdded + numel(P);
    else
        % Safeguarded COMMIT: strictly extracellular [e] metabolites genuinely net-secretable
        % (v_export >= 1e-5) while sustaining v_bio >= 0.1, with NO artificial [c]->[e] diffusion or sinks
        [P, lpUsed2] = commit_secretable_ext_mets_safeguarded(gfM_irr, M_curr, 0.1);
        totalLPs = totalLPs + lpUsed2;
    end

    EX = union(EX, P);
    excRow(i) = numel(P);

    if keepModels
        GF_raw{i} = gfM_irr;
        % Reconstruct clean reversible COBRA model in original draft/DB namespace:
        % union of original draft model (models{i}), newly added DB reactions, and COMMIT reversed reactions
        GF_clean{i} = build_clean_merged_model(prepModels{i}, db, addedOrigDBRxns, revUsedRxns);
        if strcmp(mode, 'actual') && ~isempty(exchCytMets)
            GF_with_export{i} = add_commit_diffusion_exports(GF_clean{i}, exchCytMets);
        else
            GF_with_export{i} = GF_clean{i};
        end
    end

    % Minimal medium (SAAC) used for all subsequent organisms S(2..k)
    M_curr = medium;
end

if ~isempty(auxoFirst)
    depVal = numel(intersect(auxoFirst, EX)) / numel(auxoFirst);
else
    depVal = 1.0;
end
end

%% ========================================================================
function [gfM_irr, addedOrigDBRxns, revUsedRxns, vBioOpt, nRevUsed, nExUsed, nLPs] = ...
    cond_fast_gap_fill_single(model, db, M_curr, EX, mediaMapLB, mediaMapUB, mode)
% Exact binary-search LP of COMMIT condFastGapFilling.m

nLPs = 0;
isActual = strcmp(mode, 'actual');
if isActual
    epsBio = 1e-3;
    bioUB = 2.81;
else
    epsBio = 0.1;
    bioUB = 1000.0;
end
prec = 1e-6;

% Add medium M_curr exchange reactions to model before irreversible split
allExtNeeded = unique([M_curr(:); EX(:)], 'stable');
% Ensure all medium/EX [e] metabolites exist in unified metabolite list
% First strip DB reactions already present in model (by base reaction ID)
inModelMask = ismember(db.origRxns, model.origRxns);
dbSub = db;
if any(inModelMask)
    keepIdx = find(~inModelMask);
    dbSub.rxns = db.rxns(keepIdx);
    dbSub.origRxns = db.origRxns(keepIdx);
    dbSub.S = db.S(:, keepIdx);
    dbSub.lb = db.lb(keepIdx);
    dbSub.ub = db.ub(keepIdx);
    dbSub.transport = db.transport(keepIdx);
    dbSub.rxnPermeability = db.rxnPermeability(keepIdx);
    dbSub.hasSeq = db.hasSeq(keepIdx);
    dbSub.contWeight = db.contWeight(keepIdx);
end

% Split DB into non-negative forward & backward columns
[S_db, lb_db, ub_db, dbMapIdx, dbTrans, dbPerm, dbSeq, dbContW] = split_db_irrev(dbSub);

% Split draft model into non-negative irreversible columns (keeping negative-only flipped, condFastGapFilling lines 76-82)
[S_m, lb_m, ub_m, rxns_m, c_m, revCandColsInM] = split_model_irrev(model);

% Unified metabolite set across db, model, M_curr, EX, and all [e] metabolites
uMets = unique([dbSub.mets; model.mets; allExtNeeded(:)], 'stable');
nMets = numel(uMets);
[~, locDB] = ismember(dbSub.mets, uMets);
[~, locM]  = ismember(model.mets, uMets);

[rD, cD, vD] = find(S_db);
A_db = sparse(locDB(rD), cD, vD, nMets, size(S_db, 2));

[rM, cM, vM] = find(S_m);
A_m = sparse(locM(rM), cM, vM, nMets, size(S_m, 2));

% Reversible expansion candidates of irreversible draft reactions (COMMIT Actual only!)
if isActual && ~isempty(revCandColsInM)
    A_rev = -A_m(:, revCandColsInM);
    nRev = size(A_rev, 2);
    lb_rev = zeros(nRev, 1);
    ub_rev = 1000 * ones(nRev, 1);
else
    A_rev = sparse(nMets, 0);
    nRev = 0;
    lb_rev = zeros(0, 1);
    ub_rev = zeros(0, 1);
end

% Medium M_curr uptake & secretion columns (weight 0, part of model environment)
[~, locMed] = ismember(M_curr, uMets);
locMed = locMed(locMed > 0);
medMetsValid = uMets(locMed);
nMed = numel(locMed);
% Uptake (+1 into [e]) and export (-1 from [e])
A_med_up = sparse(locMed, 1:nMed, 1, nMets, nMed);
ub_med_up = zeros(nMed, 1);
for j = 1:nMed
    mt = medMetsValid{j};
    if isActual
        ub_med_up(j) = 1000; % COMMIT addExchangeRxn default [-1000, 1000]
    else
        if isKey(mediaMapLB, mt)
            ub_med_up(j) = abs(mediaMapLB(mt)); % exact scaled SAAC uptake bound
        else
            ub_med_up(j) = 10;
        end
    end
end

% Export (-1 from [e] and any biomass pseudometabolite) for ALL [e]/biomass metabolites in uMets
extRowsOnly = find(endsWith(uMets, '[e]') & ~contains(lower(uMets), 'biomass'));
bioSinkRows = find(contains(lower(uMets), 'biomass'));
extRowsAll = unique([extRowsOnly(:); bioSinkRows(:)], 'stable');
nExtAll = numel(extRowsAll);
A_ext_out = sparse(extRowsAll, 1:nExtAll, -1, nMets, nExtAll);
ub_ext_out = 100000 * ones(nExtAll, 1);

% Cross-fed EX uptake columns (+1 into [e], weight = weights.uptake = 1)
exOnly = setdiff(EX(:), M_curr(:), 'stable');
[~, locEX] = ismember(exOnly, uMets);
locEX = locEX(locEX > 0);
nEX = numel(locEX);
A_ex_up = sparse(locEX, 1:nEX, 1, nMets, nEX);
ub_ex_up = 1000 * ones(nEX, 1);

% Official COMMIT condFastGapFilling.m line 319: dbModel_irr.S(:, logical(exchange_db)) = 0;
% Non-medium, non-EX database exchange columns are explicitly zeroed out in S (never permitted).
nOth = 0;
A_oth_up = sparse(nMets, 0);
ub_oth_up = zeros(0, 1);

% Assemble full LP matrix: [DB | Model | RevCand | MedUp | ExtOut | EX_Up]
nDB = size(A_db, 2);
nM  = size(A_m, 2);
A_full = [A_db, A_m, A_rev, A_med_up, A_ext_out, A_ex_up, A_oth_up];
lb_full = [lb_db; lb_m; lb_rev; zeros(nMed + nExtAll + nEX + nOth, 1)];
ub_full = [ub_db; ub_m; ub_rev; ub_med_up; ub_ext_out; ub_ex_up; ub_oth_up];

bioColInM = find(c_m ~= 0, 1);
bioCol = nDB + bioColInM;
lb_full(bioCol) = 0; % COMMIT binary search drives biomass via objective weight delta!
ub_full(bioCol) = bioUB;

% Penalty vector f (exact COMMIT condFastGapFilling.m lines 332-345)
mCols = size(A_full, 2);
f = zeros(mCols, 1);
offsetEX = nDB + nM + nRev + nMed + nExtAll;
if isActual
    f_db = 50 * ones(nDB, 1);              % weights.metabolic = 50
    f_db(dbTrans) = 100;                   % weights.transport = 100
    f_db(dbSeq) = 25;                      % weights.sequence  = 25
    f_db(dbPerm) = 50;                     % weights.permeable = 50 (applied after sequence, line 338!)
    f(1:nDB) = f_db;
    f(nDB + nM + (1:nRev)) = 25;           % weights.reverse   = 25
    f(offsetEX + (1:nEX)) = 1;             % weights.uptake    = 1
else
    % Safeguarded COMMIT: matched continuous DIAMOND weights (or 100 uniform on AGORA2)
    f(1:nDB) = dbContW;
    f(offsetEX + (1:nEX)) = 1;             % cross-fed uptake penalty = 1
end

% Binary search on biomass weight delta (exact COMMIT condFastGapFilling.m lines 352-402)
alpha = 0;
beta = 2 * mCols;
lp.A = A_full;
lp.b = zeros(nMets, 1);
lp.lb = lb_full;
lp.ub = ub_full;
lp.c = -f;
lp.osense = -1; % maximize delta * v_bio - f' * v
lp.csense = repmat('E', nMets, 1);

bestSol = [];
prevCount = inf;
hasFeas = false;

while abs(alpha - beta) > 1
    delta = floor(mean([alpha, beta]));
    lp.c = -f;
    lp.c(bioCol) = delta;
    sol = solveCobraLP(lp, 'feasTol', 1e-8, 'optTol', 1e-8);
    nLPs = nLPs + 1;
    if sol.stat == 1 && ~isempty(sol.full) && sol.full(bioCol) >= epsBio
        x = sol.full;
        candActive = (x(1:nDB) >= prec);
        revActive = (x(nDB + nM + (1:nRev)) >= prec);
        exActive = (x(offsetEX + (1:nEX)) >= prec);
        % Exact COMMIT condFastGapFilling.m lines 384-391: nz(rxns_model) = 0 includes DB + rev_cand + rxns_ex
        curCount = sum(candActive) + sum(revActive) + sum(exActive);
        if ~hasFeas || curCount <= prevCount
            beta = delta;
        else
            alpha = delta;
        end
        prevCount = curCount;
        bestSol = x;
        hasFeas = true;
    else
        alpha = delta;
    end
end

% Fallback if binary search upper bound beta=2*mCols had too small delta
if ~hasFeas
    lp.lb(bioCol) = epsBio;
    lp.c = f;
    lp.osense = 1; % minimize f' * v subject to v_bio >= epsBio
    sol = solveCobraLP(lp, 'feasTol', 1e-8, 'optTol', 1e-8);
    nLPs = nLPs + 1;
    if sol.stat == 1 && ~isempty(sol.full)
        bestSol = sol.full;
        hasFeas = true;
    end
end

if hasFeas
    dbUsedCols = find(bestSol(1:nDB) >= prec);
    addedOrigDBRxns = unique(dbSub.origRxns(dbMapIdx(dbUsedCols)), 'stable');
    revUsedCols = find(bestSol(nDB + nM + (1:nRev)) >= prec);
    if ~isempty(revUsedCols)
        revUsedRxns = rxns_m(revCandColsInM(revUsedCols));
    else
        revUsedRxns = {};
    end
    nRevUsed = numel(revUsedCols);
    vBioOpt = bestSol(bioCol);

    % Build extracted irreversible gap-filled model gfM_irr for secretion testing
    exUsedCols = offsetEX + find(bestSol(offsetEX + (1:nEX)) >= prec);
    nExUsed = numel(exUsedCols);
    othUsedCols = [];
    medCols = (nDB + nM + nRev) + (1:nMed);
    extOutCols = (nDB + nM + nRev + nMed) + (1:nExtAll);

    keepCols = [dbUsedCols(:); (nDB + (1:nM))'; (nDB + nM + revUsedCols(:)); ...
                medCols(:); extOutCols(:); exUsedCols(:); othUsedCols(:)];
    gfM_irr = struct();
    gfM_irr.S = A_full(:, keepCols);
    gfM_irr.mets = uMets;
    gfM_irr.lb = lb_full(keepCols);
    gfM_irr.ub = ub_full(keepCols);
    % Cap cross-fed EX uptake ub to gap-fill solution flux (COMMIT condFastGapFilling lines 486-489!)
    if isActual && ~isempty(exUsedCols)
        [~, locInKeep] = ismember(exUsedCols, keepCols);
        gfM_irr.ub(locInKeep) = bestSol(exUsedCols);
    end
    gfM_irr.c = zeros(numel(keepCols), 1);
    [~, bioInKeep] = ismember(bioCol, keepCols);
    gfM_irr.c(bioInKeep) = 1;
    gfM_irr.solFlux = bestSol(keepCols);
    % Only track true [e] extracellular exports (not biomass sink) for cross-feeding discovery
    trueExtOutCols = (nDB + nM + nRev + nMed) + find(ismember(extRowsAll, extRowsOnly));
    gfM_irr.extOutColsInKeep = find(ismember(keepCols, trueExtOutCols));
    gfM_irr.extOutMets = uMets(extRowsAll(ismember(extRowsAll, extRowsOnly)));
    % Track which columns in gfM_irr are intracellular/transport vs boundary exchanges
    nInternal = numel(dbUsedCols) + nM + numel(revUsedCols);
    gfM_irr.nInternal = nInternal;
else
    addedOrigDBRxns = {};
    revUsedRxns = {};
    nRevUsed = 0;
    nExUsed = 0;
    vBioOpt = 0;
    gfM_irr = struct('S', sparse(0,0), 'mets', {{}}, 'lb', [], 'ub', [], 'c', [], ...
                     'solFlux', [], 'extOutColsInKeep', [], 'extOutMets', {{}}, 'nInternal', 0);
end
end

%% ========================================================================
function [exchCytMets, activeExtMets, nLPs] = commit_potential_exc_mets_actual(gfM, M_curr, db, alpha)
% Exact COMMIT findPotentialExcMets.m + active extracellular metabolites (lines 486-499)
nLPs = 0;
if isempty(gfM.S)
    exchCytMets = {};
    activeExtMets = {};
    return;
end

% 1. Active extracellular metabolites in FBA optimal solution
lp0.A = gfM.S;
lp0.b = zeros(size(gfM.S, 1), 1);
lp0.lb = gfM.lb;
lp0.ub = gfM.ub;
lp0.c = gfM.c;
lp0.osense = -1;
lp0.csense = repmat('E', size(gfM.S, 1), 1);
sol0 = solveCobraLP(lp0, 'feasTol', 1e-8, 'optTol', 1e-8);
nLPs = nLPs + 1;
if sol0.stat == 1 && ~isempty(sol0.full)
    v = sol0.full;
    optBio = v(logical(gfM.c));
else
    v = gfM.solFlux;
    optBio = v(logical(gfM.c));
end

activeRows = any(gfM.S(:, v > 1e-3), 2);
activeExtMets = gfM.mets(activeRows & endsWith(gfM.mets, '[e]'));
activeExtMets = setdiff(activeExtMets, M_curr, 'stable');

% 2. Lipinski-permeable [c] metabolites + transported [c] metabolites in gfM
[~, locInDB] = ismember(gfM.mets, db.mets);
isPermMet = false(numel(gfM.mets), 1);
validLoc = locInDB > 0;
isPermMet(validLoc) = db.metPermeability(locInDB(validLoc));
cytPerm = gfM.mets(isPermMet & endsWith(gfM.mets, '[c]'));

% Find transported metabolites across internal+transport columns (1..nInternal)
transBase = {};
comps = regexp(gfM.mets, '\[[^\]]+\]$', 'match', 'once');
baseIDs = regexprep(gfM.mets, '\[[^\]]+\]$', '');
for c = 1:gfM.nInternal
    rIdx = find(gfM.S(:, c) ~= 0);
    if numel(unique(comps(rIdx))) > 1
        bSub = baseIDs(rIdx);
        [uB, ~, icB] = unique(bSub);
        cntB = accumarray(icB, 1);
        transBase = [transBase; uB(cntB > 1)]; %#ok<AGROW>
    end
end
candCyt = unique([strcat(unique(transBase), '[c]'); cytPerm(:)], 'stable');
[~, sinkRows] = ismember(candCyt, gfM.mets);
sinkRows = sinkRows(sinkRows > 0);
candCyt = gfM.mets(sinkRows);

if isempty(sinkRows) || optBio <= 0
    exchCytMets = {};
    return;
end

nSinks = numel(sinkRows);
S_sink = sparse(sinkRows, 1:nSinks, -1, size(gfM.S, 1), nSinks);
lp.A = [gfM.S, S_sink];
lp.b = zeros(size(gfM.S, 1), 1);
lp.lb = [gfM.lb; zeros(nSinks, 1)];
lp.lb(logical(gfM.c)) = alpha * optBio;
lp.ub = [gfM.ub; 1000 * ones(nSinks, 1)];
lp.c = [zeros(size(gfM.S, 2), 1); ones(nSinks, 1)];
lp.osense = -1; % maximize sum of sink fluxes
lp.csense = repmat('E', size(gfM.S, 1), 1);
solS = solveCobraLP(lp, 'feasTol', 1e-8, 'optTol', 1e-8);
nLPs = nLPs + 1;
if solS.stat == 1 && ~isempty(solS.full)
    nG = size(gfM.S, 2);
    vFull = solS.full(1:nG);
    sFlux = solS.full(nG + 1 : end);
    activeSink = (sFlux >= 1e-5);
    % Exact COMMIT findPotentialExcMets.m lines 735-745: exclude sink if uptake reaction for [e] met is active
    uptCols = find((sum(gfM.S == 1, 1) == 1) & (sum(gfM.S ~= 0, 1) == 1));
    for idxS = 1:numel(candCyt)
        if ~activeSink(idxS), continue; end
        extID = regexprep(candCyt{idxS}, '\[c\]$', '[e]');
        extRow = find(strcmp(gfM.mets, extID), 1);
        if ~isempty(extRow) && ~isempty(uptCols)
            uHit = uptCols(gfM.S(extRow, uptCols) > 0);
            if ~isempty(uHit) && any(vFull(uHit) > 1e-9)
                activeSink(idxS) = false;
            end
        end
    end
    exchCytMets = candCyt(activeSink);
else
    exchCytMets = {};
end
end

%% ========================================================================
function [secExtMets, nLPs] = commit_secretable_ext_mets_safeguarded(gfM, M_curr, minBio)
% Safeguarded secretion discovery: find all extracellular [e] metabolites not in M_curr
% that gfM can genuinely net-export (v_extOut >= 1e-5) while sustaining v_bio >= minBio.
nLPs = 0;
if isempty(gfM.S) || isempty(gfM.extOutColsInKeep)
    secExtMets = {};
    return;
end
outCols = gfM.extOutColsInKeep;
outMets = gfM.extOutMets;
keepMask = ~ismember(outMets, M_curr);
outCols = outCols(keepMask);
outMets = outMets(keepMask);
if isempty(outCols)
    secExtMets = {};
    return;
end
% Maximize sum of capped export indicator variables z_j in [0, 1] with v_out(j) - z_j >= 0
% so a single high-flux product cannot mask low-flux secretable cofactors/amino acids!
[m, n] = size(gfM.S);
nC = numel(outCols);
Aeq = [gfM.S, sparse(m, nC)];
Aineq = [sparse(1:nC, outCols, 1, nC, n), -speye(nC)];
lp.A = [Aeq; Aineq];
lp.b = zeros(m + nC, 1);
lp.lb = [gfM.lb; zeros(nC, 1)];
lp.lb(logical(gfM.c)) = minBio;
lp.ub = [gfM.ub; ones(nC, 1)];
lp.c = [zeros(n, 1); ones(nC, 1)];
lp.osense = -1;
lp.csense = [repmat('E', m, 1); repmat('G', nC, 1)];
sol = solveCobraLP(lp, 'feasTol', 1e-8, 'optTol', 1e-8);
nLPs = 1;
if sol.stat == 1 && ~isempty(sol.full)
    z = sol.full(n + 1 : end);
    secExtMets = outMets(z >= 1e-5);
else
    secExtMets = {};
end
end

%% ========================================================================
function [S_irr, lb_irr, ub_irr, mapIdx, tr_irr, perm_irr, seq_irr, cw_irr] = split_db_irrev(db)
S = db.S;
lb = db.lb;
ub = db.ub;
n = numel(lb);
% Forward active where ub > 0
fIdx = find(ub > 0);
% Backward active where lb < 0
bIdx = find(lb < 0);
S_irr = [S(:, fIdx), -S(:, bIdx)];
lb_irr = [max(0, lb(fIdx)); max(0, -ub(bIdx))];
ub_irr = [ub(fIdx); -lb(bIdx)];
mapIdx = [fIdx(:); bIdx(:)];
tr_irr = [db.transport(fIdx); db.transport(bIdx)];
perm_irr = [db.rxnPermeability(fIdx); db.rxnPermeability(bIdx)];
seq_irr = [db.hasSeq(fIdx); db.hasSeq(bIdx)];
cw_irr = [db.contWeight(fIdx); db.contWeight(bIdx)];
end

function [S_irr, lb_irr, ub_irr, rxns_irr, c_irr, revCandCols] = split_model_irrev(m)
S = m.S;
lb = m.lb;
ub = m.ub;
rxns = m.rxns;
c = m.c;
% Flip backward-only reactions first (COMMIT condFastGapFilling lines 76-82)
backOnly = (lb < 0) & (ub == 0);
S(:, backOnly) = -S(:, backOnly);
ub(backOnly) = -lb(backOnly);
lb(backOnly) = 0;

revMask = (lb < 0) & (ub > 0);
% Exact COMMIT condFastGapFilling.m line 99: union(find(model.lb==0), find(model.ub==0)),
% which naturally excludes forced maintenance reactions like ATPM (lb = 0.1 > 0, ub = 1000 > 0)!
irrevOrigIdx = find(((lb == 0) | (ub == 0)) & (c == 0) & ~ismember(rxns, {'ATPM', 'R_ATPM', 'DM_atp_c_', 'DM_atp(c)'}));

revIdx = find(revMask);
S_irr = [S, -S(:, revIdx)];
lb_irr = [max(0, lb); zeros(numel(revIdx), 1)];
ub_irr = [max(0, ub); -lb(revIdx)];
rxns_irr = [rxns; strcat(rxns(revIdx), '_b')];
c_irr = [c; zeros(numel(revIdx), 1)];
revCandCols = irrevOrigIdx;
end

function merged = build_clean_merged_model(prepM, db, addedOrigDBRxns, revUsedRxns)
% Build clean reversible model in original namespace by adding addedOrigDBRxns from db to prepM
% and opening reverse direction on any draft reactions reversed by Actual COMMIT (revUsedRxns)
m = struct();
m.S = prepM.S;
m.rxns = prepM.origRxns;
m.mets = prepM.origMets;
m.lb = prepM.lb;
m.ub = prepM.ub;
m.c  = prepM.c;
m.b  = zeros(numel(m.mets), 1);
if ~isempty(revUsedRxns)
    [~, idxRev] = ismember(revUsedRxns, m.rxns);
    idxRev = idxRev(idxRev > 0);
    for k = 1:numel(idxRev)
        r = idxRev(k);
        if m.lb(r) == 0 && m.ub(r) > 0
            m.lb(r) = -1000;
        elseif m.ub(r) == 0 && m.lb(r) < 0
            m.ub(r) = 1000;
        end
    end
end
if isempty(addedOrigDBRxns)
    merged = m;
    return;
end
[~, idxAdd] = ismember(addedOrigDBRxns, db.origRxns);
idxAdd = idxAdd(idxAdd > 0);
for k = 1:numel(idxAdd)
    rIdx = idxAdd(k);
    rName = db.origRxns{rIdx};
    if ismember(rName, m.rxns)
        continue;
    end
    mRows = find(db.S(:, rIdx) ~= 0);
    mList = db.origMets(mRows);
    sCoeff = full(db.S(mRows, rIdx));
    m = addReaction(m, rName, 'metaboliteList', mList, 'stoichCoeffList', sCoeff, ...
        'lowerBound', db.lb(rIdx), 'upperBound', db.ub(rIdx), 'printLevel', 0);
end
merged = m;
end

function mOut = add_commit_diffusion_exports(mIn, exchCytMets)
% Adds COMMIT's addExportReactions.m diffusion channels (met[c] -> met[e], [0, 1000])
% named 'diff_export_<base>' so coupled mass-balance WITH passive diffusion can also be evaluated cleanly.
mOut = mIn;
if isempty(exchCytMets) || isempty(mOut.mets), return; end
useParen = any(endsWith(mOut.mets, '(c)') | endsWith(mOut.mets, '(e)'));
for k = 1:numel(exchCytMets)
    base = regexprep(exchCytMets{k}, '\[c\]$', '');
    if useParen
        mc = [base, '(c)']; me = [base, '(e)'];
    else
        mc = [base, '[c]']; me = [base, '[e]'];
    end
    rName = ['diff_export_', base];
    if ismember(rName, mOut.rxns), continue; end
    mOut = addReaction(mOut, rName, 'metaboliteList', {mc, me}, 'stoichCoeffList', [-1, 1], ...
        'lowerBound', 0, 'upperBound', 1000, 'printLevel', 0);
end
end

function optIdx = select_best_commit_perm(gfMat, depVec, excMat, bioMat, epsFeas)
nFeas = sum(bioMat >= epsFeas, 2);
g = sum(gfMat, 2);
b = sum(bioMat, 2);
e = sum(excMat, 2);
idx = find(nFeas == max(nFeas));
if numel(idx) > 1
    idx = idx(g(idx) == min(g(idx)));
end
if numel(idx) > 1
    idx = idx(depVec(idx) == max(depVec(idx)));
end
if numel(idx) > 1
    idx = idx(e(idx) == max(e(idx)));
end
if numel(idx) > 1
    idx = idx(b(idx) == max(b(idx)));
end
optIdx = idx(1);
end

function rxns_ne = normalize_nonex_local(rxns, bio_id)
rxns_ne = rxns(~startsWith(rxns, 'EX_') & ~startsWith(rxns, 'sink_') & ~startsWith(rxns, 'export_') & ~startsWith(rxns, 'diff_export_'));
rxns_ne(strcmp(rxns_ne, 'bio')) = {bio_id};
rxns_ne = unique(rxns_ne);
end

function mb = read_peak_rss_mb()
mb = NaN;
if isfile('/proc/self/status')
    txt = fileread('/proc/self/status');
    tok = regexp(txt, 'VmHWM:\s*(\d+)\s*kB', 'tokens', 'once');
    if ~isempty(tok)
        mb = str2double(tok{1}) / 1024.0;
    end
end
end
