function run_v2_agora_main(subMode)
% From-scratch 93-species AGORA2 ConsComIncomModel 30%-deletion SPECTRA benchmark
% using latest SPECTRA repo (commit 160a0f8):
%   subMode in {'SINGLE_ALL', 'COMM_FC_LP', 'COMM_FC_MILP', 'COMM_BIO_LP', 'COMM_BIO_MILP'}
% MILP time limits: 180s/species for Single, 10,800s (3 hours) for Community.

addpath('/scratch/pavan/q_4_3/scripts');
addpath('/scratch/pavan/q_4_3/scripts_v2');
q43_init_cobra_gurobi();
addpath(genpath('/scratch/pavan/q_4_3/spectra_latest/src'));
fprintf('Using spectraME: %s\n', which('spectraME'));

outDir = '/scratch/pavan/q_4_3/results_v2/pkg2_agora';
if ~exist(outDir, 'dir'), mkdir(outDir); end

rdDir    = '/scratch/pavan/spectra/hCOM_community/RandomDeletion_AGORA';
saacFile = '/scratch/pavan/spectra/hCOM_community/SAACmedia.xlsx';
uFile    = '/scratch/pavan/spectra/gapFilledAGORA_DB/ConsUmodel.mat';

Udata = load(uFile, 'ConsUmodel');
ConsUmodel = Udata.ConsUmodel;
mediaSAAC = load_agora_saac_media(ConsUmodel, saacFile);

files = dir(fullfile(rdDir, 'ConsComModel', '*.mat'));
names = sort({files.name}');
nSp   = numel(names);
abbr  = erase(names, '.mat');

rawAGORA        = cell(nSp, 1);
gtComm          = cell(nSp, 1);
incomp30        = cell(nSp, 1);
incomp30WithBio = cell(nSp, 1);
rawBioNames     = cell(nSp, 1);
for i = 1:nSp
    S = load(fullfile(rdDir, 'hcomAGORA_models', names{i}), 'model');  rawAGORA{i} = S.model;
    S = load(fullfile(rdDir, 'ConsComModel', names{i}), 'model');      gtComm{i}   = S.model;
    S = load(fullfile(rdDir, 'ConsComIncomModel', names{i}), 'model'); incomp30{i} = S.model;
    bIdx = find(rawAGORA{i}.c ~= 0, 1);
    rawBioNames{i} = rawAGORA{i}.rxns{bIdx};
    incomp30WithBio{i} = attach_curated_biomass(incomp30{i}, rawAGORA{i});
end

tol = 1e-5;

if strcmpi(subMode, 'SINGLE_ALL')
    % Discover zero-leakage Draft-Secreted Pool from coupled 30%-deleted ConsComIncomModel on SAAC
    incompSAAC = call_spectra_retry(@() q43_eval_coupled_saac(incomp30WithBio, abbr, mediaSAAC, 0.1, false));
    ComIncomp = incompSAAC.Com;
    ComIncomp.lb(incompSAAC.bioCols) = 0;
    exColsInCom = find(startsWith(ComIncomp.rxns, 'EX_'));
    maxSecFlux = zeros(numel(exColsInCom), 1);
    lpBase = struct('A', ComIncomp.S, 'b', zeros(size(ComIncomp.S, 1), 1), ...
        'lb', ComIncomp.lb, 'ub', ComIncomp.ub, 'osense', -1, 'csense', repmat('E', size(ComIncomp.S, 1), 1));
    for j = 1:numel(exColsInCom)
        cVec = zeros(numel(ComIncomp.rxns), 1); cVec(exColsInCom(j)) = 1; lpBase.c = cVec;
        sol = call_spectra_retry(@() solveCobraLP(lpBase, 'feasTol', 1e-8, 'optTol', 1e-8));
        if sol.stat == 1 && ~isempty(sol.full), maxSecFlux(j) = sol.full(exColsInCom(j)); end
    end
    secretedExRxns = ComIncomp.rxns(exColsInCom(maxSecFlux > 1e-6));
    secretedExRxns = secretedExRxns(~contains(lower(secretedExRxns), 'biomass'));
    newlySecretedExRxns = setdiff(secretedExRxns, mediaSAAC.exc_rxns(mediaSAAC.lb < 0), 'stable');
    writetable(table(newlySecretedExRxns(:), 'VariableNames', {'NovelDraftSecretedEX'}), ...
        fullfile(outDir, 'draft_secreted_pool_rxns.csv'));

    mediaDraftPool = mediaSAAC;
    for j = 1:numel(newlySecretedExRxns)
        r = newlySecretedExRxns{j};
        rAlt1 = regexprep(r, '\[e\]$', '(e)'); rAlt2 = regexprep(r, '\(e\)$', '[e]');
        idxM = find(ismember(mediaDraftPool.exc_rxns, {r, rAlt1, rAlt2}), 1);
        if ~isempty(idxM) && mediaDraftPool.lb(idxM) == 0
            mediaDraftPool.lb(idxM) = -10;
        end
    end
    mediaOpen = mediaSAAC; mediaOpen.lb(:) = -1000; mediaOpen.ub(:) = 100000;

    q43_start_parpool(8);
    milpCap = 180;

    specs = {
        'Single_SAAC_FullCore_LP',        mediaSAAC,      'fullCore', 'minNetLP';
        'Single_SAAC_FullCore_MILP',      mediaSAAC,      'fullCore', 'minNetMILP';
        'Single_DraftPool_FullCore_LP',   mediaDraftPool, 'fullCore', 'minNetLP';
        'Single_DraftPool_FullCore_MILP', mediaDraftPool, 'fullCore', 'minNetMILP';
        'Single_Open_FullCore_LP',        mediaOpen,      'fullCore', 'minNetLP';
        'Single_Open_FullCore_MILP',      mediaOpen,      'fullCore', 'minNetMILP';
        'Single_SAAC_BioOnly_LP',         mediaSAAC,      'bioOnly',  'minNetLP';
        'Single_SAAC_BioOnly_MILP',       mediaSAAC,      'bioOnly',  'minNetMILP'
    };

    condList = cell(size(specs, 1), 3);
    for s = 1:size(specs, 1)
        cName = specs{s, 1}; medUse = specs{s, 2}; cMode = specs{s, 3}; pType = specs{s, 4};
        fprintf('=== Running %s (cap=%ds) ===\n', cName, milpCap);
        [gfSet, tVec] = run_single_agora_batch_v2(incomp30, rawAGORA, ConsUmodel, medUse, cMode, pType, tol, milpCap);
        condList(s, :) = {cName, gfSet, sum(tVec)};
    end
    save_agora_main_tables(outDir, 'SINGLE_ALL', condList, gtComm, incomp30, rawAGORA, rawBioNames, abbr, mediaSAAC, tol);
    fprintf('=== Completed SINGLE_ALL cleanly! ===\n');

else
    isFC   = contains(upper(subMode), '_FC_');
    isMILP = endsWith(upper(subMode), '_MILP');

    tBuild = tic;
    if isFC
        [ComCons, wVec, coreIDs, Uclean] = build_coupled_agora_fc_sym(incomp30, abbr, ConsUmodel, mediaSAAC, tol);
    else
        [ComCons, wVec, coreIDs, Uclean] = build_coupled_agora_bioonly(incomp30, rawAGORA, abbr, ConsUmodel, mediaSAAC, tol);
    end
    tCC = toc(tBuild);
    fprintf('[%s] Built ComCons (%d rxns, %d core) in %.1fs\n', subMode, numel(ComCons.rxns), numel(coreIDs), tCC);

    isCoreMask = false(numel(ComCons.rxns), 1);
    isCoreMask(coreIDs) = true;
    candRxns = ComCons.rxns((wVec ~= 0) & ~isCoreMask);

    if isMILP
        changeCobraSolverParams('MILP', 'printLevel', 1);
        t0 = tic;
        MiCom = call_spectra_retry(@() spectraME(ComCons, coreIDs, tol, 'stoichiometry', ...
            wVec, 1, [], 'minNetMILP', 10800, false, {}, 42, candRxns, 5e-6, 1e-8));
        tSolve = toc(t0);
    else
        t0 = tic;
        MiCom = call_spectra_retry(@() spectraME(ComCons, coreIDs, tol, 'stoichiometry', ...
            wVec, 1, [], 'minNetLP', 10800, false, {}, 42));
        tSolve = toc(t0);
    end
    totTime = tCC + tSolve;

    gfComm = decompose_agora_comm(MiCom, incomp30, rawBioNames, abbr, Uclean, ConsUmodel, isFC);

    if isFC && ~isMILP,     cName = 'Community_SAAC_FullCore_LP';
    elseif isFC && isMILP,  cName = 'Community_SAAC_FullCore_MILP';
    elseif ~isFC && ~isMILP, cName = 'Community_SAAC_BioOnly_LP';
    else,                   cName = 'Community_SAAC_BioOnly_MILP';
    end

    save_agora_main_tables(outDir, upper(subMode), {cName, gfComm, totTime}, ...
        gtComm, incomp30, rawAGORA, rawBioNames, abbr, mediaSAAC, tol);
    fprintf('=== Completed %s cleanly! ===\n', subMode);
end
end

function save_agora_main_tables(outDir, tag, condList, gtComm, incomp30, rawAGORA, rawBioNames, abbr, mediaSAAC, tol)
nSp = numel(abbr);
sumRows = {}; spRows = {};
for c = 1:size(condList, 1)
    cName = condList{c, 1}; mSet = condList{c, 2}; wTime = condList{c, 3};
    recAll   = eval_recovery_set(gtComm, incomp30, mSet, rawBioNames, false);
    recNonEx = eval_recovery_set(gtComm, incomp30, mSet, rawBioNames, true);

    mSetBio = cell(nSp, 1);
    for s = 1:nSp, mSetBio{s} = attach_curated_biomass(mSet{s}, rawAGORA{s}); end
    saacFeas = call_spectra_retry(@() q43_eval_coupled_saac(mSetBio, abbr, mediaSAAC, 0.1, false));
    ComForCC = saacFeas.Com;
    ComForCC.lb(saacFeas.bioCols) = 0;
    unblkPct = eval_draft_unblocked_pct(ComForCC, incomp30, abbr, tol);

    fprintf('%-32s | Med F1(All)=%.3f, F1(NE)=%.3f | Pre=%.3f | Rec=%.3f | Jac=%.3f | AddedNE=%d | Unblk=%.1f%% | CoupledSAAC=%d/%d | t=%.1fs\n', ...
        cName, median(recAll.f1), median(recNonEx.f1), median(recAll.pre), median(recAll.rec), median(recAll.jac), ...
        sum(recNonEx.addedCount), median(unblkPct), saacFeas.nSimGrow01, nSp, wTime);

    sumRows(end+1, :) = {cName, ...
        median(recAll.f1), iqr(recAll.f1), median(recAll.pre), iqr(recAll.pre), ...
        median(recAll.rec), iqr(recAll.rec), median(recAll.jac), iqr(recAll.jac), ...
        median(recNonEx.f1), iqr(recNonEx.f1), median(recNonEx.pre), median(recNonEx.rec), median(recNonEx.jac), ...
        sum(recNonEx.addedCount), median(unblkPct), mean(unblkPct), ...
        saacFeas.nSimGrow01, saacFeas.nSimGrow1e3, saacFeas.nMonoGrow01, wTime}; %#ok<AGROW>

    for s = 1:nSp
        spRows(end+1, :) = {cName, abbr{s}, ...
            recAll.f1(s), recAll.pre(s), recAll.rec(s), recAll.jac(s), ...
            recNonEx.f1(s), recNonEx.pre(s), recNonEx.rec(s), recNonEx.jac(s), ...
            recNonEx.addedCount(s), unblkPct(s)}; %#ok<AGROW>
    end
end

sumTbl = cell2table(sumRows, 'VariableNames', ...
    {'Condition', 'Med_F1', 'IQR_F1', 'Med_Pre', 'IQR_Pre', 'Med_Rec', 'IQR_Rec', 'Med_Jac', 'IQR_Jac', ...
     'Med_F1_NonEX', 'IQR_F1_NonEX', 'Med_Pre_NonEX', 'Med_Rec_NonEX', 'Med_Jac_NonEX', ...
     'TotalAddedNonEX', 'Med_DraftUnblockedPct', 'Mean_DraftUnblockedPct', ...
     'CoupledSAAC_Grow01', 'CoupledSAAC_Grow1e3', 'MonoSAAC_Grow01', 'WallTimeSec'});
writetable(sumTbl, fullfile(outDir, ['agora_main_summary_', tag, '.csv']));

spTbl = cell2table(spRows, 'VariableNames', ...
    {'Condition', 'Strain', 'F1', 'Precision', 'Recall', 'Jaccard', ...
     'F1_NonEX', 'Pre_NonEX', 'Rec_NonEX', 'Jac_NonEX', 'AddedNonEX', 'DraftUnblockedPct'});
writetable(spTbl, fullfile(outDir, ['agora_main_per_species_', tag, '.csv']));
end

function [gfSet, times] = run_single_agora_batch_v2(incompSet, rawSet, ConsUmodel, media, modeType, probType, tol, milpCap)
nSp = numel(incompSet); gfSet = cell(nSp, 1); times = zeros(nSp, 1);
Ubase = ConsUmodel;
exIdx = find(startsWith(Ubase.rxns, 'EX_'));
[ia, ib] = ismember(Ubase.rxns(exIdx), media.exc_rxns);
Ubase.lb(exIdx(ia)) = media.lb(ib(ia));
Ubase.ub(exIdx(ia)) = media.ub(ib(ia));

parfor i = 1:nSp
    t0 = tic;
    q43_init_cobra_gurobi();
    draft = incompSet{i};
    Utemp = Ubase;
    bioName = '';
    if strcmp(modeType, 'bioOnly')
        rawM = rawSet{i};
        bIdx = find(rawM.c ~= 0, 1); bioName = rawM.rxns{bIdx};
        mRows = find(rawM.S(:, bIdx) ~= 0); mList = rawM.mets(mRows);
        if endsWith(Utemp.mets{1}, '(c)') || endsWith(Utemp.mets{1}, '(e)')
            mList = regexprep(mList, '\[([^\]]+)\]$', '($1)');
        else
            mList = regexprep(mList, '\(([^\)]+)\)$', '[$1]');
        end
        Utemp = addReaction(Utemp, bioName, 'metaboliteList', mList, ...
            'stoichCoeffList', full(rawM.S(mRows, bIdx)), 'lowerBound', 0.1, 'upperBound', 1000, 'printLevel', 0);
        bCol = find(strcmp(Utemp.rxns, bioName), 1);
        prodR = find(Utemp.S(:, bCol) > 0);
        for k = 1:numel(prodR)
            mt = Utemp.mets{prodR(k)};
            if contains(lower(mt), 'biomass')
                Utemp = addReaction(Utemp, 'sink_biomass_tmp', 'metaboliteList', {mt}, ...
                    'stoichCoeffList', -1, 'lowerBound', 0, 'upperBound', 100000, 'printLevel', 0);
            end
        end
        Utemp.c(:) = 0; Utemp.c(bCol) = 1;
    end

    consIDs = call_spectra_retry(@() spectraCC(Utemp, tol, 'stoichiometry', 42 + i));
    Ucons = removeRxns(Utemp, Utemp.rxns(setdiff(1:numel(Utemp.rxns), consIDs)));

    if strcmp(modeType, 'fullCore')
        coreIDs = find(ismember(Ucons.rxns, draft.rxns));
        weights = ones(numel(Ucons.rxns), 1); weights(coreIDs) = 0;
    else
        coreIDs = find(strcmp(Ucons.rxns, bioName));
        weights = ones(numel(Ucons.rxns), 1);
        weights(ismember(Ucons.rxns, draft.rxns) | ismember(Ucons.rxns, {bioName, 'sink_biomass_tmp'})) = 0;
    end

    isCoreMask = false(numel(Ucons.rxns), 1); isCoreMask(coreIDs) = true;
    if strcmp(probType, 'minNetMILP')
        candRxns = Ucons.rxns((weights ~= 0) & ~isCoreMask);
        extracted = call_spectra_retry(@() spectraME(Ucons, coreIDs, tol, 'stoichiometry', ...
            weights, 1, [], 'minNetMILP', milpCap, false, {}, 42 + i, candRxns, 5e-6));
    else
        extracted = call_spectra_retry(@() spectraME(Ucons, coreIDs, tol, 'stoichiometry', ...
            weights, 1, [], 'minNetLP', milpCap, false, {}, 42 + i));
    end

    addedDB = setdiff(extracted.rxns, [draft.rxns; {bioName; 'sink_biomass_tmp'}], 'stable');
    [~, locAdd] = ismember(addedDB, Utemp.rxns); locAdd = locAdd(locAdd > 0);
    gfSet{i} = merge_draft_and_db_fast(draft, Utemp, locAdd);
    times(i) = toc(t0);
end
end

function [ComCons, weightVec, coreIDs, Uclean] = build_coupled_agora_fc_sym(draftSet, abbr, ConsUmodel, media, tol)
nSp = numel(draftSet);
Uclean = removeRxns(ConsUmodel, ConsUmodel.rxns(startsWith(ConsUmodel.rxns, 'EX_')));
extMask1 = endsWith(Uclean.mets, '(e)') | endsWith(Uclean.mets, '[e]') | contains(lower(Uclean.mets), 'biomass');
extMets1 = Uclean.mets(extMask1); nExt1 = numel(extMets1);
S_ex1 = sparse(find(extMask1), 1:nExt1, -1, numel(Uclean.mets), nExt1);
exNames1 = cell(nExt1, 1); exLB1 = zeros(nExt1, 1); exUB1 = 100000 * ones(nExt1, 1);
for j = 1:nExt1
    em = extMets1{j};
    c1 = ['EX_', em]; c2 = ['EX_', regexprep(em, '\[e\]$', '(e)')]; c3 = ['EX_', regexprep(em, '\(e\)$', '[e]')];
    exNames1{j} = c2;
    idxM = find(ismember(media.exc_rxns, {c1, c2, c3}), 1);
    if ~isempty(idxM)
        exNames1{j} = media.exc_rxns{idxM}; exLB1(j) = media.lb(idxM); exUB1(j) = media.ub(idxM);
    end
end
M1 = struct('S', [sparse(Uclean.S), S_ex1], 'mets', {Uclean.mets}, 'rxns', {[Uclean.rxns; exNames1]}, ...
    'lb', [Uclean.lb(:); exLB1], 'ub', [Uclean.ub(:); exUB1], 'b', zeros(numel(Uclean.mets), 1), 'c', zeros(numel(Uclean.rxns)+nExt1, 1));
cons1 = call_spectra_retry(@() spectraCC(M1, tol, 'stoichiometry', 42));
nU = numel(Uclean.rxns); keepU = cons1(cons1 <= nU); keepEx = cons1(cons1 > nU) - nU;
Usub = removeRxns(Uclean, Uclean.rxns(setdiff(1:nU, keepU)));

S_blocks = cell(nSp, 1); lb_all = []; ub_all = []; rxns_all = {}; mets_all = {}; coreMask = []; wAll = [];
for i = 1:nSp
    d = draftSet{i}; inDraft = ismember(Usub.rxns, d.rxns);
    cHere = inDraft; wHere = ones(numel(Usub.rxns), 1); wHere(inDraft) = 0;
    prefRxns = strcat(abbr{i}, '__', Usub.rxns); prefMets = Usub.mets;
    for j = 1:numel(prefMets)
        mt = prefMets{j};
        if ~(endsWith(mt, '(e)') || endsWith(mt, '[e]') || contains(lower(mt), 'biomass'))
            prefMets{j} = [abbr{i}, '__', mt];
        end
    end
    S_blocks{i} = sparse(Usub.S); lb_all = [lb_all; Usub.lb(:)]; ub_all = [ub_all; Usub.ub(:)]; %#ok<AGROW>
    rxns_all = [rxns_all; prefRxns(:)]; mets_all = [mets_all; prefMets(:)]; %#ok<AGROW>
    coreMask = [coreMask; cHere(:)]; wAll = [wAll; wHere(:)]; %#ok<AGROW>
end
S_cat = blkdiag(S_blocks{:}); [uMets, ~, ic] = unique(mets_all, 'stable');
[rI, cI, vV] = find(S_cat); S_comm = sparse(ic(rI), cI, vV, numel(uMets), size(S_cat, 2));
keptExtMets = extMets1(keepEx); [~, locEm] = ismember(keptExtMets, uMets); validK = find(locEm > 0);
nKeptEx = numel(validK); S_ex = sparse(locEm(validK), 1:nKeptEx, -1, numel(uMets), nKeptEx);
ComCons = struct('S', [S_comm, S_ex], 'mets', {uMets}, 'rxns', {[rxns_all; exNames1(keepEx(validK))]}, ...
    'lb', [lb_all; exLB1(keepEx(validK))], 'ub', [ub_all; exUB1(keepEx(validK))], ...
    'b', zeros(numel(uMets), 1), 'c', zeros(numel(rxns_all)+nKeptEx, 1));
coreIDs = find([coreMask; false(nKeptEx, 1)]); weightVec = [wAll; ones(nKeptEx, 1)];
end

function [ComCons, weightVec, coreIDs, Uclean] = build_coupled_agora_bioonly(draftSet, rawSet, abbr, ConsUmodel, media, tol)
nSp = numel(draftSet);
Uclean = removeRxns(ConsUmodel, ConsUmodel.rxns(startsWith(ConsUmodel.rxns, 'EX_')));
S_blocks = cell(nSp, 1); lb_all = []; ub_all = []; rxns_all = {}; mets_all = {}; coreMask = []; wAll = [];
for i = 1:nSp
    d = draftSet{i}; Ui = Uclean;
    rawM = rawSet{i}; bIdx = find(rawM.c ~= 0, 1); bioName = rawM.rxns{bIdx};
    mRows = find(rawM.S(:, bIdx) ~= 0); mList = rawM.mets(mRows);
    if endsWith(Ui.mets{1}, '(c)') || endsWith(Ui.mets{1}, '(e)')
        mList = regexprep(mList, '\[([^\]]+)\]$', '($1)');
    else
        mList = regexprep(mList, '\(([^\)]+)\)$', '[$1]');
    end
    if ~ismember(bioName, Ui.rxns)
        Ui = addReaction(Ui, bioName, 'metaboliteList', mList, ...
            'stoichCoeffList', full(rawM.S(mRows, bIdx)), 'lowerBound', 0.1, 'upperBound', 1000, 'printLevel', 0);
    else
        bLoc = find(strcmp(Ui.rxns, bioName), 1); Ui.lb(bLoc) = 0.1; Ui.ub(bLoc) = 1000;
    end
    isBio = strcmp(Ui.rxns, bioName); inDraft = ismember(Ui.rxns, d.rxns);
    cHere = isBio; wHere = ones(numel(Ui.rxns), 1); wHere(inDraft | isBio) = 0;

    prefRxns = strcat(abbr{i}, '__', Ui.rxns); prefMets = Ui.mets;
    for j = 1:numel(prefMets)
        mt = prefMets{j};
        if ~(endsWith(mt, '(e)') || endsWith(mt, '[e]') || contains(lower(mt), 'biomass'))
            prefMets{j} = [abbr{i}, '__', mt];
        end
    end
    S_blocks{i} = sparse(Ui.S); lb_all = [lb_all; Ui.lb(:)]; ub_all = [ub_all; Ui.ub(:)]; %#ok<AGROW>
    rxns_all = [rxns_all; prefRxns(:)]; mets_all = [mets_all; prefMets(:)]; %#ok<AGROW>
    coreMask = [coreMask; cHere(:)]; wAll = [wAll; wHere(:)]; %#ok<AGROW>
end
S_cat = blkdiag(S_blocks{:}); [uMets, ~, ic] = unique(mets_all, 'stable');
[rI, cI, vV] = find(S_cat); S_comm = sparse(ic(rI), cI, vV, numel(uMets), size(S_cat, 2));
extMask = endsWith(uMets, '(e)') | endsWith(uMets, '[e]') | contains(lower(uMets), 'biomass');
extMets = uMets(extMask); nExt = numel(extMets);
S_ex = sparse(find(extMask), 1:nExt, -1, numel(uMets), nExt);
exNames = cell(nExt, 1); exLB = zeros(nExt, 1); exUB = 100000 * ones(nExt, 1);
for j = 1:nExt
    em = extMets{j};
    c1 = ['EX_', em]; c2 = ['EX_', regexprep(em, '\[e\]$', '(e)')]; c3 = ['EX_', regexprep(em, '\(e\)$', '[e]')];
    exNames{j} = c2;
    idxM = find(ismember(media.exc_rxns, {c1, c2, c3}), 1);
    if ~isempty(idxM)
        exNames{j} = media.exc_rxns{idxM}; exLB(j) = media.lb(idxM); exUB(j) = media.ub(idxM);
    end
end
Com = struct('S', [S_comm, S_ex], 'mets', {uMets}, 'rxns', {[rxns_all; exNames]}, ...
    'lb', [lb_all; exLB], 'ub', [ub_all; exUB], 'b', zeros(numel(uMets), 1), 'c', zeros(numel(rxns_all)+nExt, 1));
coreMask = logical([coreMask; false(nExt, 1)]); wAll = [wAll; ones(nExt, 1)];
consIDs = call_spectra_retry(@() spectraCC(Com, tol, 'stoichiometry', 42));
ComCons = removeRxns(Com, Com.rxns(setdiff(1:numel(Com.rxns), consIDs)));
[~, ib] = ismember(ComCons.rxns, Com.rxns); weightVec = wAll(ib); coreIDs = find(coreMask(ib));
end

function gfSet = decompose_agora_comm(MiCom, draftSet, rawBioNames, abbr, Uclean, ConsUmodel, restoreEX)
nSp = numel(draftSet); gfSet = cell(nSp, 1); keptRxns = MiCom.rxns;
exColsU = find(startsWith(ConsUmodel.rxns, 'EX_'));
exMetOfU = cell(numel(exColsU), 1);
for j = 1:numel(exColsU)
    mR = find(ConsUmodel.S(:, exColsU(j)) ~= 0, 1);
    if ~isempty(mR), exMetOfU{j} = ConsUmodel.mets{mR}; else, exMetOfU{j} = ''; end
end

for i = 1:nSp
    prefix = [abbr{i}, '__'];
    ownRxns = extractAfter(keptRxns(startsWith(keptRxns, prefix)), strlength(prefix));
    d = draftSet{i};
    addedDB = setdiff(ownRxns, [d.rxns; rawBioNames(i)], 'stable');
    [~, locAdd] = ismember(addedDB, Uclean.rxns); locAdd = locAdd(locAdd > 0);
    merged = merge_draft_and_db_fast(d, Uclean, locAdd);

    if restoreEX
        % Matching getIndividualModels.m: add individual EX_ from ConsUmodel for extracellular
        % metabolites participating in this organism's extracted active subnetwork ownRxns!
        [~, locOwn] = ismember(ownRxns, Uclean.rxns); locOwn = locOwn(locOwn > 0);
        if ~isempty(locOwn)
            usedRows = find(any(Uclean.S(:, locOwn) ~= 0, 2));
            ownMets  = Uclean.mets(usedRows);
            extOwn   = ownMets(endsWith(ownMets, '(e)') | endsWith(ownMets, '[e]'));
            exHit    = exColsU(ismember(exMetOfU, extOwn));
            newExCols = exHit(~ismember(ConsUmodel.rxns(exHit), merged.rxns));
            if ~isempty(newExCols)
                merged = merge_draft_and_db_fast(merged, ConsUmodel, newExCols);
            end
        end
    end
    gfSet{i} = merged;
end
end

function merged = merge_draft_and_db_fast(d, Usrc, locAdd)
if isempty(locAdd), merged = d; return; end
S_add = Usrc.S(:, locAdd); usedRows = find(any(S_add ~= 0, 2)); addMets = Usrc.mets(usedRows);
[uMets, ~, ic] = unique([d.mets(:); addMets(:)], 'stable'); nD = numel(d.mets);
[rD, cD, vD] = find(d.S); [rA, cA, vA] = find(S_add(usedRows, :));
icD = ic(1:nD); icA = ic(nD+1:end);
merged = struct('mets', {uMets}, 'rxns', {[d.rxns(:); Usrc.rxns(locAdd(:))]}, ...
    'S', sparse([icD(rD); icA(rA)], [cD; size(d.S, 2) + cA], [vD; vA], numel(uMets), numel(d.rxns)+numel(locAdd)), ...
    'lb', [d.lb(:); Usrc.lb(locAdd(:))], 'ub', [d.ub(:); Usrc.ub(locAdd(:))], ...
    'b', zeros(numel(uMets), 1), 'c', zeros(numel(d.rxns)+numel(locAdd), 1));
end

function mOut = attach_curated_biomass(mIn, rawM)
mOut = mIn; bIdx = find(rawM.c ~= 0, 1); bName = rawM.rxns{bIdx};
if ~ismember(bName, mOut.rxns)
    mRows = find(rawM.S(:, bIdx) ~= 0); mList = rawM.mets(mRows); sCoeff = full(rawM.S(mRows, bIdx));
    if ~isempty(mOut.mets) && (endsWith(mOut.mets{1}, '(c)') || endsWith(mOut.mets{1}, '(e)'))
        mList = regexprep(mList, '\[([^\]]+)\]$', '($1)');
    else
        mList = regexprep(mList, '\(([^\)]+)\)$', '[$1]');
    end
    mOut = addReaction(mOut, bName, 'metaboliteList', mList, 'stoichCoeffList', sCoeff, ...
        'lowerBound', 0, 'upperBound', 1000, 'printLevel', 0);
end
mOut.c = zeros(numel(mOut.rxns), 1); mOut.c(strcmp(mOut.rxns, bName)) = 1;
end

function media = load_agora_saac_media(ConsUmodel, saacFile)
exIdx = find(startsWith(ConsUmodel.rxns, 'EX_'));
media = struct('exc_rxns', {ConsUmodel.rxns(exIdx)}, 'lb', zeros(numel(exIdx), 1), ...
    'ub', 100000 * ones(numel(exIdx), 1), 'exc_mets', {cell(numel(exIdx), 1)});
for j = 1:numel(exIdx)
    mRow = find(ConsUmodel.S(:, exIdx(j)) ~= 0, 1);
    if ~isempty(mRow), media.exc_mets{j} = ConsUmodel.mets{mRow};
    else, media.exc_mets{j} = regexprep(media.exc_rxns{j}, '^EX_', ''); end
end
T = readtable(saacFile, 'Sheet', 'AGORA_bounds');
vNames = T.Properties.VariableNames; rawRxns = T.(vNames{1}); rawBnds = T.(vNames{2});
for i = 1:numel(rawRxns)
    if ismissing(rawRxns(i)), continue; end
    r = strtrim(strrep(char(rawRxns{i}), '''', '')); b = rawBnds(i); if isnan(b), continue; end
    rAlt1 = regexprep(r, '\[e\]$', '(e)'); rAlt2 = regexprep(r, '\(e\)$', '[e]');
    if b * 100 < 10, val = -10; else, val = -b * 100; end
    media.lb(ismember(media.exc_rxns, {r, rAlt1, rAlt2})) = val;
end
end

function rec = eval_recovery_set(gtSet, incompSet, gfSet, rawBioNames, excludeEX)
n = numel(gtSet);
tp = zeros(n,1); fp = zeros(n,1); fn = zeros(n,1);
pre = zeros(n,1); rc = zeros(n,1); f1 = zeros(n,1); jac = zeros(n,1); addedCount = zeros(n,1);
for i = 1:n
    gtR = gtSet{i}.rxns; inR = incompSet{i}.rxns; gfR = gfSet{i}.rxns;
    gfR = gfR(~startsWith(gfR, 'sink_') & ~startsWith(gfR, 'export_') & ~strcmp(gfR, rawBioNames{i}));
    if excludeEX
        gtR = gtR(~startsWith(gtR, 'EX_')); inR = inR(~startsWith(inR, 'EX_')); gfR = gfR(~startsWith(gfR, 'EX_'));
    end
    act = setdiff(gtR, inR); pred = setdiff(gfR, inR); addedCount(i) = numel(pred);
    tp(i) = numel(intersect(act, pred)); fp(i) = numel(setdiff(pred, act)); fn(i) = numel(setdiff(act, pred));
    if tp(i)+fp(i) > 0, pre(i) = tp(i)/(tp(i)+fp(i)); else, pre(i) = 0; end
    if tp(i)+fn(i) > 0, rc(i)  = tp(i)/(tp(i)+fn(i)); else, rc(i)  = 0; end
    if pre(i)+rc(i)> 0, f1(i)  = 2*pre(i)*rc(i)/(pre(i)+rc(i)); else, f1(i) = 0; end
    if tp(i)+fp(i)+fn(i)>0, jac(i) = tp(i)/(tp(i)+fp(i)+fn(i)); else, jac(i) = 1; end
end
rec = struct('tp', tp, 'fp', fp, 'fn', fn, 'pre', pre, 'rec', rc, 'f1', f1, 'jac', jac, 'addedCount', addedCount);
end

function unblkPct = eval_draft_unblocked_pct(ComCoupled, incompSet, abbr, tol)
consIdx = call_spectra_retry(@() spectraCC(ComCoupled, tol, 'stoichiometry', 101));
consRxns = ComCoupled.rxns(consIdx);
nSp = numel(incompSet); unblkPct = zeros(nSp, 1);
for i = 1:nSp
    dr = incompSet{i}.rxns; dr = dr(~startsWith(dr, 'EX_'));
    tagged = strcat(abbr{i}, '__', dr);
    unblkPct(i) = 100.0 * sum(ismember(tagged, consRxns)) / max(1, numel(tagged));
end
end
