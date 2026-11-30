function run_v2_consmodel(subMode)
% From-scratch Unbiased Pre-Community ConsModel 30%-Deletion Benchmark (n = 93)
% using latest SPECTRA repo (commit 160a0f8):
%   subMode in {'SINGLE_ALL', 'COMM_SAAC_LP', 'COMM_SAAC_MILP', 'COMM_OPEN_LP', 'COMM_OPEN_MILP'}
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
mediaSAAC = load_agora_saac_media_local(ConsUmodel, saacFile);
mediaOpen = mediaSAAC; mediaOpen.lb(:) = -1000; mediaOpen.ub(:) = 100000;

files = dir(fullfile(rdDir, 'ConsComModel', '*.mat'));
names = sort({files.name}');
nSp   = numel(names);
abbr  = erase(names, '.mat');

rawAGORA = cell(nSp, 1); consInd = cell(nSp, 1); rawBioNames = cell(nSp, 1);
for i = 1:nSp
    S = load(fullfile(rdDir, 'hcomAGORA_models', names{i}), 'model'); rawAGORA{i} = S.model;
    S = load(fullfile(rdDir, 'ConsModel', names{i}), 'model');        consInd{i}  = S.model;
    rawBioNames{i} = rawAGORA{i}.rxns{find(rawAGORA{i}.c ~= 0, 1)};
end

tol = 1e-5;
rng(2026, 'twister');
consIndIncomp30 = cell(nSp, 1);
for i = 1:nSp
    m = consInd{i};
    nonExNonBio = find(~startsWith(m.rxns, 'EX_') & ~strcmp(m.rxns, rawBioNames{i}));
    nDel = round(0.30 * numel(nonExNonBio));
    delIdx = nonExNonBio(randperm(numel(nonExNonBio), nDel));
    consIndIncomp30{i} = removeRxns(m, m.rxns(delIdx));
end

emptyBios = repmat({''}, nSp, 1);

if strcmpi(subMode, 'SINGLE_ALL')
    q43_start_parpool(8);
    milpCap = 180;
    specs = {
        'ConsModel_Single_SAAC_LP',   mediaSAAC, 'minNetLP';
        'ConsModel_Single_SAAC_MILP', mediaSAAC, 'minNetMILP';
        'ConsModel_Single_Open_LP',   mediaOpen, 'minNetLP';
        'ConsModel_Single_Open_MILP', mediaOpen, 'minNetMILP'
    };
    cmConds = cell(size(specs, 1), 3);
    for s = 1:size(specs, 1)
        cName = specs{s, 1}; medUse = specs{s, 2}; pType = specs{s, 3};
        fprintf('=== Running %s (cap=%ds) ===\n', cName, milpCap);
        [gfSet, tVec] = run_single_cm_batch(consIndIncomp30, ConsUmodel, medUse, pType, tol, milpCap);
        cmConds(s, :) = {cName, gfSet, sum(tVec)};
    end
    save_cond_csv(outDir, 'SINGLE_ALL', cmConds, consInd, consIndIncomp30, emptyBios, abbr);
    fprintf('=== Completed ConsModel SINGLE_ALL cleanly! ===\n');

else
    if strcmpi(subMode, 'COMM_OPEN_MILP')
        run_v2_consmodel_open_2stage('PREP');
        return;
    end
    isSAAC = contains(upper(subMode), '_SAAC_');
    isMILP = endsWith(upper(subMode), '_MILP');
    if isSAAC, mediaUse = mediaSAAC; else, mediaUse = mediaOpen; end

    tBuild = tic;
    [ComCM, wCM, coreCM, Uclean] = build_coupled_agora_univ_sym(consIndIncomp30, abbr, ConsUmodel, mediaUse, tol);
    tCC = toc(tBuild);
    fprintf('[%s] Built ComCM (%d rxns, %d core) in %.2fs\n', subMode, numel(ComCM.rxns), numel(coreCM), tCC);

    isCoreMask = false(numel(ComCM.rxns), 1); isCoreMask(coreCM) = true;
    candCM = ComCM.rxns((wCM ~= 0) & ~isCoreMask);

    if isMILP
        changeCobraSolverParams('MILP', 'printLevel', 1);
        t0 = tic;
        if isSAAC
            MiCom = call_spectra_retry(@() spectraME(ComCM, coreCM, tol, 'stoichiometry', ...
                wCM, 1, [], 'minNetMILP', 10800, false, {}, 42, candCM, 5e-6, 1e-8));
        else
            % For 605k-reaction OpenPool (ub=1e5), keep LP & IntFeasTol at 1e-9 while using
            % Gurobi's native 1e-6 MILP FeasibilityTol ('default') so candPol loads at Presolve.
            changeCobraSolverParams('MILP', 'feasTol', 1e-6);
            changeCobraSolverParams('MILP', 'optTol', 1e-9);
            changeCobraSolverParams('MILP', 'intTol', 1e-9);
            MiCom = call_spectra_retry(@() spectraME(ComCM, coreCM, tol, 'stoichiometry', ...
                wCM, 1, [], 'minNetMILP', 10800, false, {}, 42, candCM, 5e-6, 'default'));
        end
        tSolve = toc(t0);
    else
        t0 = tic;
        MiCom = call_spectra_retry(@() spectraME(ComCM, coreCM, tol, 'stoichiometry', ...
            wCM, 1, [], 'minNetLP', 10800, false, {}, 42));
        tSolve = toc(t0);
    end

    gfSet = decompose_and_merge_fast(MiCom, consIndIncomp30, rawBioNames, abbr, Uclean);
    if isSAAC && ~isMILP,     cName = 'ConsModel_Comm_SAAC_LP';
    elseif isSAAC && isMILP,  cName = 'ConsModel_Comm_SAAC_MILP';
    elseif ~isSAAC && ~isMILP, cName = 'ConsModel_Comm_OpenPool_LP';
    else,                     cName = 'ConsModel_Comm_OpenPool_MILP';
    end

    save_cond_csv(outDir, upper(subMode), {cName, gfSet, tCC + tSolve}, consInd, consIndIncomp30, emptyBios, abbr);
    fprintf('=== Completed %s cleanly! ===\n', subMode);
end
end

function [gfSet, times] = run_single_cm_batch(draftSet, ConsUmodel, media, probType, tol, milpCap)
nSp = numel(draftSet); gfSet = cell(nSp, 1); times = zeros(nSp, 1);
Ubase = ConsUmodel;
exIdx = find(startsWith(Ubase.rxns, 'EX_'));
[ia, ib] = ismember(Ubase.rxns(exIdx), media.exc_rxns);
Ubase.lb(exIdx(ia)) = media.lb(ib(ia));
Ubase.ub(exIdx(ia)) = media.ub(ib(ia));

parfor i = 1:nSp
    t0 = tic;
    q43_init_cobra_gurobi();
    d = draftSet{i};
    consIDs = call_spectra_retry(@() spectraCC(Ubase, tol, 'stoichiometry', 42 + i));
    Ucons = removeRxns(Ubase, Ubase.rxns(setdiff(1:numel(Ubase.rxns), consIDs)));

    coreIDs = find(ismember(Ucons.rxns, d.rxns));
    weights = ones(numel(Ucons.rxns), 1); weights(coreIDs) = 0;
    isCoreMask = false(numel(Ucons.rxns), 1); isCoreMask(coreIDs) = true;

    if strcmp(probType, 'minNetMILP')
        candRxns = Ucons.rxns((weights ~= 0) & ~isCoreMask);
        extracted = call_spectra_retry(@() spectraME(Ucons, coreIDs, tol, 'stoichiometry', ...
            weights, 1, [], 'minNetMILP', milpCap, false, {}, 42 + i, candRxns, 5e-6));
    else
        extracted = call_spectra_retry(@() spectraME(Ucons, coreIDs, tol, 'stoichiometry', ...
            weights, 1, [], 'minNetLP', milpCap, false, {}, 42 + i));
    end

    addedDB = setdiff(extracted.rxns, d.rxns, 'stable');
    [~, locAdd] = ismember(addedDB, Ubase.rxns); locAdd = locAdd(locAdd > 0);
    if isempty(locAdd)
        gfSet{i} = d;
    else
        S_add = Ubase.S(:, locAdd); usedRows = find(any(S_add ~= 0, 2)); addMets = Ubase.mets(usedRows);
        [uMets, ~, ic] = unique([d.mets(:); addMets(:)], 'stable'); nD = numel(d.mets);
        [rD, cD, vD] = find(d.S); [rA, cA, vA] = find(S_add(usedRows, :));
        icD = ic(1:nD); icA = ic(nD+1:end);
        gfSet{i} = struct('mets', {uMets}, 'rxns', {[d.rxns(:); Ubase.rxns(locAdd(:))]}, ...
            'S', sparse([icD(rD); icA(rA)], [cD; size(d.S, 2) + cA], [vD; vA], numel(uMets), numel(d.rxns)+numel(locAdd)), ...
            'lb', [d.lb(:); Ubase.lb(locAdd(:))], 'ub', [d.ub(:); Ubase.ub(locAdd(:))], ...
            'b', zeros(numel(uMets), 1), 'c', zeros(numel(d.rxns)+numel(locAdd), 1));
    end
    times(i) = toc(t0);
end
end

function [ComCons, weightVec, coreIDs, Uclean] = build_coupled_agora_univ_sym(draftSet, abbr, ConsUmodel, media, tol)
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

function save_cond_csv(outDir, tag, cmConds, consInd, consIndIncomp30, emptyBios, abbr)
nSp = numel(abbr); cmRows = {}; cmSpRows = {};
for c = 1:size(cmConds, 1)
    cName = cmConds{c, 1}; mSet = cmConds{c, 2}; wt = cmConds{c, 3};
    rNE  = eval_recovery_local(consInd, consIndIncomp30, mSet, emptyBios, true);
    rAll = eval_recovery_local(consInd, consIndIncomp30, mSet, emptyBios, false);
    fprintf('%-30s | NonEX Med F1=%.3f (All=%.3f) | Pre=%.3f | Rec=%.3f | Jac=%.3f | AddedNE=%d | Time=%.1fs\n', ...
        cName, median(rNE.f1), median(rAll.f1), median(rNE.pre), median(rNE.rec), median(rNE.jac), sum(rNE.addedCount), wt);
    cmRows(end+1, :) = {cName, median(rNE.f1), iqr(rNE.f1), median(rNE.pre), iqr(rNE.pre), ...
        median(rNE.rec), iqr(rNE.rec), median(rNE.jac), iqr(rNE.jac), median(rAll.f1), sum(rNE.addedCount), wt}; %#ok<AGROW>
    for s = 1:nSp
        cmSpRows(end+1, :) = {cName, abbr{s}, rNE.f1(s), rNE.pre(s), rNE.rec(s), rNE.jac(s), rAll.f1(s), rNE.addedCount(s)}; %#ok<AGROW>
    end
end
writetable(cell2table(cmRows, 'VariableNames', ...
    {'Condition', 'Med_F1_NonEX', 'IQR_F1', 'Med_Pre_NonEX', 'IQR_Pre', 'Med_Rec_NonEX', 'IQR_Rec', ...
     'Med_Jac_NonEX', 'IQR_Jac', 'Med_F1_All', 'TotalAddedNonEX', 'WallTimeSec'}), ...
    fullfile(outDir, ['consmodel_summary_', tag, '.csv']));
writetable(cell2table(cmSpRows, 'VariableNames', ...
    {'Condition', 'Strain', 'F1_NonEX', 'Pre_NonEX', 'Rec_NonEX', 'Jac_NonEX', 'F1_All', 'AddedNonEX'}), ...
    fullfile(outDir, ['consmodel_per_species_', tag, '.csv']));
end

function gfSet = decompose_and_merge_fast(MiCom, draftSet, rawBioNames, abbr, Uclean)
nSp = numel(draftSet); gfSet = cell(nSp, 1); keptRxns = MiCom.rxns;
for i = 1:nSp
    prefix = [abbr{i}, '__'];
    ownRxns = extractAfter(keptRxns(startsWith(keptRxns, prefix)), strlength(prefix));
    d = draftSet{i};
    addedDB = setdiff(ownRxns, [d.rxns; rawBioNames(i)], 'stable');
    [~, locAdd] = ismember(addedDB, Uclean.rxns); locAdd = locAdd(locAdd > 0);
    if isempty(locAdd), gfSet{i} = d; continue; end
    S_add = Uclean.S(:, locAdd); usedMetRows = find(any(S_add ~= 0, 2)); addMets = Uclean.mets(usedMetRows);
    [uMets, ~, ic] = unique([d.mets(:); addMets(:)], 'stable'); nD = numel(d.mets);
    [rD, cD, vD] = find(d.S); [rA, cA, vA] = find(S_add(usedMetRows, :));
    icD = ic(1:nD); icA = ic(nD+1:end);
    gfSet{i} = struct('mets', {uMets}, 'rxns', {[d.rxns(:); Uclean.rxns(locAdd(:))]}, ...
        'S', sparse([icD(rD); icA(rA)], [cD; size(d.S, 2) + cA], [vD; vA], numel(uMets), numel(d.rxns) + numel(locAdd)), ...
        'lb', [d.lb(:); Uclean.lb(locAdd(:))], 'ub', [d.ub(:); Uclean.ub(locAdd(:))], ...
        'b', zeros(numel(uMets), 1), 'c', zeros(numel(d.rxns) + numel(locAdd), 1));
end
end

function media = load_agora_saac_media_local(ConsUmodel, saacFile)
exIdx = find(startsWith(ConsUmodel.rxns, 'EX_'));
media = struct('exc_rxns', {ConsUmodel.rxns(exIdx)}, 'lb', zeros(numel(exIdx), 1), 'ub', 100000 * ones(numel(exIdx), 1));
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

function rec = eval_recovery_local(gtSet, incompSet, gfSet, rawBioNames, excludeEX)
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
