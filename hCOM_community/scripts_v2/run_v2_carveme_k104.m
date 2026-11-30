function run_v2_carveme_k104(subMode)
% From-scratch CarveMe hCom (k = 104) SPECTRA variations using latest repo (commit 160a0f8):
%   subMode in {'SINGLE_BIO', 'SINGLE_FC', 'COMM_BIO_LP', 'COMM_BIO_MILP', 'COMM_FC_LP', 'COMM_FC_MILP'}
% MILP time limits: 180s/species for Single, 10,800s (3 hours) for Community.
% COMM_BIO_LP and COMM_BIO_MILP also write k=104 scaling rows for scaling_task_13!

addpath('/scratch/pavan/q_4_3/scripts');
addpath('/scratch/pavan/q_4_3/scripts_v2');
q43_init_cobra_gurobi();
addpath(genpath('/scratch/pavan/q_4_3/spectra_latest/src'));
fprintf('Using spectraME: %s\n', which('spectraME'));

outDir  = '/scratch/pavan/q_4_3/results_v2/pkg1b_carveme_fullcore';
scalDir = '/scratch/pavan/q_4_3/results_v2/pkg1_hcom_scaling';
if ~exist(outDir, 'dir'), mkdir(outDir); end

hcomDir = '/scratch/pavan/matlab_hcom';
B = load(fullfile(hcomDir, 'Bigg2VMHEx.mat'), 'Bigg2VMHEx'); Bigg2VMHEx = B.Bigg2VMHEx;
stainTbl = readtable(fullfile(hcomDir, 'gram_stain.csv'));
U0 = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelConv.mat'));   u0 = U0.model;
UP = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelGPconv.mat')); GrPosModel = UP.GrPosModel;
UN = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelGNconv.mat')); GrNegModel = UN.GrNegModel;
mediaSpec = build_carveme_saac_local(u0, GrPosModel, GrNegModel, fullfile(hcomDir, 'SAACmedia.xlsx'));

dFiles = dir(fullfile(hcomDir, 'hComDraftModels', '*.mat'));
names  = sort({dFiles.name}');
abbr   = erase(names, '.mat');
k      = numel(abbr);

drafts = cell(k, 1); DBs = cell(k, 1); scoresCell = cell(k, 1);
for i = 1:k
    S = load(fullfile(hcomDir, 'hComDraftModels', [abbr{i}, '.mat']), 'model');
    m = S.model; m.lb(ismember(m.rxns, 'ATPM')) = 0.1; drafts{i} = m;
    stIdx = find(strcmp(stainTbl.Strain, abbr{i}), 1);
    stVal = char(stainTbl.stain{stIdx});
    if strcmp(stVal, '0'), DBs{i} = u0;
    elseif strcmp(stVal, '+'), DBs{i} = GrPosModel;
    else, DBs{i} = GrNegModel; end
    scT = readtable(fullfile(hcomDir, 'Carveme_results', abbr{i}, 'scores.tsv'), 'FileType', 'text', 'Delimiter', '\t');
    [ia, ib] = ismember(scT.reaction, Bigg2VMHEx.rxns.bigg);
    scT.reaction(ia) = Bigg2VMHEx.rxns.vmh(ib(ia));
    scT.reaction = regexprep(regexprep(regexprep(scT.reaction, '^R_', ''), '_e$', '(e)'), '_c$', '(c)');
    scoresCell{i} = scT;
end

tol = 1e-5;

if strcmpi(subMode, 'SINGLE_BIO') || strcmpi(subMode, 'SINGLE_FC')
    isFC = strcmpi(subMode, 'SINGLE_FC');
    q43_start_parpool(8);
    gfLP   = cell(k, 1); gfMILP = cell(k, 1);
    tLP    = zeros(k, 1); tMILP  = zeros(k, 1);
    nLP_LP = zeros(k, 1); nLP_MI = zeros(k, 1);

    parfor i = 1:k
        q43_init_cobra_gurobi();
        m = drafts{i};
        Uraw = DBs{i};
        Uclean_i = removeRxns(Uraw, Uraw.rxns(startsWith(Uraw.rxns, 'EX_')));
        [Uclean_i.lb, Uclean_i.ub] = align_draft_bounds_to_U(m, Uclean_i);

        U1 = Uraw;
        [U1.lb, U1.ub] = align_draft_bounds_to_U(m, U1);
        exIds = find(startsWith(U1.rxns, 'EX_'));
        [ia, ib] = ismember(U1.rxns(exIds), mediaSpec.exc_rxns);
        U1.lb(exIds(ia)) = mediaSpec.lb(ib(ia));
        U1.ub(exIds(ia)) = mediaSpec.ub(ib(ia));

        bioIdx = find(m.c ~= 0, 1); mRows = find(m.S(:, bioIdx) ~= 0);
        U1 = addReaction(U1, 'bio', 'metaboliteList', m.mets(mRows), ...
            'stoichCoeffList', full(m.S(mRows, bioIdx)), 'lowerBound', 0.1, 'upperBound', 1000, 'printLevel', 0);

        tCC0 = tic;
        [consIDs, ccLPs] = call_spectra_retry(@() spectraCC(U1, tol, 'stoichiometry', 42 + i));
        Ucons = removeRxns(U1, U1.rxns(setdiff(1:numel(U1.rxns), consIDs)));
        tCCi = toc(tCC0);

        sc = scoresCell{i};
        w = ones(numel(Ucons.rxns), 1);
        [iaS, ibS] = ismember(sc.reaction, Ucons.rxns);
        w(ibS(iaS)) = 1 ./ (1 + sc.normalized_score(iaS));
        w(ismember(Ucons.rxns, [m.rxns; {'bio'}])) = 0;

        if isFC
            coreMask = (~startsWith(Ucons.rxns, 'EX_')) & ismember(Ucons.rxns, [m.rxns; {'bio'}]);
        else
            coreMask = strcmp(Ucons.rxns, 'bio');
        end
        coreIDs = find(coreMask);
        candRxns = Ucons.rxns((w ~= 0) & ~coreMask);

        t0 = tic;
        [ModLP, lps1] = call_spectra_retry(@() spectraME(Ucons, coreIDs, tol, 'stoichiometry', ...
            w, 1, [], 'minNetLP', 180, false, {}, 42 + i));
        tLP(i)    = tCCi + toc(t0);
        nLP_LP(i) = ccLPs + lps1;

        t1 = tic;
        [ModMILP, lps2] = call_spectra_retry(@() spectraME(Ucons, coreIDs, tol, 'stoichiometry', ...
            w, 1, [], 'minNetMILP', 180, false, {}, 42 + i, candRxns, 5e-6));
        tMILP(i)  = tCCi + toc(t1);
        nLP_MI(i) = ccLPs + lps2;

        gfLP{i}   = merge_single_exact(ModLP, m, Uclean_i);
        gfMILP{i} = merge_single_exact(ModMILP, m, Uclean_i);
    end

    if isFC
        mLPName = 'SPECTRA_Single_FullCore_LP';
        mMIName = 'SPECTRA_Single_FullCore_MILP';
        tag = 'single_fc';
    else
        mLPName = 'SPECTRA_Single_BioOnly_LP';
        mMIName = 'SPECTRA_Single_BioOnly_MILP';
        tag = 'single_bio';
    end
    [sLP, spLP]     = eval_hcom_variation(mLPName, gfLP, drafts, abbr, mediaSpec, scoresCell, tol, sum(tLP), sum(nLP_LP), NaN);
    [sMILP, spMILP] = eval_hcom_variation(mMIName, gfMILP, drafts, abbr, mediaSpec, scoresCell, tol, sum(tMILP), sum(nLP_MI), NaN);
    save_hcom_tables(outDir, ['carveme_v2_', tag], [sLP; sMILP], [spLP; spMILP]);
    fprintf('=== Completed %s cleanly! ===\n', subMode);

else
    isFC   = contains(upper(subMode), '_FC_');
    isMILP = endsWith(upper(subMode), '_MILP');

    tBuild = tic;
    [ComCons, wVec, coreIDs, UcleanCell, nCC_LPs] = build_spectra_comm_hcom(drafts, DBs, scoresCell, abbr, mediaSpec, tol, isFC);
    tCC = toc(tBuild);
    fprintf('[%s] Built ComCons (%d rxns, %d core, %d CC LPs) in %.1fs\n', ...
        subMode, numel(ComCons.rxns), numel(coreIDs), nCC_LPs, tCC);

    isCoreMask = false(numel(ComCons.rxns), 1);
    isCoreMask(coreIDs) = true;
    candRxns = ComCons.rxns((wVec ~= 0) & ~isCoreMask);

    if isMILP
        changeCobraSolverParams('MILP', 'printLevel', 1);
        t0 = tic;
        [MiCom, extLPs] = call_spectra_retry(@() spectraME(ComCons, coreIDs, tol, 'stoichiometry', ...
            wVec, 1, [], 'minNetMILP', 10800, false, {}, 42, candRxns, 5e-6));
        tSolve = toc(t0);
    else
        t0 = tic;
        [MiCom, extLPs] = call_spectra_retry(@() spectraME(ComCons, coreIDs, tol, 'stoichiometry', ...
            wVec, 1, [], 'minNetLP', 10800, false, {}, 42));
        tSolve = toc(t0);
    end
    rssMB = read_rss_mb();
    totTime = tCC + tSolve;
    totLPs  = nCC_LPs + extLPs;

    keptMask = ismember(ComCons.rxns, MiCom.rxns);
    wObj = sum(wVec(keptMask & ~isCoreMask));
    gfComm = decomp_merge_exact(MiCom, drafts, abbr, UcleanCell);

    if isFC && ~isMILP,  mName = 'SPECTRA_Comm_FullCore_LP';   tag = 'comm_fc_lp';
    elseif isFC && isMILP, mName = 'SPECTRA_Comm_FullCore_MILP'; tag = 'comm_fc_milp';
    elseif ~isFC && ~isMILP, mName = 'SPECTRA_Comm_BioOnly_LP';  tag = 'comm_bio_lp';
    else,                mName = 'SPECTRA_Comm_BioOnly_MILP';  tag = 'comm_bio_milp';
    end

    [sRow, spRows, saacRes, addedVec] = eval_hcom_variation(mName, gfComm, drafts, abbr, mediaSpec, scoresCell, tol, totTime, totLPs, wObj);
    save_hcom_tables(outDir, ['carveme_v2_', tag], sRow, spRows);

    % For COMM_BIO_LP and COMM_BIO_MILP, also save k=104 scaling row!
    if ~isFC
        if isMILP, scMName = 'SPECTRA_Comm_minNetMILP'; nMilp = 1;
        else,      scMName = 'SPECTRA_Comm_minNetLP';   nMilp = 0;
        end
        scRow = table(104, 1, {scMName}, 0, sum(addedVec), median(addedVec), iqr(addedVec), ...
            totTime, totLPs, nMilp, rssMB, double(saacRes.allGrow01), saacRes.nSimGrow01, ...
            saacRes.nSimGrow1e3, saacRes.nMonoGrow01, saacRes.nSimGrow01 - saacRes.nMonoGrow01, ...
            'VariableNames', {'k','rep','Method','Permutations_P','TotalAddedNonEX','MedAddedNonEX', ...
            'IQRAddedNonEX','WallTimeSec','NumLPs','NumMILPs','PeakRSS_MB','AllGrowSAAC01', ...
            'SimGrowSAAC01','SimGrowSAAC1e3','MonoGrowSAAC01','CrossFedRescued01'});
        writetable(scRow, fullfile(scalDir, ['scaling_k104_', tag, '.csv']));
    end
    fprintf('=== Completed %s cleanly! ===\n', subMode);
end
end

function [sumRow, spRows, saac, added] = eval_hcom_variation(mName, gfSet, drafts, abbr, mediaSpec, scoresCell, tol, wallSec, totLPs, commWObj)
k = numel(drafts);
added = zeros(k, 1);
wCostNonEX = zeros(k, 1);
for i = 1:k
    d = drafts{i};
    bioID = d.rxns{find(d.c ~= 0, 1)};
    dr_ne = norm_ne(d.rxns, bioID);
    gf_ne = norm_ne(gfSet{i}.rxns, bioID);
    addRxns = setdiff(gf_ne, dr_ne);
    added(i) = numel(addRxns);
    sc = scoresCell{i};
    w_i = ones(numel(addRxns), 1);
    [ia, ib] = ismember(addRxns, sc.reaction);
    w_i(ia) = 1 ./ (1 + sc.normalized_score(ib(ia)));
    wCostNonEX(i) = sum(w_i);
end
if isnan(commWObj), commWObj = sum(wCostNonEX); end
saac = call_spectra_retry(@() q43_eval_coupled_saac(gfSet, abbr, mediaSpec, 0.1, true));
pctUnbCoupled = eval_coupled_saac_unblocked_carveme(gfSet, drafts, abbr, mediaSpec, tol);

fprintf('%-30s | TotalAdded=%4d (med=%.1f [IQR %.1f]) | wNonEX=%.2f | UnbDraftMed=%.1f%% | CoupledSAAC=%d/%d (Mono=%d/%d, CrossFed=%d) | nLPs=%d | t=%.1fs\n', ...
    mName, sum(added), median(added), iqr(added), sum(wCostNonEX), median(pctUnbCoupled), ...
    saac.nSimGrow01, k, saac.nMonoGrow01, k, saac.nSimGrow01 - saac.nMonoGrow01, totLPs, wallSec);

sumRow = {mName, sum(added), mean(added), median(added), iqr(added), sum(wCostNonEX), commWObj, ...
    median(pctUnbCoupled), iqr(pctUnbCoupled), mean(pctUnbCoupled), ...
    saac.nSimGrow01, saac.nMonoGrow01, saac.nSimGrow01 - saac.nMonoGrow01, totLPs, wallSec};

spRows = cell(k, 5);
for i = 1:k
    spRows(i, :) = {mName, abbr{i}, added(i), wCostNonEX(i), pctUnbCoupled(i)};
end
end

function save_hcom_tables(outDir, prefix, sumRows, spRows)
sumTbl = cell2table(sumRows, 'VariableNames', ...
    {'Method', 'TotalAddedNonEX', 'MeanAddedNonEX', 'MedAddedNonEX', 'IQRAddedNonEX', ...
     'SumWeightedAddedNonEX', 'TotalWeightedObj', 'MedPctDraftUnblocked', 'IQRPctDraftUnblocked', ...
     'MeanPctDraftUnblocked', 'SimGrowSAAC01', 'MonoGrowSAAC01', 'CrossFedRescued01', 'TotalLPs', 'WallTimeSec'});
writetable(sumTbl, fullfile(outDir, [prefix, '_summary.csv']));
spTbl = cell2table(spRows, 'VariableNames', ...
    {'Method', 'Strain', 'AddedNonEX', 'WeightedAddedNonEX', 'PctDraftUnblockedCoupledSAAC'});
writetable(spTbl, fullfile(outDir, [prefix, '_per_species.csv']));
end

function pctUnb = eval_coupled_saac_unblocked_carveme(gfSet, drafts, abbr, mediaSpec, tol)
k = numel(gfSet);
S_blocks = cell(k, 1); lb_all = []; ub_all = []; rxns_all = {}; mets_all = {};
for i = 1:k
    m = gfSet{i};
    artMask = (startsWith(m.rxns, 'sink_') & (endsWith(m.rxns, '[e]') | endsWith(m.rxns, '(e)') | contains(lower(m.rxns), 'biomass'))) ...
              | startsWith(m.rxns, 'export_') | startsWith(m.rxns, 'EX_');
    if any(artMask), m = removeRxns(m, m.rxns(artMask), 'metFlag', false); end
    if ismember('bio', m.rxns) && ismember('Growth', m.rxns)
        m = removeRxns(m, {'bio'}, 'metFlag', false);
        m.c(:) = 0; m.c(strcmp(m.rxns, 'Growth')) = 1;
    end
    m.lb(ismember(m.rxns, {'bio', 'Growth', 'ATPM', 'R_ATPM'})) = 0;
    bioIdx = find(m.c ~= 0, 1);
    if ~isempty(bioIdx)
        bRows = find(m.S(:, bioIdx) > 0);
        for br = bRows(:)'
            if contains(lower(m.mets{br}), 'biomass')
                m.S = [sparse(m.S), sparse(br, 1, -1, numel(m.mets), 1)];
                m.rxns = [m.rxns(:); {sprintf('DM_bio_local_%d', br)}];
                m.lb = [m.lb(:); 0]; m.ub = [m.ub(:); 100000]; m.c = [m.c(:); 0];
            end
        end
    end
    prefRxns = strcat(abbr{i}, '__', m.rxns); prefMets = m.mets;
    for j = 1:numel(prefMets)
        mt = prefMets{j};
        if ~(endsWith(mt, '(e)') || endsWith(mt, '[e]'))
            prefMets{j} = [abbr{i}, '__', mt];
        end
    end
    S_blocks{i} = sparse(m.S); lb_all = [lb_all; m.lb(:)]; ub_all = [ub_all; m.ub(:)]; %#ok<AGROW>
    rxns_all = [rxns_all; prefRxns(:)]; mets_all = [mets_all; prefMets(:)]; %#ok<AGROW>
end
S_cat = blkdiag(S_blocks{:}); [uMets, ~, ic] = unique(mets_all, 'stable');
[rI, cI, vV] = find(S_cat); S_comm = sparse(ic(rI), cI, vV, numel(uMets), size(S_cat, 2));
extRows = find(endsWith(uMets, '(e)') | endsWith(uMets, '[e]'));
nE = numel(extRows); S_ex = sparse(extRows, 1:nE, -1, numel(uMets), nE);
exNames = cell(nE, 1); exLB = zeros(nE, 1); exUB = 100000 * ones(nE, 1);
for j = 1:nE
    em = uMets{extRows(j)}; emPar = regexprep(em, '\[e\]$', '(e)');
    exNames{j} = ['EX_', emPar];
    idxM = find(strcmp(mediaSpec.exc_mets, em) | strcmp(mediaSpec.exc_mets, emPar), 1);
    if ~isempty(idxM)
        exNames{j} = mediaSpec.exc_rxns{idxM}; exLB(j) = mediaSpec.lb(idxM); exUB(j) = mediaSpec.ub(idxM);
    end
end
ComEval = struct('S', [S_comm, S_ex], 'mets', {uMets}, 'rxns', {[rxns_all; exNames]}, ...
    'lb', [lb_all; exLB], 'ub', [ub_all; exUB], 'b', zeros(numel(uMets), 1), 'c', zeros(numel(rxns_all)+nE, 1));
consIDs = call_spectra_retry(@() spectraCC(ComEval, tol, 'stoichiometry', 42));
consRxns = ComEval.rxns(consIDs);
pctUnb = zeros(k, 1);
for i = 1:k
    d = drafts{i}; bioID = d.rxns{find(d.c ~= 0, 1)}; dr_ne = norm_ne(d.rxns, bioID);
    prefix = [abbr{i}, '__'];
    ownCons = extractAfter(consRxns(startsWith(consRxns, prefix)), strlength(prefix));
    ownCons_ne = norm_ne(ownCons, bioID);
    pctUnb(i) = 100.0 * numel(intersect(dr_ne, ownCons_ne)) / max(1, numel(dr_ne));
end
end

function [ComCons, weightVec, coreIDs, UcleanCell, nCC_LPs] = build_spectra_comm_hcom(drafts, DBs, scoresCell, abbr, mediaSpec, tol, isFC)
k = numel(drafts); UcleanCell = cell(k, 1); S_blocks = cell(k, 1);
lb_all = []; ub_all = []; rxns_all = {}; mets_all = {}; coreMask = []; wAll = [];
for i = 1:k
    m = drafts{i}; U = DBs{i}; U = removeRxns(U, U.rxns(startsWith(U.rxns, 'EX_')));
    [U.lb, U.ub] = align_draft_bounds_to_U(m, U);
    bioIdx = find(m.c ~= 0, 1); mRows = find(m.S(:, bioIdx) ~= 0);
    U = addReaction(U, 'bio', 'metaboliteList', m.mets(mRows), ...
        'stoichCoeffList', full(m.S(mRows, bioIdx)), 'lowerBound', 0.1, 'upperBound', 1000, 'printLevel', 0);
    UcleanCell{i} = U;

    if isFC
        cHere = ismember(U.rxns, [m.rxns; {'bio'}]);
    else
        cHere = false(numel(U.rxns), 1); cHere(end) = true;
    end
    sc = scoresCell{i}; wHere = ones(numel(U.rxns), 1);
    [ia, ib] = ismember(sc.reaction, U.rxns); wHere(ib(ia)) = 1 ./ (1 + sc.normalized_score(ia));
    wHere(ismember(U.rxns, m.rxns)) = 0; wHere(end) = 0;

    prefRxns = strcat(abbr{i}, '__', U.rxns); prefMets = U.mets;
    for j = 1:numel(prefMets)
        mt = prefMets{j};
        if ~(endsWith(mt, '(e)') || endsWith(mt, '[e]') || contains(mt, 'biomass'))
            prefMets{j} = [abbr{i}, '__', mt];
        end
    end
    S_blocks{i} = sparse(U.S); lb_all = [lb_all; U.lb(:)]; ub_all = [ub_all; U.ub(:)]; %#ok<AGROW>
    rxns_all = [rxns_all; prefRxns(:)]; mets_all = [mets_all; prefMets(:)]; %#ok<AGROW>
    coreMask = [coreMask; cHere(:)]; wAll = [wAll; wHere(:)]; %#ok<AGROW>
end
S_cat = blkdiag(S_blocks{:}); [uMets, ~, ic] = unique(mets_all, 'stable');
[rI, cI, vV] = find(S_cat); S_comm = sparse(ic(rI), cI, vV, numel(uMets), size(S_cat, 2));
[~, locEm] = ismember(mediaSpec.exc_mets, uMets); validEx = find(locEm > 0); nEx = numel(validEx);
S_ex = sparse(locEm(validEx), 1:nEx, -1, numel(uMets), nEx);
Com = struct('S', [S_comm, S_ex], 'mets', {uMets}, ...
    'rxns', {[rxns_all; mediaSpec.exc_rxns(validEx)]}, ...
    'lb', [lb_all; mediaSpec.lb(validEx)], 'ub', [ub_all; mediaSpec.ub(validEx)], ...
    'b', zeros(numel(uMets), 1), 'c', zeros(numel(rxns_all)+nEx, 1));
coreMask = logical([coreMask; false(nEx, 1)]); wAll = [wAll; ones(nEx, 1)];
[consIDs, nCC_LPs] = call_spectra_retry(@() spectraCC(Com, tol, 'stoichiometry', 42));
ComCons = removeRxns(Com, Com.rxns(setdiff(1:numel(Com.rxns), consIDs)));
[~, ib] = ismember(ComCons.rxns, Com.rxns); weightVec = wAll(ib); coreIDs = find(coreMask(ib));
end

function [new_lb, new_ub] = align_draft_bounds_to_U(m, U)
new_lb = U.lb; new_ub = U.ub;
nonExD = find(~startsWith(m.rxns, 'EX_'));
[lia, locb] = ismember(m.rxns(nonExD), U.rxns);
for idx = 1:numel(nonExD)
    if ~lia(idx), continue; end
    idxM = nonExD(idx); idxU = locb(idx);
    rM1 = find(m.S(:, idxM) ~= 0, 1);
    if isempty(rM1), continue; end
    rU1 = find(strcmp(U.mets, m.mets{rM1}), 1);
    if ~isempty(rU1) && (m.S(rM1, idxM) * U.S(rU1, idxU) < 0)
        new_lb(idxU) = -m.ub(idxM); new_ub(idxU) = -m.lb(idxM);
    else
        new_lb(idxU) = m.lb(idxM);  new_ub(idxU) = m.ub(idxM);
    end
end
new_lb(ismember(U.rxns, 'ATPM')) = 0.1;
end

function merged = merge_single_exact(ModelExt, d, Uclean_i)
kept = ModelExt.rxns;
kept(startsWith(kept, 'EX_') | strcmp(kept, 'bio')) = [];
addedDB = setdiff(kept, d.rxns, 'stable');
[~, locAdd] = ismember(addedDB, Uclean_i.rxns); locAdd = locAdd(locAdd > 0);
if isempty(locAdd), merged = d; return; end
S_add = Uclean_i.S(:, locAdd); usedRows = find(any(S_add ~= 0, 2)); addMets = Uclean_i.mets(usedRows);
[uMets, ~, ic] = unique([d.mets(:); addMets(:)], 'stable'); nD = numel(d.mets);
[rD, cD, vD] = find(d.S); [rA, cA, vA] = find(S_add(usedRows, :));
icD = ic(1:nD); icA = ic(nD+1:end);
merged = struct('mets', {uMets}, 'rxns', {[d.rxns(:); Uclean_i.rxns(locAdd(:))]}, ...
    'S', sparse([icD(rD); icA(rA)], [cD; size(d.S, 2) + cA], [vD; vA], numel(uMets), numel(d.rxns)+numel(locAdd)), ...
    'lb', [d.lb(:); Uclean_i.lb(locAdd(:))], 'ub', [d.ub(:); Uclean_i.ub(locAdd(:))], ...
    'b', zeros(numel(uMets), 1), 'c', [d.c(:); zeros(numel(locAdd), 1)]);
end

function gfSet = decomp_merge_exact(MiCom, drafts, abbr, UcleanCell)
k = numel(drafts); gfSet = cell(k, 1); kept = MiCom.rxns;
for i = 1:k
    prefix = [abbr{i}, '__'];
    own = extractAfter(kept(startsWith(kept, prefix)), strlength(prefix));
    own(strcmp(own, 'bio')) = [];
    d = drafts{i}; U = UcleanCell{i};
    addedDB = setdiff(own, d.rxns, 'stable');
    [~, locAdd] = ismember(addedDB, U.rxns); locAdd = locAdd(locAdd > 0);
    if isempty(locAdd), gfSet{i} = d; continue; end
    S_add = U.S(:, locAdd); usedRows = find(any(S_add ~= 0, 2)); addMets = U.mets(usedRows);
    [uMets, ~, ic] = unique([d.mets(:); addMets(:)], 'stable'); nD = numel(d.mets);
    [rD, cD, vD] = find(d.S); [rA, cA, vA] = find(S_add(usedRows, :));
    icD = ic(1:nD); icA = ic(nD+1:end);
    gfSet{i} = struct('mets', {uMets}, 'rxns', {[d.rxns(:); U.rxns(locAdd(:))]}, ...
        'S', sparse([icD(rD); icA(rA)], [cD; size(d.S, 2) + cA], [vD; vA], numel(uMets), numel(d.rxns)+numel(locAdd)), ...
        'lb', [d.lb(:); U.lb(locAdd(:))], 'ub', [d.ub(:); U.ub(locAdd(:))], ...
        'b', zeros(numel(uMets), 1), 'c', [d.c(:); zeros(numel(locAdd), 1)]);
end
end

function r = norm_ne(rxns, bioID)
r = rxns(~startsWith(rxns, 'EX_') & ~startsWith(rxns, 'sink_') & ~startsWith(rxns, 'export_') & ~startsWith(rxns, 'DM_bio_local'));
r(strcmp(r, 'bio')) = {bioID}; r = unique(r);
end

function mb = read_rss_mb()
mb = NaN;
if isfile('/proc/self/status')
    txt = fileread('/proc/self/status');
    tok = regexp(txt, 'VmHWM:\s*(\d+)\s*kB', 'tokens', 'once');
    if ~isempty(tok), mb = str2double(tok{1}) / 1024.0; end
end
end

function media = build_carveme_saac_local(u, GrPosModel, GrNegModel, saacFile)
Uall = {u, GrPosModel, GrNegModel};
exc_rxns = {}; exc_mets = {}; exc_ub = [];
for j = 1:3
    Uj = Uall{j}; idj = find(startsWith(Uj.rxns, 'EX_'));
    for c = 1:numel(idj)
        mR = find(Uj.S(:, idj(c)) ~= 0, 1);
        exc_rxns{end+1,1} = Uj.rxns{idj(c)}; %#ok<AGROW>
        exc_mets{end+1,1} = Uj.mets{mR}; %#ok<AGROW>
        exc_ub(end+1,1)   = Uj.ub(idj(c)); %#ok<AGROW>
    end
end
[~, ia] = unique(exc_rxns, 'stable');
media = struct('exc_rxns', {exc_rxns(ia)}, 'exc_mets', {exc_mets(ia)}, 'ub', exc_ub(ia)*100, 'lb', zeros(numel(ia), 1));
tbl = readtable(saacFile, 'Sheet', 'carveme_bounds');
rCol = tbl.(tbl.Properties.VariableNames{1}); bCol = tbl.(tbl.Properties.VariableNames{2});
for i = 1:numel(rCol)
    r = strtrim(strrep(char(rCol{i}), '''', '')); b = bCol(i);
    if b*100 < 10, val = -10; else, val = -b*100; end
    media.lb(ismember(media.exc_rxns, r)) = val;
end
end
