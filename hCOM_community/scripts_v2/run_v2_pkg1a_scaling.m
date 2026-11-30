function run_v2_pkg1a_scaling(taskID)
% From-scratch sub-community scaling (Tasks 1..12: k = 5, 10, 20, 50) using latest
% SPECTRA MATLAB repo (commit 160a0f8: With-Chain IRLS minNetLP + auto-polished warm-start minNetMILP),
% 1,800s MILP cap, and sign-aligned draft bounds across all k.

addpath('/scratch/pavan/q_4_3/scripts');
addpath('/scratch/pavan/q_4_3/scripts_v2');
q43_init_cobra_gurobi();
addpath(genpath('/scratch/pavan/q_4_3/spectra_latest/src'));
fprintf('Using spectraME: %s\n', which('spectraME'));

scalDir = '/scratch/pavan/q_4_3/results_v2/pkg1_hcom_scaling';
hcomDir = '/scratch/pavan/matlab_hcom';

matFile = fullfile(scalDir, sprintf('scaling_task_%02d.mat', taskID));
csvFile = fullfile(scalDir, sprintf('scaling_task_%02d.csv', taskID));
D = load(matFile, 'taskData', 'sumTbl');
td = D.taskData;
T  = D.sumTbl;
k  = td.k;
abbr = td.abbr;

B = load(fullfile(hcomDir, 'Bigg2VMHEx.mat'), 'Bigg2VMHEx'); Bigg2VMHEx = B.Bigg2VMHEx;
stainTbl = readtable(fullfile(hcomDir, 'gram_stain.csv'));
U0 = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelConv.mat'));   u0 = U0.model;
UP = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelGPconv.mat')); GrPosModel = UP.GrPosModel;
UN = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelGNconv.mat')); GrNegModel = UN.GrNegModel;
mediaSpec = build_carveme_saac_local(u0, GrPosModel, GrNegModel, fullfile(hcomDir, 'SAACmedia.xlsx'));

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
tBuild = tic;
[ComCons, wVec, coreIDs, UcleanCell, nCC_LPs] = build_spectra_comm_bioonly(drafts, DBs, scoresCell, abbr, mediaSpec, tol);
tCC = toc(tBuild);

isCoreMask = false(numel(ComCons.rxns), 1);
isCoreMask(coreIDs) = true;
candRxns = ComCons.rxns((wVec ~= 0) & ~isCoreMask);

% 1. Unmodified spectraME (minNetLP)
tLP0 = tic;
[MiLP, nLP_LP] = call_spectra_retry(@() spectraME(ComCons, coreIDs, tol, 'stoichiometry', ...
    wVec, 1, [], 'minNetLP', 1800, false, {}, 42 + taskID));
tLP = toc(tLP0);
rssLP = read_rss_mb();

% 2. Unmodified spectraME (minNetMILP, 1800s cap, auto IRLS+polished warm start)
changeCobraSolverParams('MILP', 'printLevel', 1);
tM0 = tic;
[MiMILP, nLP_MILP] = call_spectra_retry(@() spectraME(ComCons, coreIDs, tol, 'stoichiometry', ...
    wVec, 1, [], 'minNetMILP', 1800, false, {}, 42 + taskID, candRxns, 5e-6));
tMILP = toc(tM0);
rssMILP = read_rss_mb();

gfLP   = decomp_merge_exact(MiLP, drafts, abbr, UcleanCell);
gfMILP = decomp_merge_exact(MiMILP, drafts, abbr, UcleanCell);

addLP   = count_added_nonex(drafts, gfLP);
addMILP = count_added_nonex(drafts, gfMILP);

saacLP   = call_spectra_retry(@() q43_eval_coupled_saac(gfLP, abbr, mediaSpec, 0.1, true));
saacMILP = call_spectra_retry(@() q43_eval_coupled_saac(gfMILP, abbr, mediaSpec, 0.1, true));

fprintf('Task %02d (k=%d, rep=%d) V2 (commit 160a0f8):\n', taskID, k, td.rep);
fprintf('  SPECTRA_LP   : Added=%d (med=%.1f) | nLPs=%d | t=%.1fs | CoupledSAAC=%d/%d (Mono=%d/%d)\n', ...
    sum(addLP), median(addLP), nCC_LPs + nLP_LP, tCC + tLP, saacLP.nSimGrow01, k, saacLP.nMonoGrow01, k);
fprintf('  SPECTRA_MILP : Added=%d (med=%.1f) | nLPs=%d | t=%.1fs | CoupledSAAC=%d/%d (Mono=%d/%d)\n', ...
    sum(addMILP), median(addMILP), nCC_LPs + nLP_MILP, tCC + tMILP, saacMILP.nSimGrow01, k, saacMILP.nMonoGrow01, k);

T = set_row(T, 'SPECTRA_Comm_minNetLP', sum(addLP), median(addLP), iqr(addLP), tCC + tLP, nCC_LPs + nLP_LP, 0, rssLP, saacLP);
T = set_row(T, 'SPECTRA_Comm_minNetMILP', sum(addMILP), median(addMILP), iqr(addMILP), tCC + tMILP, nCC_LPs + nLP_MILP, 1, rssMILP, saacMILP);

sumTbl = T; %#ok<NASGU>
taskData = td; %#ok<NASGU>
writetable(T, csvFile);
save(matFile, 'taskData', 'sumTbl');
fprintf('=== Saved V2 %s ===\n', csvFile);
end

function T = set_row(T, mName, totAdd, medAdd, iqrAdd, wTime, nLP, nMILP, rssMB, s)
idx = find(strcmp(T.Method, mName) & (T.Permutations_P == 0), 1);
if ~isempty(idx)
    T.TotalAddedNonEX(idx)   = totAdd;
    T.MedAddedNonEX(idx)     = medAdd;
    T.IQRAddedNonEX(idx)     = iqrAdd;
    T.WallTimeSec(idx)       = wTime;
    T.NumLPs(idx)            = nLP;
    T.NumMILPs(idx)          = nMILP;
    if ~isnan(rssMB), T.PeakRSS_MB(idx) = rssMB; end
    T.AllGrowSAAC01(idx)     = double(s.allGrow01);
    T.SimGrowSAAC01(idx)     = s.nSimGrow01;
    T.SimGrowSAAC1e3(idx)    = s.nSimGrow1e3;
    T.MonoGrowSAAC01(idx)    = s.nMonoGrow01;
    T.CrossFedRescued01(idx) = s.nSimGrow01 - s.nMonoGrow01;
end
end

function [ComCons, weightVec, coreIDs, UcleanCell, nCC_LPs] = build_spectra_comm_bioonly(drafts, DBs, scoresCell, abbr, mediaSpec, tol)
k = numel(drafts); UcleanCell = cell(k,1); S_blocks = cell(k,1);
lb_all = []; ub_all = []; rxns_all = {}; mets_all = {}; coreMask = []; wAll = [];
for i = 1:k
    m = drafts{i}; U = DBs{i}; U = removeRxns(U, U.rxns(startsWith(U.rxns, 'EX_')));
    [U.lb, U.ub] = align_draft_bounds_to_U(m, U);
    bioIdx = find(m.c ~= 0, 1); mRows = find(m.S(:, bioIdx) ~= 0);
    U = addReaction(U, 'bio', 'metaboliteList', m.mets(mRows), ...
        'stoichCoeffList', full(m.S(mRows, bioIdx)), 'lowerBound', 0.1, 'upperBound', 1000, 'printLevel', 0);
    UcleanCell{i} = U;

    cHere = false(numel(U.rxns), 1); cHere(end) = true;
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
    'lb', [lb_all; mediaSpec.lb(validEx)], ...
    'ub', [ub_all; mediaSpec.ub(validEx)], ...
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
        new_lb(idxU) = -m.ub(idxM);
        new_ub(idxU) = -m.lb(idxM);
    else
        new_lb(idxU) = m.lb(idxM);
        new_ub(idxU) = m.ub(idxM);
    end
end
new_lb(ismember(U.rxns, 'ATPM')) = 0.1;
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
    S_add = U.S(:, locAdd);
    usedRows = find(any(S_add ~= 0, 2));
    addMets = U.mets(usedRows);
    [uMets, ~, ic] = unique([d.mets(:); addMets(:)], 'stable');
    nD = numel(d.mets);
    [rD, cD, vD] = find(d.S);
    [rA, cA, vA] = find(S_add(usedRows, :));
    icD = ic(1:nD); icA = ic(nD+1:end);
    gfSet{i} = struct('mets', {uMets}, 'rxns', {[d.rxns(:); U.rxns(locAdd(:))]}, ...
        'S', sparse([icD(rD); icA(rA)], [cD; size(d.S, 2) + cA], [vD; vA], numel(uMets), numel(d.rxns)+numel(locAdd)), ...
        'lb', [d.lb(:); U.lb(locAdd(:))], 'ub', [d.ub(:); U.ub(locAdd(:))], ...
        'b', zeros(numel(uMets), 1), 'c', [d.c(:); zeros(numel(locAdd), 1)]);
end
end

function added = count_added_nonex(drafts, gfSet)
k = numel(drafts); added = zeros(k, 1);
for i = 1:k
    d = drafts{i}; bioID = d.rxns{find(d.c ~= 0, 1)};
    dr_ne = norm_ne(d.rxns, bioID); gf_ne = norm_ne(gfSet{i}.rxns, bioID);
    added(i) = numel(setdiff(gf_ne, dr_ne));
end
end

function r = norm_ne(rxns, bioID)
r = rxns(~startsWith(rxns, 'EX_') & ~startsWith(rxns, 'sink_') & ~startsWith(rxns, 'export_'));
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
