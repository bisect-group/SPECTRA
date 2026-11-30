function run_v2_consmodel_open_2stage(stageMode)
% Exact 2-stage execution of spectraME(..., 'minNetMILP', 10800, ..., 'default')
% for ConsModel COMM_OPEN_MILP (605,134 rxns) so Stage 1 + IRLS warm-start ('PREP')
% runs in <= 02:55:00 (cpubase_bycore_b1 / cpubackfill) and Stage 2 10,800s MILP ('SOLVE')
% runs in <= 03:20:00 without waiting for a 10-hour queue slot.

addpath('/scratch/pavan/q_4_3/scripts');
addpath('/scratch/pavan/q_4_3/scripts_v2');
q43_init_cobra_gurobi();
addpath(genpath('/scratch/pavan/q_4_3/spectra_latest/src'));
fprintf('Using minNet: %s\n', which('minNet'));

outDir   = '/scratch/pavan/q_4_3/results_v2/pkg2_agora';
prepFile = fullfile(outDir, 'prep_consmodel_open_milp.mat');
sumCsv   = fullfile(outDir, 'consmodel_summary_COMM_OPEN_MILP.csv');
if isfile(sumCsv)
    fprintf('COMM_OPEN_MILP already completed (%s); exiting cleanly.\n', sumCsv);
    return;
end

tol = 1e-5;

if strcmpi(stageMode, 'PREP')
    t0 = tic;
    rdDir    = '/scratch/pavan/spectra/hCOM_community/RandomDeletion_AGORA';
    saacFile = '/scratch/pavan/spectra/hCOM_community/SAACmedia.xlsx';
    uFile    = '/scratch/pavan/spectra/gapFilledAGORA_DB/ConsUmodel.mat';

    Udata = load(uFile, 'ConsUmodel');
    ConsUmodel = Udata.ConsUmodel;
    exIdx = find(startsWith(ConsUmodel.rxns, 'EX_'));
    mediaOpen = struct('exc_rxns', {ConsUmodel.rxns(exIdx)}, ...
        'lb', -1000 * ones(numel(exIdx), 1), 'ub', 100000 * ones(numel(exIdx), 1));
    % Match exact SAAC sheet read order (unused for Open, kept for identical RNG state)
    readtable(saacFile, 'Sheet', 'AGORA_bounds');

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

    rng(2026, 'twister');
    consIndIncomp30 = cell(nSp, 1);
    for i = 1:nSp
        m = consInd{i};
        nonExNonBio = find(~startsWith(m.rxns, 'EX_') & ~strcmp(m.rxns, rawBioNames{i}));
        nDel = round(0.30 * numel(nonExNonBio));
        delIdx = nonExNonBio(randperm(numel(nonExNonBio), nDel));
        consIndIncomp30{i} = removeRxns(m, m.rxns(delIdx));
    end

    [ComCM, wCM, coreCM, Uclean] = build_coupled_open_sym(consIndIncomp30, abbr, ConsUmodel, mediaOpen, tol);
    fprintf('[PREP] Built ComCM (%d rxns, %d core) in %.2fs\n', numel(ComCM.rxns), numel(coreCM), toc(t0));

    % Exact spectraME (commit 160a0f8) canonicalization + Stage 1 + IRLS warm-start
    rng(42);
    origModel = ComCM;
    n = numel(ComCM.rxns);
    coreMask = false(n, 1); coreMask(coreCM) = true;
    candCM = ComCM.rxns((wCM ~= 0) & ~coreMask);
    [~, at] = ismember(candCM, ComCM.rxns);
    candGroups = num2cell(at(:));
    milpWeights = wCM(at(:));

    model = ComCM;
    IrR = model.ub <= 0;
    tempUb = model.ub(IrR);
    model.S(:, IrR) = -model.S(:, IrR);
    model.ub(IrR) = -model.lb(IrR);
    model.lb(IrR) = -tempUb;
    model.lb  = full(double(model.lb(:)));
    model.ub  = full(double(model.ub(:)));
    model.rev = double(model.lb < 0);

    lockTol = max(0.99 * tol, tol - 10.0 * 1e-9);
    canFwd = (model.ub >= lockTol);
    canRev = (model.lb <= -lockTol);
    onlyFwdCore = coreMask & canFwd & (~canRev);
    onlyRevCore = coreMask & (~canFwd) & canRev;
    twoWayCore  = coreMask & canFwd & canRev;

    direction = zeros(n, 1);
    direction(onlyFwdCore) = 1;
    direction(onlyRevCore) = -1;

    if any(twoWayCore)
        wAnchor = wCM; wAnchor(coreMask) = 0.0;
        [~, vAnchor, statAnc] = call_spectra_retry(@() minNet(model, direction, wAnchor, tol, ...
            1, 'minNetLP', [], [], {}, {}, 5e-6, 1e-9, false, false));
        if statAnc ~= 1 || isempty(vAnchor)
            error('Stage-1 Anchor infeasible on ComCM.');
        end
        settledRev = twoWayCore & (abs(vAnchor) >= 0.1 * tol);
        direction(settledRev) = sign(vAnchor(settledRev));
        unsettledMask = twoWayCore & (direction == 0);
        if ~any(unsettledMask) && ~all(abs(vAnchor(coreMask)) >= lockTol)
            direction(twoWayCore & (abs(vAnchor) < lockTol)) = 0;
            unsettledMask = twoWayCore & (direction == 0);
        end
        stalls = 0; roundIdx = 0;
        while any(unsettledMask)
            roundIdx = roundIdx + 1;
            before = sum(unsettledMask);
            iterW = zeros(n, 1); iterW(unsettledMask) = 1.0 + 0.1 * rand(before, 1);
            for p = 1:2
                if ~any(unsettledMask), break; end
                mPinned = model;
                mPinned.lb(direction == 1)  = max(tol, mPinned.lb(direction == 1));
                mPinned.ub(direction == -1) = min(-tol, mPinned.ub(direction == -1));
                if p == 1
                    [f, ~] = call_spectra_retry(@() forward(mPinned, unsettledMask, tol, 1, false, 1e-9, iterW));
                else
                    [f, ~] = call_spectra_retry(@() reverse(mPinned, unsettledMask, tol, 1, false, 1e-9, iterW));
                end
                if any(isnan(f)) && roundIdx == 1 && p == 1
                    direction(twoWayCore & (abs(vAnchor) < lockTol)) = 0;
                    unsettledMask = twoWayCore & (direction == 0);
                    mPinned = model;
                    mPinned.lb(direction == 1)  = max(tol, mPinned.lb(direction == 1));
                    mPinned.ub(direction == -1) = min(-tol, mPinned.ub(direction == -1));
                    iterW = zeros(n, 1);
                    iterW(unsettledMask) = 1.0 + 0.1 * rand(sum(unsettledMask), 1);
                    if p == 1
                        [f, ~] = call_spectra_retry(@() forward(mPinned, unsettledMask, tol, 1, false, 1e-9, iterW));
                    else
                        [f, ~] = call_spectra_retry(@() reverse(mPinned, unsettledMask, tol, 1, false, 1e-9, iterW));
                    end
                end
                if any(isnan(f))
                    error('Stage-1 mPinned infeasible on ComCM.');
                end
                newly = unsettledMask & (abs(f) >= lockTol);
                direction(newly) = sign(f(newly));
                unsettledMask(newly) = false;
            end
            stalls = assertCoreProgress(unsettledMask, before, stalls, tol);
        end
    end
    fprintf('[PREP] Settled all %d core directions in %.1fs; running IRLS warm-start...\n', sum(coreMask), toc(t0));

    % Compute exact IRLS minNetLP warm-start vector vWarm at 1e-9 LP tolerance
    wWarm = zeros(n, 1);
    wWarm(at(:)) = milpWeights;
    [~, vWarm, statWarm] = call_spectra_retry(@() minNet(model, direction, wWarm, tol, ...
        1, 'minNetLP', [], [], {}, {}, 5e-6, 1e-9, false, true));
    if statWarm ~= 1 || isempty(vWarm)
        error('IRLS warm-start failed (stat=%d).', statWarm);
    end
    tPrep = toc(t0);
    fprintf('[PREP] IRLS warm-start ready (active cand=%d) in %.1fs! Saving %s\n', ...
        sum(abs(vWarm(at(:))) >= 1e-8), tPrep, prepFile);
    save(prepFile, 'origModel', 'model', 'direction', 'milpWeights', 'candGroups', ...
        'vWarm', 'tPrep', 'consInd', 'consIndIncomp30', 'rawBioNames', 'abbr', 'Uclean', '-v7.3');
    fprintf('=== Completed PREP cleanly! ===\n');

elseif strcmpi(stageMode, 'SOLVE')
    D = load(prepFile);
    fprintf('[SOLVE] Loaded %s (tPrep=%.1fs); polishing trace cofactor support at 1e-9...\n', prepFile, D.tPrep);
    tPol0 = tic;
    n = numel(D.model.rxns);
    candIdx = cell2mat(D.candGroups(:));
    av = abs(D.vWarm(candIdx));
    onC = candIdx(av >= 1e-12);
    act = true(n, 1);
    act(setdiff(candIdx, onC)) = false;
    actList = find(act);
    mSub = size(D.model.S, 1);
    nSub = numel(actList);
    Ssub = sparse(D.model.S(:, act));
    lbS  = D.model.lb(act);
    ubS  = D.model.ub(act);
    dS   = D.direction(act);
    lbS(dS == 1)  = max(1.001 * tol, lbS(dS == 1));
    ubS(dS == -1) = min(-1.001 * tol, ubS(dS == -1));

    gm = struct('A', Ssub, 'rhs', zeros(mSub, 1), 'sense', repmat('=', 1, mSub), ...
        'lb', lbS, 'ub', ubS, 'obj', zeros(nSub, 1), 'modelsense', 'min');
    gp = struct('FeasibilityTol', 1e-9, 'OptimalityTol', 1e-9, 'OutputFlag', 0);
    r0 = gurobi(gm, gp);
    vAcc = r0.x;
    [~, onSub] = ismember(onC, actList);
    remSub = onSub(abs(vAcc(onSub)) < 2e-8);
    fprintf('[SOLVE] Initial subnetwork OPTIMAL (nCand=%d, trace<2e-8=%d)\n', numel(onC), numel(remSub));

    rng(42);
    for rd = 1:15
        if isempty(remSub), break; end
        before = numel(remSub);
        nR = before;
        P = sparse(1:nR, remSub, 1, nR, nSub);
        wR = 1.0 + 0.1 * rand(nR, 1);
        % Forward capped push: v_j - t_j >= 0, -1e6 <= t_j <= 1e-4, max wR'*t
        gmF = struct('A', [Ssub, sparse(mSub, nR); P, -speye(nR)], ...
            'rhs', zeros(mSub + nR, 1), 'sense', [repmat('=', 1, mSub), repmat('>', 1, nR)], ...
            'lb', [lbS; -1e6 * ones(nR, 1)], 'ub', [ubS; 1e-4 * ones(nR, 1)], ...
            'obj', [zeros(nSub, 1); -wR], 'modelsense', 'min');
        rF = gurobi(gmF, gp);
        if strcmp(rF.status, 'OPTIMAL')
            vAcc = 0.95 * vAcc + 0.05 * rF.x(1:nSub);
        end
        % Reverse capped push: v_j - t_j <= 0, -1e-4 <= t_j <= 1e6, min wR'*t
        gmR = struct('A', [Ssub, sparse(mSub, nR); P, -speye(nR)], ...
            'rhs', zeros(mSub + nR, 1), 'sense', [repmat('=', 1, mSub), repmat('<', 1, nR)], ...
            'lb', [lbS; -1e-4 * ones(nR, 1)], 'ub', [ubS; 1e6 * ones(nR, 1)], ...
            'obj', [zeros(nSub, 1); wR], 'modelsense', 'min');
        rR = gurobi(gmR, gp);
        if strcmp(rR.status, 'OPTIMAL')
            vAcc = 0.95 * vAcc + 0.05 * rR.x(1:nSub);
        end
        remSub = onSub(abs(vAcc(onSub)) < 2e-8);
        fprintf('  [Polish round %d] remaining <2e-8: %d\n', rd, numel(remSub));
        if numel(remSub) == before, break; end
    end

    lbFin = lbS; ubFin = ubS;
    lbFin(remSub) = 0.0; ubFin(remSub) = 0.0;
    keepSub = setdiff(onSub, remSub);
    sgnK = sign(vAcc(keepSub));
    lbFin(keepSub(sgnK > 0)) = max(lbFin(keepSub(sgnK > 0)), 2e-8);
    ubFin(keepSub(sgnK < 0)) = min(ubFin(keepSub(sgnK < 0)), -2e-8);
    gm.lb = lbFin; gm.ub = ubFin;
    rFin = gurobi(gm, gp);
    vPol = zeros(n, 1);
    if strcmp(rFin.status, 'OPTIMAL')
        vPol(act) = rFin.x;
    else
        vPol(act) = vAcc;
    end
    tPol = toc(tPol0);
    fprintf('[SOLVE] Polished x0 ready in %.1fs (max|S*v|=%g, active>=1e-8=%d); launching 10,800s Gurobi MILP at 1e-9...\n', ...
        tPol, full(max(abs(D.model.S * vPol))), sum(abs(vPol(candIdx)) >= 1e-8));

    changeCobraSolverParams('MILP', 'printLevel', 1);
    tM = tic;
    [reacInd, ~, stat] = call_spectra_retry(@() minNet(D.model, D.direction, D.milpWeights, tol, ...
        1, 'minNetMILP', 10800, vPol, {}, D.candGroups, 5e-6, 1e-9, false));
    tMilp = toc(tM) + tPol;
    if isempty(reacInd) || (stat ~= 1 && stat ~= 3)
        error('MILP solve returned empty solution (stat=%d).', stat);
    end
    MiCom = removeRxns(D.origModel, D.origModel.rxns(~reacInd));
    gfSet = decompose_and_merge_local(MiCom, D.consIndIncomp30, D.rawBioNames, D.abbr, D.Uclean);
    emptyBios = repmat({''}, numel(D.abbr), 1);
    save_open_milp_csv(outDir, 'ConsModel_Comm_OpenPool_MILP', gfSet, D.tPrep + tMilp, ...
        D.consInd, D.consIndIncomp30, emptyBios, D.abbr);
    fprintf('=== Completed SOLVE (COMM_OPEN_MILP) cleanly! ===\n');
end
end

function [ComCons, weightVec, coreIDs, Uclean] = build_coupled_open_sym(draftSet, abbr, ConsUmodel, media, tol)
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

function gfSet = decompose_and_merge_local(MiCom, draftSet, rawBioNames, abbr, Uclean)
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

function save_open_milp_csv(outDir, cName, mSet, wt, consInd, consIndIncomp30, emptyBios, abbr)
nSp = numel(abbr);
rNE  = eval_rec(consInd, consIndIncomp30, mSet, emptyBios, true);
rAll = eval_rec(consInd, consIndIncomp30, mSet, emptyBios, false);
fprintf('%-30s | NonEX Med F1=%.3f (All=%.3f) | Pre=%.3f | Rec=%.3f | Jac=%.3f | AddedNE=%d | Time=%.1fs\n', ...
    cName, median(rNE.f1), median(rAll.f1), median(rNE.pre), median(rNE.rec), median(rNE.jac), sum(rNE.addedCount), wt);
cmRow = {cName, median(rNE.f1), iqr(rNE.f1), median(rNE.pre), iqr(rNE.pre), ...
    median(rNE.rec), iqr(rNE.rec), median(rNE.jac), iqr(rNE.jac), median(rAll.f1), sum(rNE.addedCount), wt};
cmSpRows = cell(nSp, 8);
for s = 1:nSp
    cmSpRows(s, :) = {cName, abbr{s}, rNE.f1(s), rNE.pre(s), rNE.rec(s), rNE.jac(s), rAll.f1(s), rNE.addedCount(s)};
end
writetable(cell2table(cmRow, 'VariableNames', ...
    {'Condition', 'Med_F1_NonEX', 'IQR_F1', 'Med_Pre_NonEX', 'IQR_Pre', 'Med_Rec_NonEX', 'IQR_Rec', ...
     'Med_Jac_NonEX', 'IQR_Jac', 'Med_F1_All', 'TotalAddedNonEX', 'WallTimeSec'}), ...
    fullfile(outDir, 'consmodel_summary_COMM_OPEN_MILP.csv'));
writetable(cell2table(cmSpRows, 'VariableNames', ...
    {'Condition', 'Strain', 'F1_NonEX', 'Pre_NonEX', 'Rec_NonEX', 'Jac_NonEX', 'F1_All', 'AddedNonEX'}), ...
    fullfile(outDir, 'consmodel_per_species_COMM_OPEN_MILP.csv'));
end

function rec = eval_rec(gtSet, incompSet, gfSet, rawBioNames, excludeEX)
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
