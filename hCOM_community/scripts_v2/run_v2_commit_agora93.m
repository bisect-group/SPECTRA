function run_v2_commit_agora93(onlyMode)
% Re-runs corrected Actual COMMIT (P = 1, 20, 100) or Safeguarded COMMIT (P = 1, 20, 100)
% on the 93-species AGORA2 30%-deletion benchmark (ConsComIncomModel + curated hcomAGORA biomass
% + ConsUmodel + SAAC AGORA_bounds), writing directly to /scratch/pavan/q_4_3/results_v2/pkg1_agora_commit/.
if ~exist('onlyMode', 'var'), onlyMode = ''; end

addpath('/scratch/pavan/q_4_3/scripts');
addpath('/scratch/pavan/q_4_3/scripts_v2');
q43_init_cobra_gurobi();
addpath(genpath('/scratch/pavan/q_4_3/spectra_latest/src'));

outDir = '/scratch/pavan/q_4_3/results_v2/pkg1_agora_commit';
if ~exist(outDir, 'dir'), mkdir(outDir); end

rdDir     = '/scratch/pavan/spectra/hCOM_community/RandomDeletion_AGORA';
saacFile  = '/scratch/pavan/spectra/hCOM_community/SAACmedia.xlsx';
uFile     = '/scratch/pavan/spectra/gapFilledAGORA_DB/ConsUmodel.mat';
commitDir = '/scratch/pavan/q_4_3/ext/COMMIT';

Udata = load(uFile, 'ConsUmodel');
ConsUmodel = Udata.ConsUmodel;
mediaSAAC = load_agora_saac(ConsUmodel, saacFile);

files = dir(fullfile(rdDir, 'ConsComModel', '*.mat'));
names = sort({files.name}');
nSp = numel(names);
abbr = erase(names, '.mat');

rawAGORA        = cell(nSp, 1);
gtComm          = cell(nSp, 1);
incomp30        = cell(nSp, 1);
incomp30WithBio = cell(nSp, 1);
rawBioNames     = cell(nSp, 1);

for i = 1:nSp
    Sr = load(fullfile(rdDir, 'hcomAGORA_models', names{i}), 'model'); rawAGORA{i} = Sr.model;
    S1 = load(fullfile(rdDir, 'ConsComModel', names{i}), 'model');     gtComm{i}   = S1.model;
    S2 = load(fullfile(rdDir, 'ConsComIncomModel', names{i}), 'model');incomp30{i} = S2.model;
    bIdx = find(rawAGORA{i}.c ~= 0, 1);
    rawBioNames{i} = rawAGORA{i}.rxns{bIdx};
    incomp30WithBio{i} = attach_bio(incomp30{i}, rawAGORA{i});
end

permMap = q43_load_permeability_map(commitDir);
q43_start_parpool(8);

tol = 1e-5;
nPerm = 100;
sumRows = {};
spRows = {};
commitAgoraData = struct();

for mIdx = 1:2
    if mIdx == 1
        cMode = 'actual'; mLabel = 'COMMIT_Actual';
    else
        cMode = 'safeguarded'; mLabel = 'COMMIT_Safeguarded';
    end
    if ~isempty(onlyMode) && ~strcmp(onlyMode, cMode), continue; end
    fprintf('=== Running V2 %s on 93 AGORA2 30%%-deleted models (nPerm = %d) ===\n', mLabel, nPerm);
    cRes = q43_commit_core(incomp30WithBio, {ConsUmodel}, mediaSAAC, cMode, nPerm, 900 + mIdx, {}, permMap, false);

    pTags = fieldnames(cRes.sub);
    for p = 1:numel(pTags)
        tg = pTags{p};
        Ssub = cRes.sub.(tg);
        recAll   = eval_rec(gtComm, incomp30, Ssub.GF_clean, rawBioNames, false);
        recNonEx = eval_rec(gtComm, incomp30, Ssub.GF_clean, rawBioNames, true);
        saacC    = q43_eval_coupled_saac(Ssub.GF_clean, abbr, mediaSAAC, 0.1, false);
        if strcmp(cMode, 'actual')
            saacDiff = q43_eval_coupled_saac(Ssub.GF_with_export, abbr, mediaSAAC, 0.1, false);
            cRes.sub.(tg).saacWithExport = rmfield(saacDiff, 'Com');
            diffStr = sprintf(' (WithDiff=%d/%d)', saacDiff.nSimGrow01, nSp);
        else
            diffStr = '';
        end
        ComCC = saacC.Com; ComCC.lb(saacC.bioCols) = 0;
        unblkPct = eval_unblk(ComCC, incomp30, abbr, tol);

        condName = sprintf('%s_%s', mLabel, tg);
        fprintf('%-26s | Med F1(All)=%.3f, F1(NE)=%.3f | Pre(NE)=%.3f | Rec(NE)=%.3f | Jac(NE)=%.3f | AddedNE=%d (ExMets=%d, Rev=%d) | Unblk=%.1f%% | SAAC=%d/%d%s | Wall=%.1fs\n', ...
            condName, median(recAll.f1), median(recNonEx.f1), median(recNonEx.pre), median(recNonEx.rec), ...
            median(recNonEx.jac), sum(recNonEx.addedCount), Ssub.exchangedMetsCount, Ssub.artStats.nReversed, ...
            median(unblkPct), saacC.nSimGrow01, nSp, diffStr, Ssub.wallTimeSec);

        sumRows(end+1, :) = {condName, Ssub.P, ...
            median(recAll.f1), iqr(recAll.f1), median(recAll.pre), median(recAll.rec), median(recAll.jac), ...
            median(recNonEx.f1), iqr(recNonEx.f1), median(recNonEx.pre), iqr(recNonEx.pre), ...
            median(recNonEx.rec), iqr(recNonEx.rec), median(recNonEx.jac), iqr(recNonEx.jac), ...
            sum(recNonEx.addedCount), median(unblkPct), mean(unblkPct), ...
            saacC.nSimGrow01, saacC.nSimGrow1e3, saacC.nMonoGrow01, ...
            Ssub.wallTimeSec, Ssub.totalLPs, cRes.peakRSS_MB}; %#ok<AGROW>

        for s = 1:nSp
            spRows(end+1, :) = {condName, abbr{s}, ...
                recAll.f1(s), recAll.pre(s), recAll.rec(s), recAll.jac(s), ...
                recNonEx.f1(s), recNonEx.pre(s), recNonEx.rec(s), recNonEx.jac(s), ...
                recNonEx.addedCount(s), unblkPct(s)}; %#ok<AGROW>
        end

        cRes.sub.(tg).recAll = recAll;
        cRes.sub.(tg).recNonEx = recNonEx;
        cRes.sub.(tg).unblkPct = unblkPct;
        cRes.sub.(tg).saac = rmfield(saacC, 'Com');
        cRes.sub.(tg) = rmfield(cRes.sub.(tg), {'GF_clean', 'GF_with_export', 'GF_raw'});
    end
    commitAgoraData.(cMode) = cRes;
end

sumTbl = cell2table(sumRows, 'VariableNames', ...
    {'Condition', 'P', 'Med_F1_All', 'IQR_F1_All', 'Med_Pre_All', 'Med_Rec_All', 'Med_Jac_All', ...
     'Med_F1_NonEX', 'IQR_F1_NonEX', 'Med_Pre_NonEX', 'IQR_Pre_NonEX', ...
     'Med_Rec_NonEX', 'IQR_Rec_NonEX', 'Med_Jac_NonEX', 'IQR_Jac_NonEX', ...
     'TotalAddedNonEX', 'Med_DraftUnblockedPct', 'Mean_DraftUnblockedPct', ...
     'CoupledSAAC_Grow01', 'CoupledSAAC_Grow1e3', 'MonoSAAC_Grow01', ...
     'WallTimeSec', 'TotalLPs', 'PeakRSS_MB'});
sfx = '';
if ~isempty(onlyMode), sfx = ['_', onlyMode]; end
writetable(sumTbl, fullfile(outDir, ['job4_commit_agora93_summary', sfx, '.csv']));

spTbl = cell2table(spRows, 'VariableNames', ...
    {'Condition', 'Strain', 'F1_All', 'Pre_All', 'Rec_All', 'Jac_All', ...
     'F1_NonEX', 'Pre_NonEX', 'Rec_NonEX', 'Jac_NonEX', 'AddedNonEX', 'DraftUnblockedPct'});
writetable(spTbl, fullfile(outDir, ['job4_commit_agora93_per_species', sfx, '.csv']));

save(fullfile(outDir, ['job4_commit_agora93', sfx, '.mat']), 'commitAgoraData', 'sumTbl', 'spTbl');
fprintf('=== V2 AGORA93 COMMIT (%s) completed successfully! ===\n', onlyMode);
end

function mOut = attach_bio(mIn, rawM)
mOut = mIn;
bIdx = find(rawM.c ~= 0, 1);
bName = rawM.rxns{bIdx};
if ~ismember(bName, mOut.rxns)
    mRows = find(rawM.S(:, bIdx) ~= 0);
    mList = rawM.mets(mRows);
    if ~isempty(mOut.mets) && (endsWith(mOut.mets{1}, '(c)') || endsWith(mOut.mets{1}, '(e)'))
        mList = regexprep(mList, '\[([^\]]+)\]$', '($1)');
    else
        mList = regexprep(mList, '\(([^\)]+)\)$', '[$1]');
    end
    mOut = addReaction(mOut, bName, 'metaboliteList', mList, 'stoichCoeffList', full(rawM.S(mRows, bIdx)), ...
        'lowerBound', 0, 'upperBound', 1000, 'printLevel', 0);
end
mOut.c = zeros(numel(mOut.rxns), 1);
mOut.c(strcmp(mOut.rxns, bName)) = 1;
end

function media = load_agora_saac(ConsUmodel, saacFile)
exIdx = find(startsWith(ConsUmodel.rxns, 'EX_'));
media = struct();
media.exc_rxns = ConsUmodel.rxns(exIdx);
media.lb = zeros(numel(exIdx), 1);
media.ub = 100000 * ones(numel(exIdx), 1);
media.exc_mets = cell(numel(exIdx), 1);
for j = 1:numel(exIdx)
    mRow = find(ConsUmodel.S(:, exIdx(j)) ~= 0, 1);
    if ~isempty(mRow), media.exc_mets{j} = ConsUmodel.mets{mRow};
    else, media.exc_mets{j} = regexprep(media.exc_rxns{j}, '^EX_', ''); end
end
T = readtable(saacFile, 'Sheet', 'AGORA_bounds');
vNames = T.Properties.VariableNames;
rawRxns = T.(vNames{1}); rawBnds = T.(vNames{2});
for i = 1:numel(rawRxns)
    if ismissing(rawRxns(i)), continue; end
    r = strtrim(strrep(char(rawRxns{i}), '''', ''));
    b = rawBnds(i); if isnan(b), continue; end
    rAlt1 = regexprep(r, '\[e\]$', '(e)');
    rAlt2 = regexprep(r, '\(e\)$', '[e]');
    hit = ismember(media.exc_rxns, {r, rAlt1, rAlt2});
    if b * 100 < 10, val = -10; else, val = -b * 100; end
    media.lb(hit) = val;
end
end

function rec = eval_rec(gtSet, incompSet, gfSet, rawBioNames, excludeEX)
n = numel(gtSet);
tp = zeros(n,1); fp = zeros(n,1); fn = zeros(n,1);
pre = zeros(n,1); rc = zeros(n,1); f1 = zeros(n,1); jac = zeros(n,1);
addedCount = zeros(n,1);
for i = 1:n
    gtR = gtSet{i}.rxns; inR = incompSet{i}.rxns; gfR = gfSet{i}.rxns;
    gfR = gfR(~startsWith(gfR, 'sink_') & ~startsWith(gfR, 'export_') & ~startsWith(gfR, 'diff_export_') & ~strcmp(gfR, rawBioNames{i}));
    if excludeEX
        gtR = gtR(~startsWith(gtR, 'EX_'));
        inR = inR(~startsWith(inR, 'EX_'));
        gfR = gfR(~startsWith(gfR, 'EX_'));
    end
    act = setdiff(gtR, inR);
    pred = setdiff(gfR, inR);
    addedCount(i) = numel(pred);
    tp(i) = numel(intersect(act, pred));
    fp(i) = numel(setdiff(pred, act));
    fn(i) = numel(setdiff(act, pred));
    if tp(i)+fp(i) > 0, pre(i) = tp(i)/(tp(i)+fp(i)); else, pre(i) = 0; end
    if tp(i)+fn(i) > 0, rc(i)  = tp(i)/(tp(i)+fn(i)); else, rc(i)  = 0; end
    if pre(i)+rc(i)> 0, f1(i)  = 2*pre(i)*rc(i)/(pre(i)+rc(i)); else, f1(i) = 0; end
    if tp(i)+fp(i)+fn(i)>0, jac(i) = tp(i)/(tp(i)+fp(i)+fn(i)); else, jac(i) = 1; end
end
rec = struct('tp', tp, 'fp', fp, 'fn', fn, 'pre', pre, 'rec', rc, 'f1', f1, 'jac', jac, 'addedCount', addedCount);
end

function unblkPct = eval_unblk(ComCoupled, incompSet, abbr, tol)
consIdx = spectraCC(ComCoupled, tol, 'stoichiometry', 101);
consRxns = ComCoupled.rxns(consIdx);
nSp = numel(incompSet);
unblkPct = zeros(nSp, 1);
for i = 1:nSp
    dr = incompSet{i}.rxns;
    dr = dr(~startsWith(dr, 'EX_'));
    tagged = strcat(abbr{i}, '__', dr);
    unblkPct(i) = 100.0 * sum(ismember(tagged, consRxns)) / max(1, numel(tagged));
end
end
