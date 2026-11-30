function run_v2_commit_k104(whichMode)
% Runs corrected k = 104 CarveMe hCom COMMIT ('actual' or 'safeguarded', nPerm = 100)
% on 8 workers and writes directly to /scratch/pavan/q_4_3/results_v2/pkg1_hcom_scaling/.

addpath('/scratch/pavan/q_4_3/scripts');
addpath('/scratch/pavan/q_4_3/scripts_v2');
q43_init_cobra_gurobi();
addpath(genpath('/scratch/pavan/q_4_3/spectra_latest/src'));

outDir    = '/scratch/pavan/q_4_3/results_v2/pkg1_hcom_scaling';
hcomDir   = '/scratch/pavan/matlab_hcom';
commitDir = '/scratch/pavan/q_4_3/ext/COMMIT';
if ~exist(outDir, 'dir'), mkdir(outDir); end

k = 104; rep = 1; taskID = 13;
B = load(fullfile(hcomDir, 'Bigg2VMHEx.mat'), 'Bigg2VMHEx'); Bigg2VMHEx = B.Bigg2VMHEx;
stainTbl = readtable(fullfile(hcomDir, 'gram_stain.csv'));
U0 = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelConv.mat'));   u0 = U0.model;
UP = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelGPconv.mat')); GrPosModel = UP.GrPosModel;
UN = load(fullfile(hcomDir, 'Universal_models', 'carvemeModelGNconv.mat')); GrNegModel = UN.GrNegModel;
mediaSpec = build_carveme_saac_local(u0, GrPosModel, GrNegModel, fullfile(hcomDir, 'SAACmedia.xlsx'));

dFiles = dir(fullfile(hcomDir, 'hComDraftModels', '*.mat'));
abbr = sort(erase({dFiles.name}', '.mat'));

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

if strcmp(whichMode, 'actual')
    mLabel = 'COMMIT_Actual';
else
    mLabel = 'COMMIT_Safeguarded';
end

permMap = q43_load_permeability_map(commitDir);
q43_start_parpool(8);
fprintf('--- Running V2 %s (k = 104, nPerm = 100) ---\n', mLabel);
cRes = q43_commit_core(drafts, DBs, mediaSpec, whichMode, 100, 500 + taskID, scoresCell, permMap, true);

rows = {};
pTags = fieldnames(cRes.sub);
for p = 1:numel(pTags)
    tg = pTags{p};
    Ssub = cRes.sub.(tg);
    saacC = q43_eval_coupled_saac(Ssub.GF_clean, abbr, mediaSpec, 0.1, true);
    if strcmp(whichMode, 'actual')
        saacDiff = q43_eval_coupled_saac(Ssub.GF_with_export, abbr, mediaSpec, 0.1, true);
        cRes.sub.(tg).saacWithExport = rmfield(saacDiff, 'Com');
        fprintf('%s (%s, k=104): Added=%d (med=%.1f) | ExMets=%d | Rev=%d, Exp=%d | Wall=%.1fs (LPs=%d) | SAAC_Clean=%d/104 (WithDiff=%d/104, Mono=%d/104)\n', ...
            mLabel, tg, Ssub.totalAddedNonEx, Ssub.medianAddedNonEx, Ssub.exchangedMetsCount, ...
            Ssub.artStats.nReversed, Ssub.artStats.nExportAdded, Ssub.wallTimeSec, Ssub.totalLPs, ...
            saacC.nSimGrow01, saacDiff.nSimGrow01, saacC.nMonoGrow01);
    else
        fprintf('%s (%s, k=104): Added=%d (med=%.1f) | ExMets=%d | Wall=%.1fs (LPs=%d) | SAAC_Clean=%d/104 (Mono=%d/104)\n', ...
            mLabel, tg, Ssub.totalAddedNonEx, Ssub.medianAddedNonEx, Ssub.exchangedMetsCount, ...
            Ssub.wallTimeSec, Ssub.totalLPs, saacC.nSimGrow01, saacC.nMonoGrow01);
    end

    rows(end+1, :) = {104, rep, mLabel, Ssub.P, Ssub.totalAddedNonEx, Ssub.medianAddedNonEx, Ssub.iqrAddedNonEx, ...
        Ssub.wallTimeSec, Ssub.totalLPs, 0, cRes.peakRSS_MB, ...
        double(saacC.allGrow01), saacC.nSimGrow01, saacC.nSimGrow1e3, saacC.nMonoGrow01, saacC.nCrossFedRescued01}; %#ok<AGROW>

    if Ssub.P == 100
        gfDir = fullfile(outDir, sprintf('models_k104_%s_P100', whichMode));
        if ~exist(gfDir, 'dir'), mkdir(gfDir); end
        for s = 1:k
            Model = Ssub.GF_clean{s}; %#ok<NASGU>
            save(fullfile(gfDir, [abbr{s}, '.mat']), 'Model');
        end
    end
    cRes.sub.(tg).saac = rmfield(saacC, 'Com');
    cRes.sub.(tg) = rmfield(cRes.sub.(tg), {'GF_clean', 'GF_with_export', 'GF_raw'});
end

partTbl = cell2table(rows, 'VariableNames', ...
    {'k', 'rep', 'Method', 'Permutations_P', 'TotalAddedNonEX', 'MedAddedNonEX', 'IQRAddedNonEX', ...
     'WallTimeSec', 'NumLPs', 'NumMILPs', 'PeakRSS_MB', 'AllGrowSAAC01', 'SimGrowSAAC01', 'SimGrowSAAC1e3', ...
     'MonoGrowSAAC01', 'CrossFedRescued01'});
writetable(partTbl, fullfile(outDir, sprintf('scaling_task_13_%s.csv', whichMode)));
save(fullfile(outDir, sprintf('scaling_task_13_%s.mat', whichMode)), 'cRes', 'partTbl');
fprintf('=== Completed V2 k=104 %s ===\n', mLabel);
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
