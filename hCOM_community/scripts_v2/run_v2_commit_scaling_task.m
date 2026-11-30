function run_v2_commit_scaling_task(taskID)
% Re-runs corrected COMMIT_Actual & COMMIT_Safeguarded (P = 1, 20, 100) for CarveMe hCom
% sub-community scaling Tasks 1..12 (k = 5, 10, 20, 50; 3 reps each), updating
% /scratch/pavan/q_4_3/results_v2/pkg1_hcom_scaling/scaling_task_%02d.{csv,mat}
% while preserving the V2 SPECTRA (commit 160a0f8) rows.

addpath('/scratch/pavan/q_4_3/scripts');
addpath('/scratch/pavan/q_4_3/scripts_v2');
q43_init_cobra_gurobi();
addpath(genpath('/scratch/pavan/q_4_3/spectra_latest/src'));

scalDir   = '/scratch/pavan/q_4_3/results_v2/pkg1_hcom_scaling';
hcomDir   = '/scratch/pavan/matlab_hcom';
commitDir = '/scratch/pavan/q_4_3/ext/COMMIT';

matFile = fullfile(scalDir, sprintf('scaling_task_%02d.mat', taskID));
csvFile = fullfile(scalDir, sprintf('scaling_task_%02d.csv', taskID));
D = load(matFile, 'taskData', 'sumTbl');
td = D.taskData;
T  = D.sumTbl;
k  = td.k;
rep = td.rep;
abbr = td.abbr;

fprintf('=== V2 COMMIT Scaling Task %02d: k = %d, rep = %d ===\n', taskID, k, rep);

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

permMap = q43_load_permeability_map(commitDir);
q43_start_parpool(8);

% Keep only SPECTRA rows from existing V2 table and append fresh COMMIT rows
T_spec = T(~ismember(T.Method, {'COMMIT_Actual', 'COMMIT_Safeguarded'}), :);
newRows = {};

nPerm = 100;
for mIdx = 1:2
    if mIdx == 1
        cMode = 'actual'; mLabel = 'COMMIT_Actual';
    else
        cMode = 'safeguarded'; mLabel = 'COMMIT_Safeguarded';
    end
    fprintf('--- Running %s (k = %d, nPerm = %d) ---\n', mLabel, k, nPerm);
    cRes = q43_commit_core(drafts, DBs, mediaSpec, cMode, nPerm, 500 + taskID, scoresCell, permMap, true);

    pTags = fieldnames(cRes.sub);
    for p = 1:numel(pTags)
        tg = pTags{p};
        Ssub = cRes.sub.(tg);
        saacC = q43_eval_coupled_saac(Ssub.GF_clean, abbr, mediaSpec, 0.1, true);
        if strcmp(cMode, 'actual')
            saacDiff = q43_eval_coupled_saac(Ssub.GF_with_export, abbr, mediaSpec, 0.1, true);
            cRes.sub.(tg).saacWithExport = rmfield(saacDiff, 'Com');
            fprintf('%s (%s, k=%d): Added=%d (med=%.1f) | ExMets=%d | Rev=%d, Exp=%d | Wall=%.1fs (LPs=%d) | SAAC_Clean=%d/%d (WithDiff=%d/%d, Mono=%d/%d)\n', ...
                mLabel, tg, k, Ssub.totalAddedNonEx, Ssub.medianAddedNonEx, Ssub.exchangedMetsCount, ...
                Ssub.artStats.nReversed, Ssub.artStats.nExportAdded, Ssub.wallTimeSec, Ssub.totalLPs, ...
                saacC.nSimGrow01, k, saacDiff.nSimGrow01, k, saacC.nMonoGrow01, k);
        else
            fprintf('%s (%s, k=%d): Added=%d (med=%.1f) | ExMets=%d | Wall=%.1fs (LPs=%d) | SAAC_Clean=%d/%d (Mono=%d/%d)\n', ...
                mLabel, tg, k, Ssub.totalAddedNonEx, Ssub.medianAddedNonEx, Ssub.exchangedMetsCount, ...
                Ssub.wallTimeSec, Ssub.totalLPs, saacC.nSimGrow01, k, saacC.nMonoGrow01, k);
        end

        newRows(end+1, :) = {k, rep, mLabel, Ssub.P, ...
            Ssub.totalAddedNonEx, Ssub.medianAddedNonEx, Ssub.iqrAddedNonEx, ...
            Ssub.wallTimeSec, Ssub.totalLPs, 0, cRes.peakRSS_MB, ...
            double(saacC.allGrow01), saacC.nSimGrow01, saacC.nSimGrow1e3, ...
            saacC.nMonoGrow01, saacC.nCrossFedRescued01}; %#ok<AGROW>

        cRes.sub.(tg).saac = rmfield(saacC, 'Com');
        cRes.sub.(tg) = rmfield(cRes.sub.(tg), {'GF_clean', 'GF_with_export', 'GF_raw'});
    end
    td.(cMode) = cRes;
end

T_comm = cell2table(newRows, 'VariableNames', T_spec.Properties.VariableNames);
sumTbl = [T_spec; T_comm]; %#ok<NASGU>
taskData = td; %#ok<NASGU>
writetable(sumTbl, csvFile);
save(matFile, 'taskData', 'sumTbl');
fprintf('=== Completed V2 COMMIT Scaling Task %02d ===\n', taskID);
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
