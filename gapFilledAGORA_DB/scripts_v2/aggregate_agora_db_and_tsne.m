function aggregate_agora_db_and_tsne()
% Aggregate all 7,302 full-database AGORA2 gap-filled models (6,488 CLEAN 2-tier
% weighted + 814 fallback w=1) and export:
%   1) summary_agora2_db_gapfill_7302.csv & Results_CountOfBlkdInAG2_AG3_CLEAN.mat
%   2) tsne_mat_all_rxns.csv, tsne_mat_new_rxns.csv, tsne_mat_all_ss.csv, tsne_mat_new_ss.csv
%   3) orig_presence_7302x7409.mat (for exact candidate-constrained null model U \ M_i in 4.2.4)

    baseDir      = fullfile(getenv('HOME'), 'scratch', 'q_4_2');
    dataDir      = fullfile(baseDir, 'data');
    agoraOrigDir = fullfile(getenv('HOME'), 'scratch', 'agora2', 'models');
    consOutDir   = fullfile(baseDir, 'Gapfilled_AGORA2_DB_cons_CLEAN');
    mergedOutDir = fullfile(baseDir, 'AGORA_new_db_CLEAN');
    resDir       = fullfile(baseDir, 'results_agora_db');
    if ~exist(resDir, 'dir'), mkdir(resDir); end

    S_u = load(fullfile(dataDir, 'ConsUmodel.mat'), 'ConsUmodel');
    ConsUmodel = S_u.ConsUmodel;
    if iscell(ConsUmodel.subSystems{6740})
        ConsUmodel.subSystems(6740) = ConsUmodel.subSystems{6740};
    end
    nU = numel(ConsUmodel.rxns);

    % Map each reaction in ConsUmodel to its subsystem index
    ssCol = cell(nU, 1);
    for k = 1:nU
        v = ConsUmodel.subSystems{k};
        if iscell(v), v = v{1}; end
        if isempty(v), v = ''; end
        ssCol{k} = char(string(v));
    end
    [u_ss, ~, ssIdx] = unique(ssCol);
    n_ss = numel(u_ss);
    % Sparse indicator matrix (nU x n_ss) for instant vectorized subsystem counting
    M_rxn_ss = sparse(1:nU, ssIdx, 1, nU, n_ss);

    d = dir(fullfile(consOutDir, '*.mat'));
    files = sort({d.name}');
    n = numel(files);
    fprintf('=== Aggregating %d full-database AGORA2 gap-filled models ===\n', n);

    modelNames   = cell(n, 1);
    has_clean    = nan(n, 1);
    runtime_sec  = nan(n, 1);
    lps          = nan(n, 1);
    n_rxns_ag2   = nan(n, 1);
    n_blkd_ag2   = nan(n, 1);
    n_cons_ext   = nan(n, 1);
    n_added      = nan(n, 1);
    n_blkd_ag3   = nan(n, 1);
    n_rxns_ag3   = nan(n, 1);
    n_unblocked  = nan(n, 1);
    is_cons      = nan(n, 1);
    statusList   = cell(n, 1);

    mat_all_rxns  = false(n, nU);
    mat_new_rxns  = false(n, nU);
    mat_orig_rxns = false(n, nU);

    for i = 1:n
        fName = files{i};
        R = load(fullfile(consOutDir, fName), 'metrics');
        M = R.metrics;
        modelNames{i}  = M.modelName;
        has_clean(i)   = M.has_clean;
        runtime_sec(i) = M.runtime_sec;
        lps(i)         = M.lps;
        n_rxns_ag2(i)  = M.n_rxns_ag2;
        n_blkd_ag2(i)  = M.n_blkd_ag2;
        n_cons_ext(i)  = M.n_cons_extracted;
        n_added(i)     = M.n_added;
        n_blkd_ag3(i)  = M.n_blkd_ag3;
        n_rxns_ag3(i)  = M.n_rxns_ag3;
        n_unblocked(i) = M.n_unblocked;
        is_cons(i)     = M.is_consistent;
        statusList{i}  = M.status;

        S_mer = load(fullfile(mergedOutDir, fName), 'model');
        S_ori = load(fullfile(agoraOrigDir, fName), 'model');
        merRxns = S_mer.model.rxns;
        oriRxns = S_ori.model.rxns;
        newRxns = setdiff(merRxns, oriRxns);

        mat_all_rxns(i, :)  = ismember(ConsUmodel.rxns, merRxns)';
        mat_new_rxns(i, :)  = ismember(ConsUmodel.rxns, newRxns)';
        mat_orig_rxns(i, :) = ismember(ConsUmodel.rxns, oriRxns)';
    end

    T = table(modelNames, has_clean, runtime_sec, lps, n_rxns_ag2, n_blkd_ag2, ...
        n_cons_ext, n_added, n_blkd_ag3, n_rxns_ag3, n_unblocked, is_cons, statusList, ...
        'VariableNames', {'model','has_clean','runtime_sec','lps','n_rxns_ag2','n_blkd_ag2', ...
        'n_cons_extracted','n_added','n_blkd_ag3','n_rxns_ag3','n_unblocked','is_consistent','status'});
    writetable(T, fullfile(resDir, 'summary_agora2_db_gapfill_7302.csv'));

    for flagVal = [1, 0, -1]
        if flagVal == 1
            msk = (has_clean == 1); lbl = 'CLEAN-weighted (N=6,488)';
        elseif flagVal == 0
            msk = (has_clean == 0); lbl = 'Fallback w=1 (N=814)';
        else
            msk = true(n, 1);       lbl = 'All AGORA2 DB (N=7,302)';
        end
        if any(msk)
            fprintf('  [%s] count=%d | AG2_blkd=%.1f+-%.1f -> AG3_blkd=%.1f+-%.1f (min unblocked=%d, mean unblocked=%.1f) | added=%.1f+-%.1f | med_t=%.1fs\n', ...
                lbl, sum(msk), mean(n_blkd_ag2(msk)), std(n_blkd_ag2(msk)), ...
                mean(n_blkd_ag3(msk)), std(n_blkd_ag3(msk)), min(n_unblocked(msk)), ...
                mean(n_unblocked(msk)), mean(n_added(msk)), std(n_added(msk)), median(runtime_sec(msk)));
        end
    end

    % Compute subsystem count matrices via fast matrix multiplication
    mat_all_ss = full(double(mat_all_rxns) * M_rxn_ss);
    mat_new_ss = full(double(mat_new_rxns) * M_rxn_ss);

    % Filter all-zero columns (and empty subsystem name '') matching Build_tsne_matrix_*.m
    keepRxnAll = any(mat_all_rxns, 1);
    keepRxnNew = any(mat_new_rxns, 1);
    nonEmptySS = ~strcmp(u_ss, '')';
    keepSsAll  = any(mat_all_ss > 0, 1) & nonEmptySS;
    keepSsNew  = any(mat_new_ss > 0, 1) & nonEmptySS;

    tbl_all_rxns = array2table(double(mat_all_rxns(:, keepRxnAll)), ...
        'VariableNames', ConsUmodel.rxns(keepRxnAll), 'RowNames', files);
    tbl_new_rxns = array2table(double(mat_new_rxns(:, keepRxnNew)), ...
        'VariableNames', ConsUmodel.rxns(keepRxnNew), 'RowNames', files);
    writetable(tbl_all_rxns, fullfile(resDir, 'tsne_mat_all_rxns.csv'), 'WriteRowNames', true);
    writetable(tbl_new_rxns, fullfile(resDir, 'tsne_mat_new_rxns.csv'), 'WriteRowNames', true);

    tbl_all_ss = array2table(mat_all_ss(:, keepSsAll), ...
        'VariableNames', matlab.lang.makeValidName(u_ss(keepSsAll)), 'RowNames', files);
    tbl_new_ss = array2table(mat_new_ss(:, keepSsNew), ...
        'VariableNames', matlab.lang.makeValidName(u_ss(keepSsNew)), 'RowNames', files);
    writetable(tbl_all_ss, fullfile(resDir, 'tsne_mat_all_ss.csv'), 'WriteRowNames', true);
    writetable(tbl_new_ss, fullfile(resDir, 'tsne_mat_new_ss.csv'), 'WriteRowNames', true);

    % Export AGORA2_details.xlsx to CSV so Python scripts do not require openpyxl
    xlsxPath = fullfile(dataDir, 'AGORA2_details.xlsx');
    if exist(xlsxPath, 'file')
        taxTbl = readtable(xlsxPath);
        writetable(taxTbl, fullfile(resDir, 'agora2_taxonomy_7302.csv'));
    end

    % Save compact binary matrices in -v7 format so Python scipy.io.loadmat reads them in <1s!
    rxnsU = ConsUmodel.rxns; %#ok<NASGU>
    save(fullfile(resDir, 'agora_db_binary_matrices.mat'), ...
        'files', 'modelNames', 'has_clean', 'rxnsU', 'u_ss', 'ssIdx', ...
        'mat_all_rxns', 'mat_new_rxns', 'mat_orig_rxns', 'mat_all_ss', 'mat_new_ss', '-v7');
    fprintf('Saved binary reaction & subsystem matrices to %s\n', resDir);
end
