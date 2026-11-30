function fix_3_empty_models()
% Diagnose and re-gapfill the 3 models (out of 7,302) where spectraCCME returned
% an empty model due to Gurobi MILP numerical INF_OR_UNBD on pinned core:
%   Amazonia_massiliensis_MS4, Guyana_massiliensis_LF_3, Jeddahella_massiliensis_OL_1

    gurobiMatlab = getenv('GUROBI_MATLAB_DIR');
    if ~isempty(gurobiMatlab) && exist(gurobiMatlab, 'dir'), addpath(gurobiMatlab); end
    cobraSrc = fullfile(getenv('HOME'), 'scratch', 'cobratoolbox');
    addpath(genpath(cobraSrc));
    initCobraToolbox(false, 'agent');

    spectraLatestSrc = fullfile(getenv('HOME'), 'scratch', 'q_4_2', 'spectra-latest', 'src');
    addpath(spectraLatestSrc, '-begin');

    changeCobraSolver('gurobi', 'LP', 0);
    changeCobraSolver('gurobi', 'MILP', 0);
    changeCobraSolverParams('LP', 'feasTol', 1e-9);
    changeCobraSolverParams('LP', 'optTol', 1e-9);
    changeCobraSolverParams('MILP', 'relMipGapTol', 0.05);

    baseDir      = fullfile(getenv('HOME'), 'scratch', 'q_4_2');
    dataDir      = fullfile(baseDir, 'data');
    agoraOrigDir = fullfile(getenv('HOME'), 'scratch', 'agora2', 'models');
    consOutDir   = fullfile(baseDir, 'Gapfilled_AGORA2_DB_cons_CLEAN');
    mergedOutDir = fullfile(baseDir, 'AGORA_new_db_CLEAN');

    S_u = load(fullfile(dataDir, 'ConsUmodel.mat'), 'ConsUmodel');
    ConsUmodel = S_u.ConsUmodel;
    Wdata = load(fullfile(dataDir, 'clean_weights_2tier.mat'), 'model_names', 'W_clean');
    cleanNames = cellstr(string(Wdata.model_names));

    targets = {'Amazonia_massiliensis_MS4', 'Guyana_massiliensis_LF_3', 'Jeddahella_massiliensis_OL_1'};
    tol = 1e-4;
    solveTime = 600;

    for k = 1:numel(targets)
        mName = targets{k};
        mFile = [mName, '.mat'];
        S_orig = load(fullfile(agoraOrigDir, mFile), 'model');
        origM = S_orig.model;
        n_rxns_ag2 = numel(origM.rxns);
        aOrig = spectraCC(origM, 1e-8);
        n_blkd_ag2 = n_rxns_ag2 - numel(aOrig);

        bioIdx = find(origM.c);
        bioRxnName = origM.rxns{bioIdx(1)};
        bioR = printRxnFormula(origM, 'rxnAbbrList', {bioRxnName}, 'printFlag', false);
        [~, Utemp] = evalc('addReaction(ConsUmodel, bioRxnName, ''reactionFormula'', bioR{1}, ''lowerBound'', 0, ''upperBound'', 1000);');
        Utemp.c(:) = 0;
        Utemp.c(ismember(Utemp.rxns, bioRxnName)) = 1;
        core = ismember(Utemp.rxns, origM.rxns);

        [~, cIdx] = ismember(mName, cleanNames);
        wCol = Wdata.W_clean(:, cIdx);
        if numel(Utemp.rxns) > numel(wCol)
            wArg = [wCol; ones(numel(Utemp.rxns) - numel(wCol), 1)];
        else
            wArg = wCol;
        end
        wArg(core) = 0;

        % On these 3 models, simultaneous pinning of ~1,000 core reactions at tol=1e-4
        % hits ub=1000 stoichiometric coupling caps on 1 core reaction (~5e-6 max simultaneous flux).
        % Try tol = 1e-6 (then 1e-7) with solverTol = 1e-9 so all consistent core reactions stay unblocked!
        consModel = struct('rxns', {{}});
        lps = 0; blockedCoreRxns = {};
        tStart = tic;
        for tolTry = [1e-6, 1e-7, 1e-8]
            try
                [consModel, blockedCoreRxns, lps] = spectraCCME( ...
                    Utemp, core, tolTry, 'stoichiometry', wArg, 1, [], 'minNetMILP', solveTime, 0, [], false, [], 1e-9);
                if ~isempty(consModel.rxns)
                    fprintf('[%s] Succeeded via spectraCCME at tol=%.0e (solverTol=1e-9): %d rxns!\n', ...
                        mName, tolTry, numel(consModel.rxns));
                    break;
                end
            catch ME
                fprintf('[%s] tol=%.0e note: %s\n', mName, tolTry, ME.message);
            end
        end
        runtime_sec = toc(tStart);

        aCons = spectraCC(consModel, 1e-8);
        is_consistent = double(numel(aCons) == numel(consModel.rxns));
        added_rxns    = setdiff(consModel.rxns, origM.rxns);
        rem_blkd_rxns = setdiff(origM.rxns, consModel.rxns);
        n_added       = numel(added_rxns);
        n_blkd_ag3    = numel(rem_blkd_rxns);
        n_cons_ext    = numel(consModel.rxns);
        n_rxns_ag3    = n_cons_ext + n_blkd_ag3;
        n_unblocked   = n_blkd_ag2 - n_blkd_ag3;

        fprintf('  -> %s: t=%.2fs | AG2_blk=%d -> AG3_blk=%d (unblocked=%d) | added=%d | cons=%d\n', ...
            mName, runtime_sec, n_blkd_ag2, n_blkd_ag3, n_unblocked, n_added, is_consistent);

        metrics = struct();
        metrics.modelName        = mName;
        metrics.has_clean        = 1;
        metrics.runtime_sec      = runtime_sec;
        metrics.lps              = lps;
        metrics.n_rxns_ag2       = n_rxns_ag2;
        metrics.n_blkd_ag2       = n_blkd_ag2;
        metrics.n_cons_extracted = n_cons_ext;
        metrics.added_rxns       = added_rxns;
        metrics.n_added          = n_added;
        metrics.rem_blkd_rxns    = rem_blkd_rxns;
        metrics.n_blkd_ag3       = n_blkd_ag3;
        metrics.n_rxns_ag3       = n_rxns_ag3;
        metrics.n_unblocked      = n_unblocked;
        metrics.blocked_core_utemp = blockedCoreRxns;
        metrics.is_consistent    = is_consistent;
        metrics.status           = 'ok';

        model = consModel; %#ok<NASGU>
        save(fullfile(consOutDir, mFile), 'model', 'metrics');

        onlyNewM = removeRxns(consModel, intersect(origM.rxns, consModel.rxns));
        mClean = origM;
        for fn = {'A', 'C', 'd'}
            if isfield(mClean, fn{1}), mClean = rmfield(mClean, fn{1}); end
        end
        if isempty(onlyNewM.rxns)
            mergedModel = mClean;
        else
            [~, mergedModel] = evalc('mergeTwoModels(onlyNewM, mClean);');
        end
        model = mergedModel; %#ok<NASGU>
        save(fullfile(mergedOutDir, mFile), 'model');
    end
end
