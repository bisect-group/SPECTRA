function run_agora_db_gapfill_chunk(subsetMode, taskId, chunkSize)
% Gap-fill original AGORA2 reconstructions (/home/pavan/scratch/agora2/models/*.mat)
% using SPECTRA (spectraCCME with minNetMILP, commit c8379c8) and CLEAN 2-tier weights:
%   - subsetMode = 'clean6488':   the 6,488 sequenced strains with CLEAN 2-tier weights w_i in [0.1, 1.0]
%   - subsetMode = 'fallback814': the remaining 814 strains without CLEAN files (uniform w_i = 1.0 fallback)
% Solver settings: Threads = 16 (via gurobi.env), solveTime = 600 s OR mipGap = 5% (whichever comes first),
% tol = 1e-4 (matching GetGapFilledAGORAmodel.m).
%
% Outputs:
%   1) Consistent extracted model + metrics -> ~/scratch/q_4_2/Gapfilled_AGORA2_DB_cons_CLEAN/<model>.mat
%   2) Merged full refined AGORA2 model     -> ~/scratch/q_4_2/AGORA_new_db_CLEAN/<model>.mat (via reAddInconsRxns logic)

    if nargin < 3 || isempty(chunkSize)
        chunkSize = 60;
    end
    if ischar(taskId) || isstring(taskId)
        taskId = str2double(taskId);
    end
    if ischar(chunkSize) || isstring(chunkSize)
        chunkSize = str2double(chunkSize);
    end

    %% 1. Initialise Gurobi + COBRA Toolbox + latest SPECTRA (strict path precedence)
    gurobiMatlab = getenv('GUROBI_MATLAB_DIR');
    if ~isempty(gurobiMatlab) && exist(gurobiMatlab, 'dir')
        addpath(gurobiMatlab);
    end
    cobraSrc = getenv('COBRA_SRC');
    if isempty(cobraSrc)
        cobraSrc = fullfile(getenv('HOME'), 'scratch', 'cobratoolbox');
    end
    addpath(genpath(cobraSrc));
    initCobraSafely();

    spectraLatestSrc = fullfile(getenv('HOME'), 'scratch', 'q_4_2', 'spectra-latest', 'src');
    if ~exist(spectraLatestSrc, 'dir')
        error('spectra-latest/src not found at %s', spectraLatestSrc);
    end
    addpath(spectraLatestSrc, '-begin');
    canonWant    = char(java.io.File(spectraLatestSrc).getCanonicalPath());
    resolvedCCME = char(java.io.File(which('spectraCCME')).getCanonicalPath());
    resolvedMN   = char(java.io.File(which('minNet')).getCanonicalPath());
    resolvedCC   = char(java.io.File(which('spectraCC')).getCanonicalPath());
    fprintf('Resolved spectraCCME -> %s\n', resolvedCCME);
    fprintf('Resolved minNet      -> %s\n', resolvedMN);
    fprintf('Resolved spectraCC   -> %s\n', resolvedCC);
    if ~startsWith(resolvedCCME, canonWant) || ~startsWith(resolvedMN, canonWant) || ~startsWith(resolvedCC, canonWant)
        error('Path shadowing detected! spectraCCME/minNet/spectraCC did not resolve to %s', canonWant);
    end

    if ~changeCobraSolver('gurobi', 'LP', 0) || ~changeCobraSolver('gurobi', 'MILP', 0)
        error('Failed to set Gurobi as COBRA LP/MILP solver on fir.');
    end
    changeCobraSolverParams('LP', 'feasTol', 1e-9);
    changeCobraSolverParams('LP', 'optTol', 1e-9);
    changeCobraSolverParams('MILP', 'relMipGapTol', 0.05);

    %% 2. Paths & Universal Model
    baseDir      = fullfile(getenv('HOME'), 'scratch', 'q_4_2');
    dataDir      = fullfile(baseDir, 'data');
    agoraOrigDir = fullfile(getenv('HOME'), 'scratch', 'agora2', 'models');
    consOutDir   = fullfile(baseDir, 'Gapfilled_AGORA2_DB_cons_CLEAN');
    mergedOutDir = fullfile(baseDir, 'AGORA_new_db_CLEAN');
    logDir       = fullfile(baseDir, 'logs');
    if ~exist(consOutDir, 'dir'),   mkdir(consOutDir);   end
    if ~exist(mergedOutDir, 'dir'), mkdir(mergedOutDir); end
    if ~exist(logDir, 'dir'),       mkdir(logDir);       end

    S_u = load(fullfile(dataDir, 'ConsUmodel.mat'), 'ConsUmodel');
    ConsUmodel = S_u.ConsUmodel;
    tol       = 1e-4;
    solveTime = 600;

    %% 3. Deterministic Model List & Chunk Slice
    d = dir(fullfile(agoraOrigDir, '*.mat'));
    allMatFiles = sort({d.name}');
    if isempty(allMatFiles)
        error('No .mat files found in %s', agoraOrigDir);
    end

    Wdata = load(fullfile(dataDir, 'clean_weights_2tier.mat'), 'model_names', 'U_rxns', 'W_clean');
    cleanNames = cellstr(string(Wdata.model_names));
    uRxnsCheck = cellstr(string(Wdata.U_rxns));
    if ~isequal(uRxnsCheck(:), ConsUmodel.rxns(:))
        error('U_rxns in clean_weights_2tier.mat does not match ConsUmodel.rxns order!');
    end
    cleanFiles = strcat(cleanNames, '.mat');

    if strcmpi(subsetMode, 'clean6488')
        [presentMask, ~] = ismember(cleanFiles, allMatFiles);
        modelList = cleanFiles(presentMask);
        W_clean   = Wdata.W_clean(:, presentMask);
        hasCleanFlag = 1;
    elseif strcmpi(subsetMode, 'fallback814')
        modelList = setdiff(allMatFiles, cleanFiles, 'stable');
        W_clean   = [];
        hasCleanFlag = 0;
    else
        error('Unknown subsetMode: %s (expected clean6488 or fallback814)', subsetMode);
    end
    clear Wdata;

    nTotal   = numel(modelList);
    idxStart = (taskId - 1) * chunkSize + 1;
    idxEnd   = min(taskId * chunkSize, nTotal);
    if idxStart > nTotal
        fprintf('Task %d [%s]: idxStart (%d) > nTotal (%d). Nothing to do.\n', taskId, subsetMode, idxStart, nTotal);
        return;
    end
    fprintf('=== AGORA2 DB Gap-Filling [minNetMILP | %s] | Task %d | Models %d..%d of %d ===\n', ...
        subsetMode, taskId, idxStart, idxEnd, nTotal);

    csvPath = fullfile(logDir, sprintf('metrics_agora_db_%s_task%03d.csv', subsetMode, taskId));
    writeHeader = ~exist(csvPath, 'file');
    fid = fopen(csvPath, 'a');
    if fid == -1
        error('Cannot open CSV log %s', csvPath);
    end
    if writeHeader
        fprintf(fid, 'model,has_clean,runtime_sec,lps,n_rxns_ag2,n_blkd_ag2,n_cons_extracted,n_added,n_blkd_ag3,n_rxns_ag3,n_unblocked,is_consistent,status\n');
    end

    %% 4. Main Gap-Filling Loop
    for idx = idxStart:idxEnd
        mFile      = modelList{idx};
        mName      = erase(mFile, '.mat');
        consFile   = fullfile(consOutDir, mFile);
        mergedFile = fullfile(mergedOutDir, mFile);

        if exist(consFile, 'file') && exist(mergedFile, 'file')
            fprintf('[%d/%d] %s: already exists, skipping.\n', idx, idxEnd, mName);
            continue;
        end

        S_orig = load(fullfile(agoraOrigDir, mFile), 'model');
        origM  = S_orig.model;
        n_rxns_ag2 = numel(origM.rxns);

        % Count blocked reactions in original AGORA2 model (matching CountOfBlkdInAG2_AG3.m: tol = 1e-8)
        aOrig = spectraCC(origM, 1e-8);
        n_blkd_ag2 = n_rxns_ag2 - numel(aOrig);

        bioIdx = find(origM.c);
        if isempty(bioIdx)
            fprintf('[%d/%d] %s: ERROR no biomass reaction!\n', idx, idxEnd, mName);
            fprintf(fid, '%s,%d,NaN,NaN,%d,%d,NaN,NaN,NaN,NaN,NaN,0,no_biomass\n', ...
                mName, hasCleanFlag, n_rxns_ag2, n_blkd_ag2);
            continue;
        end

        bioRxnName = origM.rxns{bioIdx(1)};
        bioR = printRxnFormula(origM, 'rxnAbbrList', {bioRxnName}, 'printFlag', false);
        [~, Utemp] = evalc('addReaction(ConsUmodel, bioRxnName, ''reactionFormula'', bioR{1}, ''lowerBound'', 0, ''upperBound'', 1000);');
        Utemp.c(:) = 0;
        Utemp.c(ismember(Utemp.rxns, bioRxnName)) = 1;

        core = ismember(Utemp.rxns, origM.rxns);
        if hasCleanFlag == 1
            wCol = W_clean(:, idx);
            if numel(Utemp.rxns) > numel(wCol)
                wArg = [wCol; ones(numel(Utemp.rxns) - numel(wCol), 1)];
            else
                wArg = wCol;
            end
        else
            wArg = ones(numel(Utemp.rxns), 1);
        end
        wArg(core) = 0;

        statusStr = 'ok';
        tStart = tic;
        try
            [consModel, blockedCoreRxns, lps] = spectraCCME( ...
                Utemp, core, tol, 'stoichiometry', wArg, 1, [], 'minNetMILP', solveTime);
            runtime_sec = toc(tStart);
        catch ME
            runtime_sec = toc(tStart);
            fprintf('[%d/%d] %s: EXCEPTION %s\n', idx, idxEnd, mName, ME.message);
            fprintf(fid, '%s,%d,%.4f,NaN,%d,%d,NaN,NaN,NaN,NaN,NaN,0,exception\n', ...
                mName, hasCleanFlag, runtime_sec, n_rxns_ag2, n_blkd_ag2);
            continue;
        end

        % Check consistency of extracted subnetwork at tol
        aCons = spectraCC(consModel, tol);
        is_consistent = double(numel(aCons) == numel(consModel.rxns));
        if ~is_consistent
            statusStr = 'inconsistent_warning';
        end

        added_rxns    = setdiff(consModel.rxns, origM.rxns);
        rem_blkd_rxns = setdiff(origM.rxns, consModel.rxns);
        n_added       = numel(added_rxns);
        n_blkd_ag3    = numel(rem_blkd_rxns);
        n_cons_ext    = numel(consModel.rxns);
        n_rxns_ag3    = n_cons_ext + n_blkd_ag3;
        n_unblocked   = n_blkd_ag2 - n_blkd_ag3;

        % Save consistent extracted model + metrics
        metrics = struct();
        metrics.modelName        = mName;
        metrics.has_clean        = hasCleanFlag;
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
        metrics.status           = statusStr;

        model = consModel; %#ok<NASGU>
        save(consFile, 'model', 'metrics');

        % Build & save merged AGORA_new_db model (matching reAddInconsRxns.m)
        onlyNewM = removeRxns(consModel, intersect(origM.rxns, consModel.rxns));
        mClean = origM;
        for fn = {'A', 'C', 'd'}
            if isfield(mClean, fn{1})
                mClean = rmfield(mClean, fn{1});
            end
        end
        if isempty(onlyNewM.rxns)
            mergedModel = mClean;
        else
            [~, mergedModel] = evalc('mergeTwoModels(onlyNewM, mClean);');
        end
        model = mergedModel; %#ok<NASGU>
        save(mergedFile, 'model');

        fprintf(fid, '%s,%d,%.4f,%.0f,%d,%d,%d,%d,%d,%d,%d,%d,%s\n', ...
            mName, hasCleanFlag, runtime_sec, lps, n_rxns_ag2, n_blkd_ag2, ...
            n_cons_ext, n_added, n_blkd_ag3, n_rxns_ag3, n_unblocked, is_consistent, statusStr);

        if mod(idx - idxStart + 1, 5) == 0 || idx == idxEnd
            fprintf('[%d/%d] %s | t=%.2fs | AG2_blk=%d -> AG3_blk=%d (-%d) | added=%d | %s\n', ...
                idx, idxEnd, mName, runtime_sec, n_blkd_ag2, n_blkd_ag3, n_unblocked, n_added, statusStr);
        end
    end

    fclose(fid);
    fprintf('=== Completed Task %d [AGORA2 DB %s] ===\n', taskId, subsetMode);
end

function initCobraSafely()
    if ~isempty(getenv('COBRA_INITIALISED'))
        return;
    end
    try
        initCobraToolbox(false, 'agent');
    catch ME
        if isempty(strfind(ME.message, 'Too many input arguments')) %#ok<STREMP>
            rethrow(ME);
        end
        old = getenv('LD_LIBRARY_PATH');
        cleanup = onCleanup(@() setenv('LD_LIBRARY_PATH', old));
        setenv('LD_LIBRARY_PATH', '');
        initCobraToolbox(false);
        clear cleanup;
    end
    setenv('COBRA_INITIALISED', '1');
end
