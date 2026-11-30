function run_fastgapfill_chunk(mode, taskId, chunkSize)
% Run unweighted or CLEAN-weighted fastGapFill on AGORA2 30% random reaction removal
% in chunks of <= chunkSize (default 500) models per SLURM array job on fir.
% Saves both the gap-filled COBRA `model` struct and `metrics` struct per .mat file.

    if nargin < 3 || isempty(chunkSize)
        chunkSize = 500;
    end
    if ischar(taskId) || isstring(taskId)
        taskId = str2double(taskId);
    end
    if ischar(chunkSize) || isstring(chunkSize)
        chunkSize = str2double(chunkSize);
    end

    %% 1. Initialise Gurobi + COBRA Toolbox safely on fir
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

    solverOK = changeCobraSolver('gurobi', 'LP', 0);
    if ~solverOK
        error('Failed to set Gurobi as COBRA LP solver on fir.');
    end
    % Use COBRA's standard 1e-6 LP solver tolerances (since LP9weighted internally
    % scales reaction bounds ±1000 by 1e5 -> ±1e8, where IEEE-754 ulp(1e8) = 1.49e-8 > 1e-9;
    % 1e-6 in 1e5-scaled space corresponds to 1e-11 in unscaled flux units).
    changeCobraSolverParams('LP', 'feasTol', 1e-6);
    changeCobraSolverParams('LP', 'optTol', 1e-6);

    %% 2. Paths & Universal Reconstruction
    baseDir   = fullfile(getenv('HOME'), 'scratch', 'q_4_2');
    dataDir   = fullfile(baseDir, 'data');
    incompDir = fullfile(dataDir, 'IncompModels_30');
    consDir   = fullfile(dataDir, 'ConsAGORA');
    outDir    = fullfile(baseDir, sprintf('Gapfilled_fastGapFill_%s_30', mode));
    logDir    = fullfile(baseDir, 'logs');
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    if ~exist(logDir, 'dir'), mkdir(logDir); end

    S_u = load(fullfile(dataDir, 'AGORAmodel.mat'), 'ConsUmodel');
    ConsUmodel = S_u.ConsUmodel;
    tol = 1e-5;

    %% 3. Deterministic Model List & Chunk Slice
    d = dir(fullfile(incompDir, '*.mat'));
    allMatFiles = sort({d.name}');
    if isempty(allMatFiles)
        error('No .mat files found in %s', incompDir);
    end

    isWeighted = strcmpi(mode, 'weighted');
    if isWeighted
        Wdata = load(fullfile(dataDir, 'clean_weights_2tier.mat'), 'model_names', 'U_rxns', 'W_clean');
        cleanNames = cellstr(string(Wdata.model_names));
        uRxnsCheck = cellstr(string(Wdata.U_rxns));
        if ~isequal(uRxnsCheck(:), ConsUmodel.rxns(:))
            error('U_rxns in clean_weights_2tier.mat does not match ConsUmodel.rxns order!');
        end
        targetFiles = strcat(cleanNames, '.mat');
        [presentMask, ~] = ismember(targetFiles, allMatFiles);
        modelList = targetFiles(presentMask);
        W_clean = Wdata.W_clean(:, presentMask);
        clear Wdata;
    elseif strcmpi(mode, 'unweighted')
        modelList = allMatFiles;
        W_clean = [];
    else
        error('Unknown mode: %s (expected unweighted or weighted)', mode);
    end

    nTotal = numel(modelList);
    idxStart = (taskId - 1) * chunkSize + 1;
    idxEnd   = min(taskId * chunkSize, nTotal);
    if idxStart > nTotal
        fprintf('Task %d: idxStart (%d) > nTotal (%d). Nothing to do.\n', taskId, idxStart, nTotal);
        return;
    end
    fprintf('=== fastGapFill [%s] | Task %d | Models %d..%d of %d ===\n', ...
        mode, taskId, idxStart, idxEnd, nTotal);

    csvPath = fullfile(logDir, sprintf('metrics_fastGapFill_%s_task%02d.csv', mode, taskId));
    writeHeader = ~exist(csvPath, 'file');
    fid = fopen(csvPath, 'a');
    if fid == -1
        error('Cannot open CSV log %s', csvPath);
    end
    if writeHeader
        fprintf(fid, 'model,method,mode,runtime_sec,n_incomp,n_cons,n_added,tp,fp,fn,precision,recall,f1,jaccard,status\n');
    end

    wStruct = struct('MetabolicRxns', 1.0, 'ExchangeRxns', 1.0, 'TransportRxns', 1.0);

    %% 4. Main Gap-Filling Loop
    for idx = idxStart:idxEnd
        mFile = modelList{idx};
        mName = erase(mFile, '.mat');
        outFile = fullfile(outDir, mFile);

        if exist(outFile, 'file')
            fprintf('[%d/%d] %s: already exists, skipping.\n', idx, idxEnd, mName);
            continue;
        end

        S_inc = load(fullfile(incompDir, mFile), 'model');
        incompM = S_inc.model;

        hasCons = exist(fullfile(consDir, mFile), 'file') == 2;
        if hasCons
            S_con = load(fullfile(consDir, mFile), 'model');
            consM = S_con.model;
            nCons = numel(consM.rxns);
        else
            consM = [];
            nCons = NaN;
        end

        bioIdx = find(incompM.c);
        if isempty(bioIdx)
            fprintf('[%d/%d] %s: ERROR no biomass reaction!\n', idx, idxEnd, mName);
            fprintf(fid, '%s,fastGapFill,%s,NaN,%d,%.0f,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,no_biomass\n', ...
                mName, mode, numel(incompM.rxns), nCons);
            continue;
        end

        bioRxnName = incompM.rxns{bioIdx(1)};
        bioR = printRxnFormula(incompM, 'rxnAbbrList', {bioRxnName}, 'printFlag', false);
        [~, Utemp] = evalc('addReaction(ConsUmodel, bioRxnName, ''reactionFormula'', bioR{1}, ''lowerBound'', 0, ''upperBound'', 1000);');
        Utemp.c(:) = 0;
        Utemp.c(ismember(Utemp.rxns, bioRxnName)) = 1;

        core = find(ismember(Utemp.rxns, incompM.rxns));
        if numel(core) ~= numel(incompM.rxns)
            fprintf('[%d/%d] %s: ERROR missing draft reactions in Utemp (%d vs %d)\n', ...
                idx, idxEnd, mName, numel(core), numel(incompM.rxns));
            fprintf(fid, '%s,fastGapFill,%s,NaN,%d,%.0f,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,missing_core\n', ...
                mName, mode, numel(incompM.rxns), nCons);
            continue;
        end

        consistMatricesSUX = Utemp;
        consistMatricesSUX.C1 = core;
        consistMatricesSUX.MatrixPart = 2 * ones(numel(Utemp.rxns), 1);
        consistMatricesSUX.MatrixPart(core) = 1;

        wPerRxn = struct('rxns', {{}}, 'weights', {{}});
        if isWeighted
            wCol = W_clean(:, idx);
            if numel(Utemp.rxns) > numel(wCol)
                wFull = [wCol; ones(numel(Utemp.rxns) - numel(wCol), 1)];
            else
                wFull = wCol;
            end
            isNonCore = true(numel(Utemp.rxns), 1);
            isNonCore(core) = false;
            discIdx = find(isNonCore & (wFull < 1.0));
            if ~isempty(discIdx)
                wPerRxn.rxns = Utemp.rxns(discIdx);
                wPerRxn.weights = num2cell(wFull(discIdx));
            end
        end

        statusStr = 'ok';
        tStart = tic;
        try
            cmdOut = evalc('AddedRxns = fastGapFill(consistMatricesSUX, tol, wStruct, wPerRxn);');
            runtime_sec = toc(tStart);
            if contains(cmdOut, 'Error:')
                statusStr = 'fastcore_internal_err';
            end
        catch ME
            runtime_sec = toc(tStart);
            fprintf('[%d/%d] %s: EXCEPTION %s\n', idx, idxEnd, mName, ME.message);
            fprintf(fid, '%s,fastGapFill,%s,%.4f,%d,%.0f,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,exception\n', ...
                mName, mode, runtime_sec, numel(incompM.rxns), nCons);
            continue;
        end

        added_rxns = AddedRxns.rxns(:);
        pred = setdiff(added_rxns, incompM.rxns);
        keepRxns = union(incompM.rxns, pred);
        model = removeRxns(Utemp, setdiff(Utemp.rxns, keepRxns));

        if hasCons
            act  = setdiff(consM.rxns, incompM.rxns);
            tp = numel(intersect(act, pred));
            fp = numel(setdiff(pred, act));
            fn = numel(setdiff(act, pred));
            prec = tp / max(1, (tp + fp));
            rec  = tp / max(1, (tp + fn));
            if (prec + rec) > 0
                f1 = 2 * prec * rec / (prec + rec);
            else
                f1 = 0;
            end
            jac = tp / max(1, (tp + fp + fn));
        else
            tp = NaN; fp = NaN; fn = NaN; prec = NaN; rec = NaN; f1 = NaN; jac = NaN;
        end

        metrics = struct();
        metrics.modelName   = mName;
        metrics.method      = 'fastGapFill';
        metrics.mode        = mode;
        metrics.added_rxns  = pred;
        metrics.runtime_sec = runtime_sec;
        metrics.tp          = tp;
        metrics.fp          = fp;
        metrics.fn          = fn;
        metrics.precision   = prec;
        metrics.recall      = rec;
        metrics.f1          = f1;
        metrics.jaccard     = jac;
        metrics.status      = statusStr;
        save(outFile, 'model', 'metrics');

        fprintf(fid, '%s,fastGapFill,%s,%.4f,%d,%.0f,%d,%.0f,%.0f,%.0f,%.6f,%.6f,%.6f,%.6f,%s\n', ...
            mName, mode, runtime_sec, numel(incompM.rxns), nCons, ...
            numel(pred), tp, fp, fn, prec, rec, f1, jac, statusStr);

        if mod(idx - idxStart + 1, 10) == 0 || idx == idxEnd
            fprintf('[%d/%d] %s | t=%.2fs | added=%d | F1=%.3f | Jac=%.3f | %s\n', ...
                idx, idxEnd, mName, runtime_sec, numel(pred), f1, jac, statusStr);
        end
    end

    fclose(fid);
    fprintf('=== Completed Task %d [fastGapFill %s] ===\n', taskId, mode);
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
