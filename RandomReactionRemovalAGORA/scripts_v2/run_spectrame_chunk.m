function run_spectrame_chunk(probType, mode, taskId, chunkSize)
% Run updated SPECTRA_ME (minNetLP or minNetMILP, commit 69d2281) under unweighted
% or CLEAN-weighted 2-tier weights on AGORA2 30% random reaction removal on fir.
% Saves both the extracted COBRA `model` struct and `metrics` struct per .mat file.

    if nargin < 4 || isempty(chunkSize)
        chunkSize = 500;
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
    % Prepend spectra-latest/src AFTER initCobraToolbox so nothing shadows it
    addpath(spectraLatestSrc, '-begin');
    canonWant  = char(java.io.File(spectraLatestSrc).getCanonicalPath());
    resolvedME = char(java.io.File(which('spectraME')).getCanonicalPath());
    resolvedMN = char(java.io.File(which('minNet')).getCanonicalPath());
    fprintf('Resolved spectraME -> %s\n', resolvedME);
    fprintf('Resolved minNet    -> %s\n', resolvedMN);
    if ~startsWith(resolvedME, canonWant) || ~startsWith(resolvedMN, canonWant)
        error('Path shadowing detected! spectraME or minNet did not resolve to %s', canonWant);
    end

    if ~changeCobraSolver('gurobi', 'LP', 0) || ~changeCobraSolver('gurobi', 'MILP', 0)
        error('Failed to set Gurobi as COBRA LP/MILP solver on fir.');
    end
    changeCobraSolverParams('LP', 'feasTol', 1e-9);
    changeCobraSolverParams('LP', 'optTol', 1e-9);
    % Stop MILP at 5% relative MIP gap OR 600s solveTime, whichever comes earlier.
    % (feasTol=1e-8, optTol=1e-8, intTol=1e-9 come from milpTolerances([]) default.)
    changeCobraSolverParams('MILP', 'relMipGapTol', 0.05);

    %% 2. Paths, Universal Model & Solver Parameters
    baseDir   = fullfile(getenv('HOME'), 'scratch', 'q_4_2');
    dataDir   = fullfile(baseDir, 'data');
    incompDir = fullfile(dataDir, 'IncompModels_30');
    consDir   = fullfile(dataDir, 'ConsAGORA');
    outDir    = fullfile(baseDir, sprintf('Gapfilled_%s_%s_30', probType, mode));
    logDir    = fullfile(baseDir, 'logs');
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    if ~exist(logDir, 'dir'), mkdir(logDir); end

    S_u = load(fullfile(dataDir, 'AGORAmodel.mat'), 'ConsUmodel');
    ConsUmodel = S_u.ConsUmodel;
    tol = 1e-5;
    if strcmpi(probType, 'minNetMILP')
        solveTime = 600;
    else
        solveTime = 60;
    end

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
    fprintf('=== SPECTRA_ME [%s | %s] | Task %d | Models %d..%d of %d ===\n', ...
        probType, mode, taskId, idxStart, idxEnd, nTotal);

    csvPath = fullfile(logDir, sprintf('metrics_%s_%s_task%02d.csv', probType, mode, taskId));
    writeHeader = ~exist(csvPath, 'file');
    fid = fopen(csvPath, 'a');
    if fid == -1
        error('Cannot open CSV log %s', csvPath);
    end
    if writeHeader
        fprintf(fid, 'model,method,mode,runtime_sec,lps,n_incomp,n_cons,n_added,tp,fp,fn,precision,recall,f1,jaccard,status\n');
    end

    %% 4. Main Extraction Loop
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
            fprintf(fid, '%s,%s,%s,NaN,NaN,%d,%.0f,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,no_biomass\n', ...
                mName, probType, mode, numel(incompM.rxns), nCons);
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
            fprintf(fid, '%s,%s,%s,NaN,NaN,%d,%.0f,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,missing_core\n', ...
                mName, probType, mode, numel(incompM.rxns), nCons);
            continue;
        end

        if isWeighted
            wCol = W_clean(:, idx);
            if numel(Utemp.rxns) > numel(wCol)
                wArg = [wCol; ones(numel(Utemp.rxns) - numel(wCol), 1)];
            else
                wArg = wCol;
            end
        else
            wArg = [];
        end

        statusStr = 'ok';
        tStart = tic;
        try
            [model, lps] = spectraME(Utemp, core, tol, 'stoichiometry', wArg, 1, [], probType, solveTime);
            runtime_sec = toc(tStart);
        catch ME
            runtime_sec = toc(tStart);
            fprintf('[%d/%d] %s: EXCEPTION %s\n', idx, idxEnd, mName, ME.message);
            fprintf(fid, '%s,%s,%s,%.4f,NaN,%d,%.0f,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,exception\n', ...
                mName, probType, mode, runtime_sec, numel(incompM.rxns), nCons);
            continue;
        end

        pred = setdiff(model.rxns, incompM.rxns);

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
        metrics.method      = probType;
        metrics.mode        = mode;
        metrics.added_rxns  = pred;
        metrics.runtime_sec = runtime_sec;
        metrics.lps         = lps;
        metrics.tp          = tp;
        metrics.fp          = fp;
        metrics.fn          = fn;
        metrics.precision   = prec;
        metrics.recall      = rec;
        metrics.f1          = f1;
        metrics.jaccard     = jac;
        metrics.status      = statusStr;
        save(outFile, 'model', 'metrics');

        fprintf(fid, '%s,%s,%s,%.4f,%.0f,%d,%.0f,%d,%.0f,%.0f,%.0f,%.6f,%.6f,%.6f,%.6f,%s\n', ...
            mName, probType, mode, runtime_sec, lps, numel(incompM.rxns), nCons, ...
            numel(pred), tp, fp, fn, prec, rec, f1, jac, statusStr);

        if mod(idx - idxStart + 1, 10) == 0 || idx == idxEnd
            fprintf('[%d/%d] %s | t=%.2fs | LPs=%d | added=%d | F1=%.3f | Jac=%.3f\n', ...
                idx, idxEnd, mName, runtime_sec, lps, numel(pred), f1, jac);
        end
    end

    fclose(fid);
    fprintf('=== Completed Task %d [%s %s] ===\n', taskId, probType, mode);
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
