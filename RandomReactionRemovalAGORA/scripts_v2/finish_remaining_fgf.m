function finish_remaining_fgf(mode, workerId, numWorkers)
% Shard only the remaining missing fastGapFill models across numWorkers tasks
% (going in reverse order from the end of each missing block so we don't collide
% with currently running forward workers) with atomic temp-file writes.

    if ischar(workerId) || isstring(workerId), workerId = str2double(workerId); end
    if ischar(numWorkers) || isstring(numWorkers), numWorkers = str2double(numWorkers); end

    gurobiMatlab = getenv('GUROBI_MATLAB_DIR');
    if ~isempty(gurobiMatlab) && exist(gurobiMatlab, 'dir'), addpath(gurobiMatlab); end
    cobraSrc = getenv('COBRA_SRC');
    if isempty(cobraSrc), cobraSrc = fullfile(getenv('HOME'), 'scratch', 'cobratoolbox'); end
    addpath(genpath(cobraSrc));
    initCobraSafely();

    changeCobraSolver('gurobi', 'LP', 0);
    changeCobraSolverParams('LP', 'feasTol', 1e-9);
    changeCobraSolverParams('LP', 'optTol', 1e-9);

    baseDir   = fullfile(getenv('HOME'), 'scratch', 'q_4_2');
    dataDir   = fullfile(baseDir, 'data');
    incompDir = fullfile(dataDir, 'IncompModels_30');
    consDir   = fullfile(dataDir, 'ConsAGORA');
    outDir    = fullfile(baseDir, sprintf('Gapfilled_fastGapFill_%s_30', mode));
    listMat   = fullfile(baseDir, sprintf('remaining_fgf_%s.mat', mode));

    S_list = load(listMat, 'remFiles', 'remOrigIdx');
    remFiles   = S_list.remFiles;
    remOrigIdx = S_list.remOrigIdx;
    nRem = numel(remFiles);

    myIndices = workerId:numWorkers:nRem;
    myIndices = fliplr(myIndices); % reverse order to avoid overlapping active forward cursor
    if isempty(myIndices)
        fprintf('Worker %d/%d [%s]: 0 assigned models.\n', workerId, numWorkers, mode);
        return;
    end

    S_u = load(fullfile(dataDir, 'AGORAmodel.mat'), 'ConsUmodel');
    ConsUmodel = S_u.ConsUmodel;
    tol = 1e-5;

    isWeighted = strcmpi(mode, 'weighted');
    if isWeighted
        Wdata = load(fullfile(dataDir, 'clean_weights_2tier.mat'), 'W_clean');
        W_clean = Wdata.W_clean;
        clear Wdata;
    else
        W_clean = [];
    end

    wStruct = struct('MetabolicRxns', 1.0, 'ExchangeRxns', 1.0, 'TransportRxns', 1.0);
    pidTag = num2str(feature('getpid'));

    fprintf('=== finish_remaining_fgf [%s] Worker %d/%d: %d models assigned ===\n', ...
        mode, workerId, numWorkers, numel(myIndices));

    for k = 1:numel(myIndices)
        pos = myIndices(k);
        mFile = remFiles{pos};
        origIdx = remOrigIdx(pos);
        mName = erase(mFile, '.mat');
        outFile = fullfile(outDir, mFile);
        if exist(outFile, 'file'), continue; end

        S_inc = load(fullfile(incompDir, mFile), 'model'); incompM = S_inc.model;
        S_con = load(fullfile(consDir, mFile), 'model');   consM   = S_con.model;

        bioIdx = find(incompM.c);
        if isempty(bioIdx), continue; end
        bioRxnName = incompM.rxns{bioIdx(1)};
        bioR = printRxnFormula(incompM, 'rxnAbbrList', {bioRxnName}, 'printFlag', false);
        [~, Utemp] = evalc('addReaction(ConsUmodel, bioRxnName, ''reactionFormula'', bioR{1}, ''lowerBound'', 0, ''upperBound'', 1000);');
        Utemp.c(:) = 0; Utemp.c(ismember(Utemp.rxns, bioRxnName)) = 1;
        core = find(ismember(Utemp.rxns, incompM.rxns));

        consistMatricesSUX = Utemp;
        consistMatricesSUX.C1 = core;
        consistMatricesSUX.MatrixPart = 2 * ones(numel(Utemp.rxns), 1);
        consistMatricesSUX.MatrixPart(core) = 1;

        wPerRxn = struct('rxns', {{}}, 'weights', {{}});
        if isWeighted
            wCol = W_clean(:, origIdx);
            if numel(Utemp.rxns) > numel(wCol)
                wFull = [wCol; ones(numel(Utemp.rxns) - numel(wCol), 1)];
            else
                wFull = wCol;
            end
            isNonCore = true(numel(Utemp.rxns), 1); isNonCore(core) = false;
            discIdx = find(isNonCore & (wFull < 1.0));
            if ~isempty(discIdx)
                wPerRxn.rxns = Utemp.rxns(discIdx);
                wPerRxn.weights = num2cell(wFull(discIdx));
            end
        end

        statusStr = 'ok';
        tStart = tic;
        cmdOut = evalc('AddedRxns = fastGapFill(consistMatricesSUX, tol, wStruct, wPerRxn);');
        runtime_sec = toc(tStart);
        if contains(cmdOut, 'Error:'), statusStr = 'fastcore_internal_err'; end

        pred = setdiff(AddedRxns.rxns(:), incompM.rxns);
        keepRxns = union(incompM.rxns, pred);
        model = removeRxns(Utemp, setdiff(Utemp.rxns, keepRxns));

        act = setdiff(consM.rxns, incompM.rxns);
        tp = numel(intersect(act, pred));
        fp = numel(setdiff(pred, act));
        fn = numel(setdiff(act, pred));
        prec = tp / max(1, tp + fp);
        rec  = tp / max(1, tp + fn);
        f1   = (prec + rec > 0) * (2 * prec * rec / max(eps, prec + rec));
        jac  = tp / max(1, tp + fp + fn);

        metrics = struct('modelName', mName, 'method', 'fastGapFill', 'mode', mode, ...
            'added_rxns', {pred}, 'runtime_sec', runtime_sec, 'lps', NaN, ...
            'tp', tp, 'fp', fp, 'fn', fn, 'precision', prec, 'recall', rec, ...
            'f1', f1, 'jaccard', jac, 'status', statusStr);

        if ~exist(outFile, 'file')
            tmpFile = fullfile(outDir, sprintf('.tmp_%s_%s.mat', pidTag, mName));
            save(tmpFile, 'model', 'metrics');
            movefile(tmpFile, outFile);
        end
    end
    fprintf('=== Worker %d/%d [%s] DONE ===\n', workerId, numWorkers, mode);
end

function initCobraSafely()
    if ~isempty(getenv('COBRA_INITIALISED')), return; end
    try
        initCobraToolbox(false, 'agent');
    catch ME
        if isempty(strfind(ME.message, 'Too many input arguments')), rethrow(ME); end %#ok<STREMP>
        old = getenv('LD_LIBRARY_PATH');
        cleanup = onCleanup(@() setenv('LD_LIBRARY_PATH', old));
        setenv('LD_LIBRARY_PATH', '');
        initCobraToolbox(false);
        clear cleanup;
    end
    setenv('COBRA_INITIALISED', '1');
end
