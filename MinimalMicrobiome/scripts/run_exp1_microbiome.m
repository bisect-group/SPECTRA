function run_exp1_microbiome(mode, taskId)
% Experiment 1: Minimal Microbiome Benchmark
% Compares SPECTRA minimalMicrobiome (K-binary indicatorGroups MILP + pathwayExclusion),
% SPECTRA minNetLP (IRLS LP), SPECTRA single-pass L1 (runIRLS=false),
% and minMicrobiome (Raghu, Palanikumar & Raman, npj Syst. Biol. Appl. 2024).

if nargin < 1 || isempty(mode); mode = 'smoke'; end
if nargin < 2 || isempty(taskId); taskId = 1; end

q41_init();
resDir = '/scratch/pavan/q_4_1/results';
if ~exist(resDir, 'dir'); mkdir(resDir); end

dietFile = '/scratch/pavan/minmicro/sample_diet.txt';
[dietMet, dietLb] = loadDietFile(dietFile);

if strcmp(mode, 'smoke')
    fprintf('\n=== [SMOKE] 9-species AGORA2 Butyrate Minimal Microbiome ===\n');
    [models, strains, tags] = loadNineSpecies('/scratch/pavan/minmicro/models_agora2');
    row = runOneMicrobiomeCase('AGORA2_9sp', models, strains, tags, dietMet, dietLb, ...
        'but', 3, 0.8, 0.8, 0.99, 1e-4, 300, 3, 10, 5, true);
    disp(struct2table(row, 'AsArray', true));
    save(fullfile(resDir, 'smoke_exp1.mat'), 'row');
    fprintf('=== [SMOKE EXP1 PASSED] ===\n');
    return;
end

if strcmp(mode, 'bench9_task')
    collections = {
        'AGORA1_9sp', '/scratch/pavan/minmicro/models';
        'AGORA2_9sp', '/scratch/pavan/minmicro/models_agora2'
    };
    targets = {
        'but', 'Butyrate',   3;
        'ppa', 'Propionate', 4;
        'ac',  'Acetate',    2;
        'for', 'Formate',    2
    };
    assert(taskId >= 1 && taskId <= 8, 'Invalid bench9_task taskId=%d', taskId);
    cIdx = ceil(taskId / 4);
    tIdx = mod(taskId - 1, 4) + 1;
    colLabel = collections{cIdx, 1};
    colDir   = collections{cIdx, 2};
    [models, strains, tags] = loadNineSpecies(colDir);
    metShort = targets{tIdx, 1};
    metLabel = targets{tIdx, 2};
    fprintf('\n=== [BENCH9 TASK %d/8] %s | Target: %s (%s) ===\n', taskId, colLabel, metLabel, metShort);
    rDefault = runOneMicrobiomeCase([colLabel '_defaultMM'], models, strains, tags, ...
        dietMet, dietLb, metShort, targets{tIdx, 3}, 0.8, 0.8, 0.99, 1e-4, 300, 3, 10, 10, true);
    rDefault.taskId     = taskId;
    rDefault.collection = {colLabel};
    rDefault.targetName = {metLabel};

    rEnumMM = runMinMicrobiomeOnly(models, tags, dietMet, dietLb, metShort, ...
        0.8, 0.8, 0.99, 300, 25, 8, 9, 'no', 1800);
    rDefault.mmEnum_time_s      = rEnumMM.time_s;
    rDefault.mmEnum_minK        = rEnumMM.minK;
    rDefault.mmEnum_nDistinct   = rEnumMM.nDistinctMin;
    rDefault.mmEnum_nTotalSols  = rEnumMM.nTotalSols;
    rDefault.mmEnum_growth      = rEnumMM.bestGrowth;
    rDefault.mmEnum_prod        = rEnumMM.bestProd;
    rDefault.mmEnum_members     = {rEnumMM.bestMembers};

    T = struct2table(rDefault, 'AsArray', true);
    writetable(T, fullfile(resDir, sprintf('exp1_bench9_task_%02d.csv', taskId)));
    save(fullfile(resDir, sprintf('exp1_bench9_task_%02d.mat', taskId)), 'rDefault', 'T');
    fprintf('\n=== Saved exp1_bench9_task_%02d.csv ===\n', taskId);
    return;
end

if strcmp(mode, 'bench9')
    collections = {
        'AGORA1_9sp', '/scratch/pavan/minmicro/models';
        'AGORA2_9sp', '/scratch/pavan/minmicro/models_agora2'
    };
    targets = {
        'but', 'Butyrate',   3;
        'ppa', 'Propionate', 4;
        'ac',  'Acetate',    2;
        'for', 'Formate',    2
    };

    rows = [];
    for cIdx = 1:size(collections, 1)
        colLabel = collections{cIdx, 1};
        colDir   = collections{cIdx, 2};
        [models, strains, tags] = loadNineSpecies(colDir);
        for tIdx = 1:size(targets, 1)
            metShort = targets{tIdx, 1};
            metLabel = targets{tIdx, 2};
            fprintf('\n=== [BENCH9] %s | Target: %s (%s) ===\n', colLabel, metLabel, metShort);
            rDefault = runOneMicrobiomeCase([colLabel '_defaultMM'], models, strains, tags, ...
                dietMet, dietLb, metShort, targets{tIdx, 3}, 0.8, 0.8, 0.99, 1e-4, 300, 3, 10, 10, true);
            rDefault.collection = {colLabel};
            rDefault.targetName = {metLabel};

            rEnumMM = runMinMicrobiomeOnly(models, tags, dietMet, dietLb, metShort, ...
                0.8, 0.8, 0.99, 300, 25, 8, 9, 'yes', 1800);
            rDefault.mmEnum_time_s      = rEnumMM.time_s;
            rDefault.mmEnum_minK        = rEnumMM.minK;
            rDefault.mmEnum_nDistinct   = rEnumMM.nDistinctMin;
            rDefault.mmEnum_nTotalSols  = rEnumMM.nTotalSols;
            rDefault.mmEnum_growth      = rEnumMM.bestGrowth;
            rDefault.mmEnum_prod        = rEnumMM.bestProd;
            rDefault.mmEnum_members     = {rEnumMM.bestMembers};

            rows = [rows; rDefault]; %#ok<AGROW>
        end
    end
    T = struct2table(rows, 'AsArray', true);
    writetable(T, fullfile(resDir, 'exp1_bench9_summary.csv'));
    save(fullfile(resDir, 'exp1_bench9_summary.mat'), 'rows', 'T');
    fprintf('\n=== Saved exp1_bench9_summary.csv (%d rows) ===\n', height(T));
    return;
end

if strcmp(mode, 'scale_task')
    hcomDir = '/scratch/pavan/spectra/hCOM_community/RandomDeletion_AGORA/hcomAGORA_models';
    files   = dir(fullfile(hcomDir, '*.mat'));
    allNames = sort(erase({files.name}', '.mat'));
    assert(numel(allNames) == 93, 'Expected 93 hCom AGORA2 models, found %d', numel(allNames));

    sizes = [9, 18, 30, 50, 75];
    cfgList = struct('K', {}, 'draw', {}, 'seed', {});
    for sIdx = 1:numel(sizes)
        for dIdx = 1:3
            cfgList(end+1) = struct('K', sizes(sIdx), 'draw', dIdx, ...
                'seed', 1000 * sizes(sIdx) + dIdx); %#ok<AGROW>
        end
    end
    cfgList(end+1) = struct('K', 93, 'draw', 1, 'seed', 93001);
    assert(taskId >= 1 && taskId <= numel(cfgList), 'Invalid taskId=%d', taskId);

    cfg = cfgList(taskId);
    K   = cfg.K;

    butyrateProducers = allNames(contains(allNames, ...
        {'Faecalibacterium', 'Eubacterium', 'Anaerostipes', 'Roseburia', 'Coprococcus', 'Subdoligranulum'}));
    otherPool = setdiff(allNames, butyrateProducers, 'stable');

    rng(cfg.seed, 'twister');
    if K == 93
        chosen = allNames;
    else
        nBut = min(max(2, round(0.15 * K)), numel(butyrateProducers));
        pickBut = butyrateProducers(randperm(numel(butyrateProducers), nBut));
        pickOth = otherPool(randperm(numel(otherPool), K - nBut));
        chosen  = sort([pickBut(:); pickOth(:)]);
    end

    models  = cell(K, 1);
    tags    = cell(K, 1);
    for k = 1:K
        S = load(fullfile(hcomDir, [chosen{k} '.mat']), 'model');
        models{k} = S.model;
        tags{k}   = sprintf('sp%02d', k);
    end

    outCsv = fullfile(resDir, sprintf('exp1_scale_task_%02d.csv', taskId));
    if exist(outCsv, 'file')
        fprintf('=== Scale Task %d CSV already exists; keeping first-completed result ===\n', taskId);
        return;
    end
    fprintf('\n=== [SCALE TASK %d/16] K=%d, draw=%d, seed=%d ===\n', ...
        taskId, K, cfg.draw, cfg.seed);
    doFullMetCalc = (K <= 9);
    row = runOneMicrobiomeCase(sprintf('hCom_K%02d_d%d', K, cfg.draw), ...
        models, chosen, tags, dietMet, dietLb, 'but', 3, 0.8, 0.8, 0.99, ...
        1e-4, 300, 3, 10, 5, doFullMetCalc);
    row.taskId = taskId;
    row.K      = K;
    row.draw   = cfg.draw;
    row.seed   = cfg.seed;

    if exist(outCsv, 'file')
        fprintf('=== Scale Task %d CSV completed concurrently; keeping first-completed result ===\n', taskId);
        return;
    end
    T = struct2table(row, 'AsArray', true);
    writetable(T, outCsv);
    save(fullfile(resDir, sprintf('exp1_scale_task_%02d.mat', taskId)), 'row', 'chosen', 'tags');
    fprintf('=== Completed Scale Task %d (K=%d) ===\n', taskId, K);
    return;
end

error('Unknown mode: %s', mode);
end

function row = runOneMicrobiomeCase(caseId, models, strains, tags, dietMet, dietLb, ...
    metShort, ~, grFrac, prodFrac, grOptFrac, tol, solveTime, mmIter, mmMaxMILP, nEnumSpectra, doMMMetCalc)

K = numel(models);
prodSpectra = sprintf('EX_%s[u]', metShort);

tB = tic;
comm = buildCommunityModel(models, tags, 'couple', true, ...
    'couplingFactor', 1000, 'couplingThreshold', 0.01, 'check', false);
m = comm.model;
m.lb(findRxnIDs(m, comm.communityExchanges)) = 0;
nMatchedDiet = 0;
for d = 1:numel(dietMet)
    at = findRxnIDs(m, sprintf('EX_%s[u]', dietMet{d}));
    if at > 0
        m.lb(at) = dietLb(d);
        nMatchedDiet = nMatchedDiet + 1;
    end
end
comm.model = m;
buildSpectra_s = toc(tB);

tS = tic;
resSpec = minimalMicrobiome(comm, 'products', {prodSpectra}, ...
    'growthFraction', grFrac, 'productFraction', prodFrac, ...
    'growthOptimumFraction', grOptFrac, 'tol', tol, ...
    'solveTime', solveTime, 'seed', 1);
spectra_time_s = toc(tS);

specStrains = strains(ismember(tags, resSpec.present));

tE = tic;
enumRes = enumerateSpectraConsortia(comm, prodSpectra, resSpec.requiredGrowth, ...
    resSpec.requiredProduction, tol, solveTime, nEnumSpectra);
spectraEnum_time_s = toc(tE);

lpIRLS  = runSpectraLPVariant(comm, prodSpectra, resSpec.requiredGrowth, ...
    resSpec.requiredProduction, tol, true);
lpPass0 = runSpectraLPVariant(comm, prodSpectra, resSpec.requiredGrowth, ...
    resSpec.requiredProduction, tol, false);

mmRuns = min(K, 3);
if K <= 9
    mmRuns = K;
end
mmCore = runMinMicrobiomeOnly(models, tags, dietMet, dietLb, metShort, ...
    grFrac, prodFrac, grOptFrac, solveTime, mmIter, mmMaxMILP, mmRuns, 'no', 1800);

mmFullTime_s = NaN;
if doMMMetCalc
    mmFull = runMinMicrobiomeOnly(models, tags, dietMet, dietLb, metShort, ...
        grFrac, prodFrac, grOptFrac, solveTime, mmIter, mmMaxMILP, mmRuns, 'yes', 1800);
    mmFullTime_s = mmFull.time_s;
end

fprintf(['  Full comm (%d rxns, %d mets): G_max=%.4f (MM: %.4f), P_max=%.4f (MM: %.4f)\n' ...
         '  SPECTRA MILP:   %d/%d species in %.2fs (growth=%.4f, prod=%.4f)\n' ...
         '  SPECTRA Enum:   %d distinct min-K=%d consortia (of %d total) in %.2fs\n' ...
         '  SPECTRA LP-IRLS:%d/%d species in %.2fs (growth=%.4f, prod=%.4f, feasible=%d)\n' ...
         '  SPECTRA LP-L1:  %d/%d species in %.2fs (growth=%.4f, prod=%.4f, feasible=%d)\n' ...
         '  minMicrobiome:  %d/%d species in %.2fs core [%.2fs w/met_calc] (distinct min=%d, growth=%.4f, prod=%.4f)\n'], ...
    numel(comm.model.rxns), numel(comm.model.mets), ...
    resSpec.fullGrowth, mmCore.fullGrowth, resSpec.fullProduction, mmCore.fullProd, ...
    numel(resSpec.present), K, spectra_time_s, resSpec.growth, resSpec.production, ...
    enumRes.nMinSize, enumRes.minK, enumRes.nFound, spectraEnum_time_s, ...
    lpIRLS.K, K, lpIRLS.time_s, lpIRLS.growth, lpIRLS.prod, lpIRLS.meetsReq, ...
    lpPass0.K, K, lpPass0.time_s, lpPass0.growth, lpPass0.prod, lpPass0.meetsReq, ...
    mmCore.minK, K, mmCore.time_s, mmFullTime_s, mmCore.nDistinctMin, mmCore.bestGrowth, mmCore.bestProd);

row = struct();
row.caseId             = {caseId};
row.targetMet          = {metShort};
row.nSpecies           = K;
row.nRxns              = numel(comm.model.rxns);
row.nMets              = numel(comm.model.mets);
row.nDietMatched       = nMatchedDiet;
row.fullGrowth         = resSpec.fullGrowth;
row.fullProd           = resSpec.fullProduction;
row.reqGrowth          = resSpec.requiredGrowth;
row.reqProd            = resSpec.requiredProduction;
row.mm_fullGrowth      = mmCore.fullGrowth;
row.mm_fullProd        = mmCore.fullProd;

row.buildSpectra_s     = buildSpectra_s;
row.spectraMILP_time_s = spectra_time_s;
row.spectraMILP_minK   = numel(resSpec.present);
row.spectraMILP_growth = resSpec.growth;
row.spectraMILP_prod   = resSpec.production;
row.spectraMILP_tags   = {strjoin(sort(resSpec.present)', ';')};
row.spectraMILP_strains= {strjoin(sort(specStrains)', ';')};

row.spectraEnum_time_s = spectraEnum_time_s;
row.spectraEnum_nAsked = nEnumSpectra;
row.spectraEnum_nFound = enumRes.nFound;
row.spectraEnum_nMinK  = enumRes.nMinSize;
row.spectraEnum_sizes  = {mat2str(enumRes.sizes(:)')};
row.spectraEnum_sets   = {strjoin(enumRes.setStrings, ' | ')};

row.spectraIRLS_time_s = lpIRLS.time_s;
row.spectraIRLS_K      = lpIRLS.K;
row.spectraIRLS_nLPs   = lpIRLS.nLPs;
row.spectraIRLS_growth = lpIRLS.growth;
row.spectraIRLS_prod   = lpIRLS.prod;
row.spectraIRLS_ok     = lpIRLS.meetsReq;

row.spectraL1_time_s   = lpPass0.time_s;
row.spectraL1_K        = lpPass0.K;
row.spectraL1_growth   = lpPass0.growth;
row.spectraL1_prod     = lpPass0.prod;
row.spectraL1_ok       = lpPass0.meetsReq;

row.mm_build_s         = mmCore.build_s;
row.mm_core_time_s     = mmCore.time_s;
row.mm_full_time_s     = mmFullTime_s;
row.mm_minK            = mmCore.minK;
row.mm_nDistinctMin    = mmCore.nDistinctMin;
row.mm_nTotalSols      = mmCore.nTotalSols;
row.mm_growth          = mmCore.bestGrowth;
row.mm_prod            = mmCore.bestProd;
row.mm_ok              = mmCore.meetsReq;
row.mm_tags            = {mmCore.bestMembers};
end

function out = enumerateSpectraConsortia(comm, prodRxn, reqGrowth, reqProd, tol, solveTime, nSolMax)
anchors   = comm.biomassReactions(:);
organisms = comm.organisms(:);
K         = numel(organisms);
model     = comm.model;

constrained = addCOBRAConstraints(model, anchors, reqGrowth, ...
    'c', ones(1, K), 'dsense', 'G', 'ConstraintID', 'spectraCommunityGrowth');
if reqProd > 0
    constrained = addCOBRAConstraints(constrained, {prodRxn}, reqProd, ...
        'c', 1, 'dsense', 'G', 'ConstraintID', 'spectraCommunityProduction');
end

n = numel(constrained.rxns);
anchorIdx = findRxnIDs(constrained, anchors);
groups = num2cell(anchorIdx(:));

sol0 = optimizeCbModel(changeObjective(constrained, anchors));
x0 = [];
if sol0.stat == 1
    x0 = sol0.x;
end

prevSols   = {};
sizes      = [];
setStrings = {};
for s = 1:nSolMax
    [~, ~, stat, selected] = minNet(constrained, zeros(n, 1), ones(K, 1), ...
        tol, 1, 'minNetMILP', solveTime, x0, prevSols, groups, tol * 1e-7, 1e-9, true);
    if (stat ~= 1 && stat ~= 3) || isempty(selected)
        break;
    end
    present = organisms(selected);
    [gVal, pVal] = evaluateSubset(comm, present, prodRxn, reqGrowth);
    if gVal >= reqGrowth * (1 - 1e-5) && pVal >= reqProd * (1 - 1e-5)
        sizes(end+1, 1)    = numel(present); %#ok<AGROW>
        setStrings{end+1}  = strjoin(sort(present)', '+'); %#ok<AGROW>
    end
    prevSols = [prevSols; {find(selected)}]; %#ok<AGROW>
end

out = struct();
out.nFound = numel(sizes);
if isempty(sizes)
    out.minK     = NaN;
    out.nMinSize = 0;
else
    out.minK     = min(sizes);
    out.nMinSize = sum(sizes == out.minK);
end
out.sizes      = sizes;
out.setStrings = setStrings;
end

function out = runSpectraLPVariant(comm, prodRxn, reqGrowth, reqProd, tol, runIRLS)
anchors   = comm.biomassReactions(:);
organisms = comm.organisms(:);
K         = numel(organisms);
model     = comm.model;

constrained = addCOBRAConstraints(model, anchors, reqGrowth, ...
    'c', ones(1, K), 'dsense', 'G', 'ConstraintID', 'spectraCommunityGrowth');
if reqProd > 0
    constrained = addCOBRAConstraints(constrained, {prodRxn}, reqProd, ...
        'c', 1, 'dsense', 'G', 'ConstraintID', 'spectraCommunityProduction');
end

n = numel(constrained.rxns);
anchorIdx = findRxnIDs(constrained, anchors);
w = zeros(n, 1);
w(anchorIdx) = 1;

t0 = tic;
[reacInd, x, stat, ~, nLPs] = minNet(constrained, zeros(n, 1), w, tol, 1, ...
    'minNetLP', [], [], {}, {}, tol * 1e-7, 1e-9, true, runIRLS);
elapsed = toc(t0);

if stat ~= 1 || isempty(x)
    out = struct('time_s', elapsed, 'K', NaN, 'nLPs', nLPs, ...
        'growth', 0, 'prod', 0, 'meetsReq', false);
    return;
end

activeMask = reacInd(anchorIdx) & (abs(x(anchorIdx)) >= 1e-7);
present = organisms(activeMask);
if isempty(present)
    out = struct('time_s', elapsed, 'K', 0, 'nLPs', nLPs, ...
        'growth', 0, 'prod', 0, 'meetsReq', false);
    return;
end
[gVal, pVal] = evaluateSubset(comm, present, prodRxn, reqGrowth);
ok = (gVal >= reqGrowth * (1 - 1e-5)) && (pVal >= reqProd * (1 - 1e-5));
out = struct('time_s', elapsed, 'K', numel(present), 'nLPs', nLPs, ...
    'growth', gVal, 'prod', pVal, 'meetsReq', ok);
end

function out = runMinMicrobiomeOnly(models, tags, dietMet, dietLb, metShort, ...
    grFrac, prodFrac, grOptFrac, milpTimeLim, iterCount, maxMILP, milpRuns, metCalcStr, timeBudget)

K = numel(models);
modelCell = cell(K, 1);
spBm      = cell(K, 1);
for k = 1:K
    mk = models{k};
    mk.modelID = tags{k};
    bmIdx = find(mk.c ~= 0, 1);
    bmName = mk.rxns{bmIdx};
    otherBm = find(strncmp(mk.rxns, 'biomass', 7));
    otherBm = setdiff(otherBm, bmIdx);
    for j = reshape(otherBm, 1, [])
        mk.rxns{j} = ['rxn_' mk.rxns{j}];
    end
    if ~strncmp(bmName, 'biomass', 7)
        bmName = ['biomass_' bmName];
        mk.rxns{bmIdx} = bmName;
    end
    modelCell{k} = mk;
    spBm{k}      = bmName;
end

tB = tic;
optsCC = struct();
optsCC.spBm     = spBm;
optsCC.spATPM   = [];
optsCC.sepUtEx  = false;
optsCC.addExRxns= true;
optsCC.couple   = false;
optsCC.check    = false;
optsCC.verbFlag = false;
[modelCom, ~, ~] = createCommModel(modelCell, optsCC);
modelCom.modelID = tags(:);

isComEx = startsWith(modelCom.rxns, 'EX_') & endsWith(modelCom.rxns, '(u)');
modelCom.lb(isComEx) = 0;
modelCom.ub(isComEx) = 1000;
isOrgEx = startsWith(modelCom.rxns, 'EX_') & contains(modelCom.rxns, '_org');
modelCom.lb(isOrgEx) = -1000;
modelCom.ub(isOrgEx) = 1000;
for d = 1:numel(dietMet)
    at = findRxnIDs(modelCom, sprintf('EX_%s(u)', dietMet{d}));
    if at > 0
        modelCom.lb(at) = dietLb(d);
    end
end
build_s = toc(tB);

targetEx = sprintf('EX_%s(u)', metShort);
mmOpts = struct();
mmOpts.gr_frac               = grFrac;
mmOpts.scfa_frac             = prodFrac;
mmOpts.gr_opt_frac           = grOptFrac;
mmOpts.c                     = 1000;
mmOpts.u                     = 0.01;
mmOpts.met_names             = {targetEx; targetEx; targetEx};
mmOpts.constraint            = 2;
mmOpts.maxMILP               = maxMILP;
mmOpts.iter                  = iterCount;
mmOpts.MILP_runs             = milpRuns;
mmOpts.met_calc_minMicrobiome= metCalcStr;
mmOpts.time_budget           = timeBudget;

changeCobraSolverParams('MILP', 'timeLimit', milpTimeLim);
rng(1, 'twister');
tM = tic;
try
    [solPert, suppOut] = evalc_minMicrobiome(modelCom, mmOpts);
catch ME
    fprintf('  [minMicrobiome error after %.1fs: %s]\n', toc(tM), ME.message);
    solPert = {};
    suppOut = struct();
end
elapsed = toc(tM);

out = struct();
out.build_s    = build_s;
out.time_s     = elapsed;
out.fullGrowth = getFieldOr(suppOut, 'gr_max', NaN);
out.fullProd   = getFieldOr(suppOut, 'max_scfa', NaN);

if isempty(solPert) || all(cellfun(@isempty, solPert))
    out.minK         = NaN;
    out.nDistinctMin = 0;
    out.nTotalSols   = 0;
    out.bestGrowth   = 0;
    out.bestProd     = 0;
    out.meetsReq     = false;
    out.bestMembers  = '';
    return;
end

commVerify = buildCommunityModel(models, tags, 'couple', true, ...
    'couplingFactor', 1000, 'couplingThreshold', 0.01, 'check', false);
mV = commVerify.model;
mV.lb(findRxnIDs(mV, commVerify.communityExchanges)) = 0;
for d = 1:numel(dietMet)
    at = findRxnIDs(mV, sprintf('EX_%s[u]', dietMet{d}));
    if at > 0; mV.lb(at) = dietLb(d); end
end
commVerify.model = mV;

nSols = numel(solPert);
solSizes = zeros(nSols, 1);
solSigs  = cell(nSols, 1);
solSets  = cell(nSols, 1);
for s = 1:nSols
    presentTags = tags(logical(solPert{s}.int(:) >= 0.5));
    solSizes(s) = numel(presentTags);
    solSets{s}  = presentTags(:);
    solSigs{s}  = strjoin(sort(presentTags)', '+');
end

minK = min(solSizes);
minMask = (solSizes == minK);
[~, uniqIdx] = unique(solSigs(minMask), 'stable');
minCandidates = solSets(minMask);
minCandidates = minCandidates(uniqIdx);

reqG = grFrac * out.fullGrowth;
reqP = prodFrac * out.fullProd;
bestG = 0; bestP = -1; bestMembers = '';
for c = 1:numel(minCandidates)
    [gVal, pVal] = evaluateSubset(commVerify, minCandidates{c}, sprintf('EX_%s[u]', metShort), reqG);
    if pVal > bestP
        bestG = gVal;
        bestP = pVal;
        bestMembers = strjoin(sort(minCandidates{c})', ';');
    end
end

out.minK         = minK;
out.nDistinctMin = numel(minCandidates);
out.nTotalSols   = numel(unique(solSigs));
out.bestGrowth   = bestG;
out.bestProd     = bestP;
out.meetsReq     = (bestG >= reqG * (1 - 1e-4)) && (bestP >= reqP * (1 - 1e-4));
out.bestMembers  = bestMembers;
end

function [solPert, suppOut] = evalc_minMicrobiome(modelCom, mmOpts)
[~, solPert, suppOut] = evalc('minMicrobiome(modelCom, mmOpts)');
end

function val = getFieldOr(s, fname, def)
if isstruct(s) && isfield(s, fname) && ~isempty(s.(fname))
    val = s.(fname)(1);
else
    val = def;
end
end

function [growth, prod] = evaluateSubset(comm, present, prodRxn, reqGrowth)
sub = communitySubset(comm, present);
kept = sub.biomassReactions(:);
solG = optimizeCbModel(changeObjective(sub.model, kept));
growth = 0;
if solG.stat == 1
    growth = solG.f;
end
prod = 0;
if ismember(prodRxn, sub.model.rxns)
    chk = addCOBRAConstraints(sub.model, kept, reqGrowth, ...
        'c', ones(1, numel(kept)), 'dsense', 'G', 'ConstraintID', 'chkG');
    solP = optimizeCbModel(changeObjective(chk, prodRxn), 'max');
    if solP.stat == 1
        prod = solP.f;
    end
end
end

function [models, strains, tags] = loadNineSpecies(modelDir)
strains = {
    'Bacteroides_thetaiotaomicron_VPI_5482'
    'Bifidobacterium_adolescentis_ATCC_15703'
    'Enterococcus_faecalis_V583'
    'Escherichia_coli_SE11'
    'Eubacterium_rectale_ATCC_33656'
    'Faecalibacterium_prausnitzii_A2_165'
    'Klebsiella_pneumoniae_pneumoniae_MGH78578'
    'Lactobacillus_casei_ATCC_334'
    'Streptococcus_thermophilus_LMG_18311'
};
tags = {'Bthe'; 'Badl'; 'Efae'; 'Ecol'; 'Erec'; 'Fpra'; 'Kpne'; 'Lcas'; 'Sthe'};
models = cell(numel(strains), 1);
for k = 1:numel(strains)
    S = load(fullfile(modelDir, [strains{k} '.mat']));
    fn = fieldnames(S);
    models{k} = S.(fn{1});
end
end

function [dietMet, dietLb] = loadDietFile(dietFile)
raw = readlines(dietFile);
raw = raw(strlength(strtrim(raw)) > 0);
dietMet = cell(numel(raw), 1);
dietLb  = zeros(numel(raw), 1);
for k = 1:numel(raw)
    parts = split(strtrim(raw(k)));
    dietMet{k} = erase(erase(char(parts(1)), 'EX_'), '(e)');
    dietLb(k)  = -abs(str2double(parts(2)));
end
end
