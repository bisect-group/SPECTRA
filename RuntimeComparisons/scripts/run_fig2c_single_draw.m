function run_fig2c_single_draw(taskLinearIdx)
% run_fig2c_single_draw  Runs all 5 CC arms x 3 timing repeats + targeted FVA
% for a single (sizeIdx, draw) pair so all 30 instances complete in ~25 min in parallel.
% taskLinearIdx in 1..20 maps to sizeIdx = 1..10, draw = 2..3.

fig2_init_env(true);

sizeIdx = mod(taskLinearIdx - 1, 10) + 1;
draw    = floor((taskLinearIdx - 1) / 10) + 2; % draw in {2, 3}

sizes    = 1000:1000:10000;
nKeep    = sizes(sizeIdx);
baseSeed = 20260101;
eps_     = 1e-4;
nReps    = 3;

rng(60260000 + 1000 * sizeIdx + 100 * draw, 'twister');

S = load('/scratch/pavan/FASTERCC_comparison/base/consRecon3D.mat');
base = S.consRecon3D;

outDir = '/scratch/pavan/fig2_v2_paper/results_cc_draws';
if ~exist(outDir, 'dir'), mkdir(outDir); end
csvPath = fullfile(outDir, sprintf('cc_size_%05d_d%d.csv', nKeep, draw));

sRun = rng;
seed = baseSeed + 1000 * nKeep + draw;
rng(seed, 'twister');
keep = sort(randsample(numel(base.rxns), nKeep));
rng(sRun);

drop  = setdiff((1:numel(base.rxns))', keep);
model = removeRxns(base, base.rxns(drop));
n     = numel(model.rxns);

fprintf('\n=== Fig2c Single-Draw size=%d | draw=%d | seed=%d ===\n', nKeep, draw, seed);

arms     = {'spectracc', 'spectracc_1e9', 'fastercc_r0', 'fastcc', 'swiftcc'};
armTimes = nan(numel(arms), nReps);
armLPs   = nan(numel(arms), nReps);
armNCons = nan(numel(arms), nReps);
armFeas  = false(n, numel(arms));
armErrs  = repmat({''}, numel(arms), 1);

for a = 1:numel(arms)
    arm = arms{a};
    for rp = 1:nReps
        try
            for att = 1:8
                try
                    changeCobraSolverParams('LP', 'feasTol', 1e-6);
                    changeCobraSolverParams('LP', 'optTol',  1e-6);
                    switch arm
                        case 'spectracc'
                            tic;
                            [cons, lps] = spectraCC(model, eps_, 'stoichiometry', [], [], false, 'default');
                            t = toc;
                        case 'spectracc_1e9'
                            tic;
                            [cons, lps] = spectraCC(model, eps_);
                            t = toc;
                        case 'fastercc_r0'
                            tic;
                            [A, ~, nLP] = fasterCC(model, eps_, 0, 0);
                            t = toc;
                            cons = A(:);
                            if isstruct(nLP), lps = nLP.total; else, lps = nLP; end
                        case 'fastcc'
                            tic;
                            [cons, ~, ~, lps] = fastcc(model, eps_, 0);
                            t = toc;
                        case 'swiftcc'
                            rev = model.lb < 0;
                            tic;
                            sc = swiftcc(model.S, rev, 'gurobi');
                            t = toc;
                            cons = sc(:);
                            lps = 1;
                    end
                    break;
                catch ME_in
                    if att < 8 && (contains(ME_in.message, '10009') || contains(lower(ME_in.message), 'license'))
                        pause(5 * att);
                    else
                        rethrow(ME_in);
                    end
                end
            end
            armTimes(a, rp) = t;
            armLPs(a, rp)   = lps;
            armNCons(a, rp) = numel(cons);
            if rp == 1
                armFeas(cons, a) = true;
            end
        catch ME
            armErrs{a} = strrep(strrep(ME.message, ',', ';'), newline, ' ');
            fprintf(2, '  %-15s d=%d r=%d FAILED: %s\n', arm, draw, rp, armErrs{a});
            break;
        end
    end
    if isempty(armErrs{a})
        fprintf('  %-15s mean=%.3f s | LPs=%.1f | |cons|=%d\n', ...
            arm, mean(armTimes(a,:)), mean(armLPs(a,:)), armNCons(a,1));
    end
end

ranMask  = cellfun(@isempty, armErrs);
refCol   = find(ranMask, 1);
disagree = find(any(armFeas(:, ranMask) ~= armFeas(:, refCol), 2));
over1e6  = zeros(numel(arms), 1);
under1e6 = zeros(numel(arms), 1);
over1e9  = zeros(numel(arms), 1);
under1e9 = zeros(numel(arms), 1);

if ~isempty(disagree)
    fva6 = run_fva_sub(model, disagree, eps_, 1e-6);
    fva9 = run_fva_sub(model, disagree, eps_, 1e-9);
    for a = 1:numel(arms)
        if ~isempty(armErrs{a}), continue; end
        pred = armFeas(disagree, a);
        over1e6(a)  = sum(pred & ~fva6);
        under1e6(a) = sum(~pred & fva6);
        over1e9(a)  = sum(pred & ~fva9);
        under1e9(a) = sum(~pred & fva9);
    end
end

fid = fopen(csvPath, 'w');
fprintf(fid, 'nRxns,draw,rep,arm,runtimeSec,nLPs,nConsistent,overclaim_1e6,underclaim_1e6,overclaim_1e9,underclaim_1e9,error\n');
for a = 1:numel(arms)
    for rp = 1:nReps
        fprintf(fid, '%d,%d,%d,%s,%.6f,%g,%g,%d,%d,%d,%d,%s\n', ...
            nKeep, draw, rp, arms{a}, armTimes(a, rp), armLPs(a, rp), armNCons(a, rp), ...
            over1e6(a), under1e6(a), over1e9(a), under1e9(a), armErrs{a});
    end
end
fclose(fid);
fprintf('=== Saved %s ===\n', csvPath);
end

function feas = run_fva_sub(model, idxList, eps_, tolVal)
k = numel(idxList);
feas = false(k, 1);
LP = struct('A', model.S, 'b', zeros(size(model.S, 1), 1), ...
    'csense', repmat('E', size(model.S, 1), 1), ...
    'lb', full(double(model.lb(:))), 'ub', full(double(model.ub(:))), ...
    'c', zeros(numel(model.rxns), 1), 'osense', 1);
for i = 1:k
    r = idxList(i);
    c = zeros(numel(model.rxns), 1);
    c(r) = 1;
    LP.c = c;
    LP.osense = -1;
    sMax = solveCobraLP(LP, 'feasTol', tolVal, 'optTol', tolVal);
    maxV = 0;
    if sMax.stat == 1 && ~isempty(sMax.full), maxV = sMax.full(r); end
    LP.osense = 1;
    sMin = solveCobraLP(LP, 'feasTol', tolVal, 'optTol', tolVal);
    minV = 0;
    if sMin.stat == 1 && ~isempty(sMin.full), minV = sMin.full(r); end
    feas(i) = (maxV >= eps_) || (minV <= -eps_);
end
end
