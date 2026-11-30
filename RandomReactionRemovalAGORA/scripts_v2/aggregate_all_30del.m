function aggregate_all_30del()
% Aggregate all 6 runs on AGORA2 30% random reaction removal on fir:
%   1. fastGapFill unweighted (N=7,302)
%   2. fastGapFill CLEAN-weighted (N=6,488)
%   3. minNetLP unweighted (N=7,302)
%   4. minNetLP CLEAN-weighted (N=6,488)
%   5. minNetMILP unweighted (N=7,302)
%   6. minNetMILP CLEAN-weighted (N=6,488)
% Computes exact TP, FP, FN, Precision, Recall, F1, Jaccard against ConsAGORA
% and writes per-run summary CSVs + unified .mat file.

    baseDir   = fullfile(getenv('HOME'), 'scratch', 'q_4_2');
    dataDir   = fullfile(baseDir, 'data');
    incompDir = fullfile(dataDir, 'IncompModels_30');
    consDir   = fullfile(dataDir, 'ConsAGORA');
    resDir    = fullfile(baseDir, 'results_30del');
    if ~exist(resDir, 'dir'), mkdir(resDir); end

    runs = {
        'fastGapFill', 'unweighted', 'Gapfilled_fastGapFill_unweighted_30';
        'fastGapFill', 'weighted',   'Gapfilled_fastGapFill_weighted_30';
        'minNetLP',    'unweighted', 'Gapfilled_minNetLP_unweighted_30';
        'minNetLP',    'weighted',   'Gapfilled_minNetLP_weighted_30';
        'minNetMILP',  'unweighted', 'Gapfilled_minNetMILP_unweighted_30';
        'minNetMILP',  'weighted',   'Gapfilled_minNetMILP_weighted_30'
    };

    allTables = struct();
    for r = 1:size(runs, 1)
        method = runs{r, 1};
        mode   = runs{r, 2};
        folder = runs{r, 3};
        outDir = fullfile(baseDir, folder);
        d = dir(fullfile(outDir, '*.mat'));
        files = sort({d.name}');
        n = numel(files);
        fprintf('=== Aggregating [%s | %s]: %d files ===\n', method, mode, n);

        modelNames  = cell(n, 1);
        runtime_sec = nan(n, 1);
        lps         = nan(n, 1);
        n_added     = nan(n, 1);
        tp = nan(n, 1); fp = nan(n, 1); fn = nan(n, 1);
        prec = nan(n, 1); rec = nan(n, 1); f1 = nan(n, 1); jac = nan(n, 1);
        statusList  = cell(n, 1);

        for i = 1:n
            R = load(fullfile(outDir, files{i}), 'metrics');
            M = R.metrics;
            modelNames{i}  = M.modelName;
            runtime_sec(i) = M.runtime_sec;
            if isfield(M, 'lps'), lps(i) = M.lps; end
            pred = M.added_rxns(:);
            n_added(i) = numel(pred);
            statusList{i} = M.status;

            if isnan(M.tp)
                S_inc = load(fullfile(incompDir, files{i}), 'model');
                S_con = load(fullfile(consDir, files{i}), 'model');
                act   = setdiff(S_con.model.rxns, S_inc.model.rxns);
                tp(i) = numel(intersect(act, pred));
                fp(i) = numel(setdiff(pred, act));
                fn(i) = numel(setdiff(act, pred));
                prec(i) = tp(i) / max(1, tp(i) + fp(i));
                rec(i)  = tp(i) / max(1, tp(i) + fn(i));
                if (prec(i) + rec(i)) > 0
                    f1(i) = 2 * prec(i) * rec(i) / (prec(i) + rec(i));
                else
                    f1(i) = 0;
                end
                jac(i) = tp(i) / max(1, tp(i) + fp(i) + fn(i));
            else
                tp(i) = M.tp; fp(i) = M.fp; fn(i) = M.fn;
                prec(i) = M.precision; rec(i) = M.recall;
                f1(i) = M.f1; jac(i) = M.jaccard;
            end
        end

        T = table(modelNames, runtime_sec, lps, n_added, tp, fp, fn, prec, rec, f1, jac, statusList, ...
            'VariableNames', {'model','runtime_sec','lps','n_added','tp','fp','fn','precision','recall','f1','jaccard','status'});
        key = sprintf('%s_%s', method, mode);
        csvOut = fullfile(resDir, sprintf('summary_%s_30.csv', key));
        writetable(T, csvOut);
        allTables.(key) = T;

        fprintf('  [%s] N=%d | Jac=%.4f+-%.4f | F1=%.4f+-%.4f | Prec=%.4f+-%.4f | Rec=%.4f+-%.4f | t=%.2f+-%.2fs (med %.2fs)\n', ...
            key, n, mean(jac,'omitnan'), std(jac,'omitnan'), mean(f1,'omitnan'), std(f1,'omitnan'), ...
            mean(prec,'omitnan'), std(prec,'omitnan'), mean(rec,'omitnan'), std(rec,'omitnan'), ...
            mean(runtime_sec,'omitnan'), std(runtime_sec,'omitnan'), median(runtime_sec,'omitnan'));
    end

    save(fullfile(resDir, 'summary_all_6_runs_30.mat'), 'allTables');
    fprintf('Saved all summaries to %s\n', resDir);
end
