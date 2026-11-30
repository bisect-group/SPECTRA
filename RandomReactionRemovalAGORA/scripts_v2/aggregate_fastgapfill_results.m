function aggregate_fastgapfill_results()
% Aggregate unweighted (N=7,302) and CLEAN-weighted (N=6,488) fastGapFill 30%-deletion
% results against ConsAGORA and IncompModels_30 on fir.

    baseDir   = fullfile(getenv('HOME'), 'scratch', 'q_4_2');
    dataDir   = fullfile(baseDir, 'data');
    incompDir = fullfile(dataDir, 'IncompModels_30');
    consDir   = fullfile(dataDir, 'ConsAGORA');

    for mCell = {'unweighted', 'weighted'}
        mode = mCell{1};
        outDir = fullfile(baseDir, sprintf('Gapfilled_fastGapFill_%s_30', mode));
        d = dir(fullfile(outDir, '*.mat'));
        files = sort({d.name}');
        n = numel(files);
        fprintf('Aggregating [%s]: %d completed .mat files\n', mode, n);

        modelNames = cell(n, 1);
        runtime_sec = nan(n, 1);
        tp = nan(n, 1); fp = nan(n, 1); fn = nan(n, 1);
        prec = nan(n, 1); rec = nan(n, 1); f1 = nan(n, 1); jac = nan(n, 1);
        statusList = cell(n, 1);

        for i = 1:n
            R = load(fullfile(outDir, files{i}));
            modelNames{i} = R.modelName;
            runtime_sec(i) = R.runtime_sec;
            statusList{i} = R.status;

            if isnan(R.tp)
                S_inc = load(fullfile(incompDir, files{i}), 'model');
                S_con = load(fullfile(consDir, files{i}), 'model');
                pred = R.added_rxns(:);
                act  = setdiff(S_con.model.rxns, S_inc.model.rxns);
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
                tp(i) = R.tp; fp(i) = R.fp; fn(i) = R.fn;
                prec(i) = R.precision; rec(i) = R.recall;
                f1(i) = R.f1; jac(i) = R.jaccard;
            end
        end

        T = table(modelNames, runtime_sec, tp, fp, fn, prec, rec, f1, jac, statusList, ...
            'VariableNames', {'model','runtime_sec','tp','fp','fn','precision','recall','f1','jaccard','status'});
        summaryCsv = fullfile(baseDir, sprintf('summary_fastGapFill_%s_30.csv', mode));
        summaryMat = fullfile(baseDir, sprintf('summary_fastGapFill_%s_30.mat', mode));
        writetable(T, summaryCsv);
        save(summaryMat, 'T', 'modelNames', 'runtime_sec', 'tp', 'fp', 'fn', 'prec', 'rec', 'f1', 'jac', 'statusList');

        fprintf('[%s] N=%d | Jac=%.4f+-%.4f | F1=%.4f+-%.4f | Prec=%.4f+-%.4f | Rec=%.4f+-%.4f | t=%.2f+-%.2fs (median %.2fs)\n', ...
            mode, n, mean(jac,'omitnan'), std(jac,'omitnan'), mean(f1,'omitnan'), std(f1,'omitnan'), ...
            mean(prec,'omitnan'), std(prec,'omitnan'), mean(rec,'omitnan'), std(rec,'omitnan'), ...
            mean(runtime_sec,'omitnan'), std(runtime_sec,'omitnan'), median(runtime_sec,'omitnan'));
    end
end
