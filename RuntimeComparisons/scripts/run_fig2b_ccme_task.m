function run_fig2b_ccme_task(taskIdx)
% run_fig2b_ccme_task  Figure 2b + Supplementary Table S_tab:ccme_runtime
% + Panels (b,c) of Extracted Model Size SI Fig.
%
% Evaluates all 4 pipelines (FC = FastCC+Fastcore, SW = SwiftCC+Swiftcore,
% SPcc_SPc = SPECTRA_CC+SPECTRA_ME, SP = SPECTRA_CC_ME) on the exact 360
% inconsistent Recon3D subnetwork instances (12 universal sizes x 3 draws x
% 10 core sizes = 30 instances/size), on identical SLURM node/CPU with
% unused-gene pruning (removeUnusedGenes) disabled across all extraction steps.

fig2_init_env(false);

uSizes    = 5000:500:10500;
assert(taskIdx >= 1 && taskIdx <= numel(uSizes), 'Invalid taskIdx=%d', taskIdx);
nU        = uSizes(taskIdx);
nCoreList = [50 600 1150 1700 2250 2800 3350 3900 4450 5000];
nDraws    = 3;
tol       = 1e-4;

S = load('/scratch/pavan/FASTERCC_comparison/base/consRecon3D.mat');
base = S.consRecon3D;

outDir = '/scratch/pavan/fig2_v2_paper/results_ccme';
if ~exist(outDir, 'dir'), mkdir(outDir); end
csvPath = fullfile(outDir, sprintf('ccme_size_%05d.csv', nU));
fid = fopen(csvPath, 'w');
fprintf(fid, 'Algo,InconsModelSize,Draw,NoOfCoreRxns,Runtime,CC_Sec,ME_Sec,LPS,nConsistent,nTrueConsCore,nExtracted,nExtractedFixedFC,fcEmptyNonCoreBug,nAddedNonCore,nConsCoreRetained,nGenesKept,error\n');
fclose(fid);

for draw = 1:nDraws
    % Deterministic subnetwork generation
    seedU = 20260000 + 1000 * nU + draw;
    rng(seedU, 'twister');
    rxnID = sort(randsample(numel(base.rxns), nU));

    dropNames = base.rxns(setdiff((1:numel(base.rxns))', rxnID));
    InconsModel = removeRxns(base, dropNames);

    % Ground-truth consistent mask at tol = 1e-4 (outside timed regions)
    [gtIdx, ~] = spectraCC(InconsModel, tol, 'stoichiometry', 42);
    gtConsMask = false(numel(InconsModel.rxns), 1);
    gtConsMask(gtIdx) = true;
    nTrueConsUniv = sum(gtConsMask);

    fprintf('\n=== Fig2b CC_ME InconsModelSize=%d | draw=%d/%d | trueCons=%d ===\n', ...
        nU, draw, nDraws, nTrueConsUniv);

    % Step 1a: Deterministic core-independent FastCC pass on InconsModel
    tic;
    [a_fc, ~, ~, lps_fcc] = fastcc(InconsModel, tol, 0);
    m_fc = removeRxns(InconsModel, InconsModel.rxns(setdiff((1:numel(InconsModel.rxns))', a_fc)));
    t_fcc = toc;
    fprintf('  [CC step] FastCC     : %8.3f s | LPs=%4d | |cons|=%5d\n', ...
        t_fcc, lps_fcc, numel(a_fc));

    % Step 1b: Deterministic core-independent SwiftCC pass on InconsModel
    tic;
    S_sw = InconsModel.S;
    negIrr = (InconsModel.lb < 0) & (InconsModel.ub == 0);
    if any(negIrr)
        S_sw(:, negIrr) = -S_sw(:, negIrr);
    end
    rev_sw = (InconsModel.lb < 0) & (InconsModel.ub > 0);
    a_sw = swiftcc(S_sw, rev_sw, 'gurobi');
    m_sw = removeRxns(InconsModel, InconsModel.rxns(setdiff((1:numel(InconsModel.rxns))', a_sw)));
    t_swcc = toc;
    fprintf('  [CC step] SwiftCC    : %8.3f s | LPs=   1 | |cons|=%5d\n', ...
        t_swcc, numel(a_sw));

    for j = 1:numel(nCoreList)
        nC = nCoreList(j);
        if nC > numel(InconsModel.rxns), continue; end

        seedC = 30260000 + 10000 * nU + 100 * draw + j;
        rng(seedC, 'twister');
        core = sort(randsample(numel(InconsModel.rxns), nC));

        coreMask = false(numel(InconsModel.rxns), 1);
        coreMask(core) = true;
        trueConsCoreNames = InconsModel.rxns(coreMask & gtConsMask);
        nTrueConsCore = numel(trueConsCoreNames);

        pairSeed = 50260000 + 10000 * taskIdx + 100 * draw + j;

        % -----------------------------------------------------------------
        % 1. FastCC + Fastcore ('FC', removeUnusedGenes disabled)
        % -----------------------------------------------------------------
        try
            rng(pairSeed + 100, 'twister');
            tic;
            cf = find(ismember(m_fc.rxns, InconsModel.rxns(core)));
            if isempty(cf)
                lps_fc = 0; m1 = removeRxns(m_fc, m_fc.rxns);
                t_fc_me = toc;
            else
                [m1, ~, ~, ~, lps_fc] = fastcore_noremgene(m_fc, cf, tol);
                t_fc_me = toc;
            end
            tTot = t_fcc + t_fc_me;
            lpTot = lps_fcc + lps_fc;
            nExt = numel(m1.rxns);
            fcBug = double(numel(cf) == numel(m_fc.rxns) && numel(cf) > 0 && nExt == 0);
            nExtFixed = nExt;
            if fcBug == 1
                nExtFixed = numel(m_fc.rxns);
            end
            nAdd = nExtFixed - nTrueConsCore;
            nRet = sum(ismember(trueConsCoreNames, m1.rxns));
            append_row(csvPath, sprintf('FC,%d,%d,%d,%.6f,%.6f,%.6f,%d,%d,%d,%d,%d,%d,%d,%d,%d,\n', ...
                nU, draw, nC, tTot, t_fcc, t_fc_me, lpTot, numel(a_fc), nTrueConsCore, nExt, nExtFixed, fcBug, nAdd, nRet, numel(m1.genes)));
        catch ME
            msg = clean_err(ME.message);
            fprintf(2, '  FC failed nU=%d d=%d nC=%d: %s\n', nU, draw, nC, msg);
            append_row(csvPath, sprintf('FC,%d,%d,%d,NaN,NaN,NaN,NaN,%d,%d,NaN,NaN,0,NaN,NaN,NaN,%s\n', ...
                nU, draw, nC, numel(a_fc), nTrueConsCore, msg));
        end

        % -----------------------------------------------------------------
        % 2. SPECTRA_CC + SPECTRA_ME ('SPcc_SPc')
        % -----------------------------------------------------------------
        try
            for att = 1:8
                try
                    rng(pairSeed + 200, 'twister');
                    tic;
                    [a_sp, lps1] = spectraCC(InconsModel, tol);
                    m_sp = removeRxns(InconsModel, InconsModel.rxns(setdiff((1:numel(InconsModel.rxns))', a_sp)));
                    t_sp_cc = toc;
                    tic;
                    cf_sp = find(ismember(m_sp.rxns, InconsModel.rxns(core)));
                    if isempty(cf_sp)
                        lps2 = 0; m1 = removeRxns(m_sp, m_sp.rxns);
                        t_sp_me = toc;
                    else
                        [m1, lps2] = spectraME(m_sp, cf_sp, tol);
                        t_sp_me = toc;
                    end
                    tTot = t_sp_cc + t_sp_me;
                    break;
                catch ME_in
                    if att < 8 && (contains(ME_in.message, '10009') || contains(lower(ME_in.message), 'license'))
                        pause(5 * att);
                    else
                        rethrow(ME_in);
                    end
                end
            end
            nExt = numel(m1.rxns);
            nAdd = nExt - nTrueConsCore;
            nRet = sum(ismember(trueConsCoreNames, m1.rxns));
            append_row(csvPath, sprintf('SPcc_SPc,%d,%d,%d,%.6f,%.6f,%.6f,%d,%d,%d,%d,%d,0,%d,%d,%d,\n', ...
                nU, draw, nC, tTot, t_sp_cc, t_sp_me, lps1 + lps2, numel(a_sp), nTrueConsCore, nExt, nExt, nAdd, nRet, numel(m1.genes)));
        catch ME
            msg = clean_err(ME.message);
            fprintf(2, '  SPcc_SPc failed nU=%d d=%d nC=%d: %s\n', nU, draw, nC, msg);
            append_row(csvPath, sprintf('SPcc_SPc,%d,%d,%d,NaN,NaN,NaN,NaN,NaN,%d,NaN,NaN,0,NaN,NaN,NaN,%s\n', ...
                nU, draw, nC, nTrueConsCore, msg));
        end

        % -----------------------------------------------------------------
        % 3. SPECTRA_CC_ME ('SP')
        % -----------------------------------------------------------------
        try
            for att = 1:8
                try
                    rng(pairSeed + 300, 'twister');
                    tic;
                    cs = find(ismember(1:numel(InconsModel.rxns), core));
                    [m1, blkCoreOut, lps_sp] = spectraCCME(InconsModel, cs, tol);
                    tTot = toc;
                    break;
                catch ME_in
                    if att < 8 && (contains(ME_in.message, '10009') || contains(lower(ME_in.message), 'license'))
                        pause(5 * att);
                    else
                        rethrow(ME_in);
                    end
                end
            end
            nExt = numel(m1.rxns);
            nAdd = nExt - nTrueConsCore;
            nRet = sum(ismember(trueConsCoreNames, m1.rxns));
            append_row(csvPath, sprintf('SP,%d,%d,%d,%.6f,NaN,NaN,%d,%d,%d,%d,%d,0,%d,%d,%d,\n', ...
                nU, draw, nC, tTot, lps_sp, nTrueConsUniv, nTrueConsCore, nExt, nExt, nAdd, nRet, numel(m1.genes)));
            fprintf('  nU=%5d d=%d nC=%4d (consC=%4d) | SP=%.2fs (%d LPs, ext=%d, blkCore=%d)\n', ...
                nU, draw, nC, nTrueConsCore, tTot, lps_sp, nExt, numel(blkCoreOut));
        catch ME
            msg = clean_err(ME.message);
            fprintf(2, '  SP failed nU=%d d=%d nC=%d: %s\n', nU, draw, nC, msg);
            append_row(csvPath, sprintf('SP,%d,%d,%d,NaN,NaN,NaN,NaN,%d,%d,NaN,NaN,0,NaN,NaN,NaN,%s\n', ...
                nU, draw, nC, nTrueConsUniv, nTrueConsCore, msg));
        end

        % -----------------------------------------------------------------
        % 4. SwiftCC + Swiftcore ('SW', removeUnusedGenes disabled)
        % -----------------------------------------------------------------
        try
            rng(pairSeed + 400, 'twister');
            tic;
            cs_sw = find(ismember(m_sw.rxns, InconsModel.rxns(core)));
            if isempty(cs_sw)
                lps_sw = 0; m1 = removeRxns(m_sw, m_sw.rxns);
                t_sw_me = toc;
            else
                [m1, ~, lps_sw] = swiftcore_noremgene(m_sw, cs_sw, ones(numel(m_sw.rxns), 1), 1e-10, 0);
                t_sw_me = toc;
            end
            tTot = t_swcc + t_sw_me;
            lpTot = lps_sw + 1;
            nExt = numel(m1.rxns);
            nAdd = nExt - nTrueConsCore;
            nRet = sum(ismember(trueConsCoreNames, m1.rxns));
            append_row(csvPath, sprintf('SW,%d,%d,%d,%.6f,%.6f,%.6f,%d,%d,%d,%d,%d,0,%d,%d,%d,\n', ...
                nU, draw, nC, tTot, t_swcc, t_sw_me, lpTot, numel(a_sw), nTrueConsCore, nExt, nExt, nAdd, nRet, numel(m1.genes)));
        catch ME
            msg = clean_err(ME.message);
            fprintf(2, '  SW failed nU=%d d=%d nC=%d: %s\n', nU, draw, nC, msg);
            append_row(csvPath, sprintf('SW,%d,%d,%d,NaN,NaN,NaN,NaN,%d,%d,NaN,NaN,0,NaN,NaN,NaN,%s\n', ...
                nU, draw, nC, numel(a_sw), nTrueConsCore, msg));
        end
    end
end

fprintf('=== Finished Fig2b taskIdx=%d -> %s ===\n', taskIdx, csvPath);
end

function s = clean_err(msg)
s = strrep(strrep(msg, ',', ';'), newline, ' ');
end

function append_row(p, s)
fid = fopen(p, 'a');
fprintf(fid, '%s', s);
fclose(fid);
end
