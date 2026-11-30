function run_fig2a_me_task(taskIdx)
% run_fig2a_me_task  Figure 2a + Supplementary Figs. S_fig:sp_swR & S_fig:sp2_sw
% + Supplementary Table S_tab:me_runtime + Panel (a) of Extracted Model Size SI Fig.
%
% Runs all 5 manuscript arms (Fastcore, Swiftcore-R, Swiftcore-WR, SPECTRA_ME,
% SPECTRA_ME2) + diagnostic SPECTRA_ME_dtol on identical SLURM node/CPU across
% 3 independent random core-set draws x 3 timing repeats = 9 runs per size.

fig2_init_env(false);

sizes = [20 1180 2360 3540 4700 5880 7060 8220 9400 10580];
assert(taskIdx >= 1 && taskIdx <= numel(sizes), 'Invalid taskIdx=%d', taskIdx);
nCore    = sizes(taskIdx);
tol      = 1e-4;
nTimings = 3;

% Distinct unpinned RNG stream per task for stochastic LPs
rng(40260000 + 1000 * taskIdx, 'twister');

S = load('/scratch/pavan/FASTERCC_comparison/base/consRecon3D.mat');
model = S.consRecon3D;
weights = ones(numel(model.rxns), 1);

outDir = '/scratch/pavan/fig2_v2_paper/results_me';
if ~exist(outDir, 'dir'), mkdir(outDir); end
csvPath = fullfile(outDir, sprintf('me_size_%05d.csv', nCore));
fid = fopen(csvPath, 'w');
fprintf(fid, 'n_rxns,draw,timing,Algorithm,runtimeSec,LPs,nExtracted,nAddedNonCore,nCoreRetained,allCoreRetained,nBlockedBox,nBlockedThermo,error\n');
fclose(fid);

arms = {'Fastcore', 'Swiftcore-R', 'Swiftcore-WR', 'SPECTRA_ME', 'SPECTRA_ME2', 'SPECTRA_ME_dtol'};

for draw = 1:3
    repFile = sprintf('/scratch/pavan/ME_reps/Results_SPECTRA_ME_Runtime_rep%d.mat', draw);
    R = load(repFile, 'cores', 'n');
    assert(R.n(taskIdx) == nCore, 'Size mismatch at taskIdx=%d', taskIdx);
    core = R.cores{taskIdx}(:);
    coreNames = model.rxns(core);

    fprintf('\n=== Fig2a ME size=%d (idx=%d) | draw=%d/3 | |core|=%d ===\n', ...
        nCore, taskIdx, draw, numel(core));

    for a = 1:numel(arms)
        arm = arms{a};
        for tRep = 1:nTimings
            t = NaN; lps = NaN; nExt = NaN; nAdded = NaN;
            nCoreRet = NaN; allCoreRet = NaN; nBlkBox = NaN; nBlkThermo = NaN;
            errMsg = '';
            try
                for att = 1:8
                    try
                        switch arm
                            case 'Fastcore'
                                tic;
                                [mOut, ~, ~, ~, lps] = fastcore(model, core, tol);
                                t = toc;
                            case 'Swiftcore-R'
                                tic;
                                [mOut, ~, lps] = swiftcore(model, core, weights, 1e-10, 1);
                                t = toc;
                            case 'Swiftcore-WR'
                                tic;
                                [mOut, ~, lps] = swiftcore(model, core, weights, 1e-10, 0);
                                t = toc;
                            case 'SPECTRA_ME'
                                tic;
                                [mOut, lps] = spectraME(model, core, tol);
                                t = toc;
                            case 'SPECTRA_ME2'
                                tic;
                                [mOut, lps] = spectraME2(model, core, tol);
                                t = toc;
                            case 'SPECTRA_ME_dtol'
                                tic;
                                [mOut, lps] = spectraME(model, core, tol, 'stoichiometry', ...
                                    [], 1, 'coreDirection', 'minNetLP', [], 0, {}, [], {}, [], 'default', false);
                                t = toc;
                        end
                        break;
                    catch ME_inner
                        if att < 8 && (contains(ME_inner.message, '10009') || contains(lower(ME_inner.message), 'license'))
                            pause(5 * att);
                        else
                            rethrow(ME_inner);
                        end
                    end
                end

                % Sanity checks strictly OUTSIDE tic..toc
                nExt       = numel(mOut.rxns);
                nAdded     = nExt - numel(core);
                nCoreRet   = sum(ismember(coreNames, mOut.rxns));
                allCoreRet = double(nCoreRet == numel(core));

                if tRep == 1 && nExt > 0
                    % Check consistency on mOut as returned (box bounds for non-ME2; thermo bounds for ME2)
                    cBox = spectraCC(mOut, 1e-7, 'stoichiometry', 42);
                    nBlkBox = nExt - numel(cBox);
                    % Also check pure thermodynamic cone consistency
                    mThermo = mOut;
                    irRev = mThermo.ub <= 0;
                    revM  = (mThermo.lb < 0) & (mThermo.ub > 0);
                    mThermo.lb(revM) = -1000; mThermo.ub(revM) = 1000;
                    mThermo.lb(~revM & ~irRev) = 0; mThermo.ub(~revM & ~irRev) = 1000;
                    mThermo.lb(irRev) = -1000; mThermo.ub(irRev) = 0;
                    cTh = spectraCC(mThermo, 1e-7, 'stoichiometry', 42);
                    nBlkThermo = nExt - numel(cTh);
                end

                fprintf('  %-16s d=%d r=%d : %8.3f s | LPs=%4d | rxns=%5d (+%4d) | coreOK=%d | blk=%g\n', ...
                    arm, draw, tRep, t, lps, nExt, nAdded, allCoreRet, nBlkBox);
            catch ME
                errMsg = strrep(strrep(ME.message, ',', ';'), newline, ' ');
                fprintf(2, '  %-16s d=%d r=%d FAILED: %s\n', arm, draw, tRep, errMsg);
            end

            fid = fopen(csvPath, 'a');
            fprintf(fid, '%d,%d,%d,%s,%.6f,%g,%g,%g,%g,%g,%g,%g,%s\n', ...
                nCore, draw, tRep, arm, t, lps, nExt, nAdded, nCoreRet, allCoreRet, nBlkBox, nBlkThermo, errMsg);
            fclose(fid);
        end
    end
end

fprintf('=== Finished Fig2a taskIdx=%d -> %s ===\n', taskIdx, csvPath);
end
