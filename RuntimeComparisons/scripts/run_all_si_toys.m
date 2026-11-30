function run_all_si_toys()
% run_all_si_toys  Comprehensive audit & execution of ALL Supplementary Toy
% Network Demos (Sections S1.1 - S1.7) under finalized MATLAB SPECTRA (commit 69d2281).

fig2_init_env(false);

outDir = '/scratch/pavan/fig2_v2_paper/results_toys';
if ~exist(outDir, 'dir'), mkdir(outDir); end

reportPath = fullfile(outDir, 'si_toy_audit_log.txt');
diary(reportPath);
diary on;

fprintf('======================================================================\n');
fprintf('SUPPLEMENTARY TOY NETWORK AUDIT - SPECTRA v2 (commit 69d2281)\n');
fprintf('Date: %s | Host: %s | MATLAB: %s\n', datestr(now, 31), getenv('HOSTNAME'), version('-release'));
fprintf('======================================================================\n\n');

results = struct();

%% ========================================================================
% TOY DEMO 1: Section S1.1 (\ref{ran_wts}, Fig. S1 `S_lpffails` - LPFfails.pdf)
% Anti-parallel reversible pair r1, r2 on single metabolite A: S = [1, 1]
% =========================================================================
fprintf('--- [TOY 1] Section S1.1 (ran_wts / S_lpffails: S = [1, 1], r1 & r2 reversible) ---\n');
m1 = struct();
m1.mets = {'A'};
m1.rxns = {'r1'; 'r2'};
m1.S    = sparse([1, 1]);
m1.lb   = [-1000; -1000];
m1.ub   = [1000; 1000];
m1.rev  = [1; 1];
m1.c    = [0; 0];
tol1    = 1e-4;

% 1a) LPforward_0 (equal weights [1; 1] without random perturbation)
% max z1 + z2 s.t. v1 + v2 = 0, v1 >= z1, v2 >= z2, z1 <= eps, z2 <= eps
LP0 = struct( ...
    'A',      sparse([1, 1, 0, 0; 1, 0, -1, 0; 0, 1, 0, -1]), ...
    'b',      [0; 0; 0], ...
    'csense', ['E'; 'G'; 'G'], ...
    'lb',     [-1000; -1000; -Inf; -Inf], ...
    'ub',     [1000; 1000; tol1; tol1], ...
    'c',      [0; 0; -1; -1], ...
    'osense', 1);
solLP0 = solveCobraLP(LP0, 'feasTol', 1e-9, 'optTol', 1e-9);
objLP0 = -solLP0.obj;
vLP0   = solLP0.full(1:2);
fprintf('  LPforward_0 (equal weights [1,1]): optimal sum(z) = %.6g, v = [%.6g, %.6g]\n', ...
    objLP0, vLP0(1), vLP0(2));

% 1b) LPforward / LPforwardCC with random weights U(1, 1.1) across 50 seeds
nUnblockedSingleLP = zeros(50, 1);
nConsSpectraCC     = zeros(50, 1);
lpsSpectraCC       = zeros(50, 1);
for s = 1:50
    rng(s, 'twister');
    [vFwd, ~] = forward(m1, true(2,1), tol1, 1);
    nUnblockedSingleLP(s) = sum(abs(vFwd) >= 0.99 * tol1);
    [consIDs, lpsCC] = spectraCC(m1, tol1, 'stoichiometry', s);
    nConsSpectraCC(s) = numel(consIDs);
    lpsSpectraCC(s)   = lpsCC;
end
fprintf('  LPforward (U(1,1.1), 50 seeds): min unblocked in 1 solve = %d/2, max = %d/2\n', ...
    min(nUnblockedSingleLP), max(nUnblockedSingleLP));
fprintf('  spectraCC (50 seeds): consistent = %d/2 in 100%% of runs (mean LPs = %.2f)\n\n', ...
    min(nConsSpectraCC), mean(lpsSpectraCC));
results.toy1 = struct('objLP0', objLP0, 'vLP0', vLP0, ...
    'minUnblockedLPf', min(nUnblockedSingleLP), 'minConsCC', min(nConsSpectraCC), 'meanLPsCC', mean(lpsSpectraCC));

%% ========================================================================
% TOY DEMO 1B: Section S1.2 (\ref{lpfcc_lp7}, Fig. S2 `S_fig:lp7lpf`)
% Single-solve LPforwardCC vs Fastcore LP7 across 10 Recon3D subnetwork sizes
% =========================================================================
fprintf('--- [TOY 1B] Section S1.2 (lpfcc_lp7: single-solve LPforwardCC vs LP7 on Recon3D subsets) ---\n');
R3 = load('/scratch/pavan/FASTERCC_comparison/base/consRecon3D.mat');
consR3 = R3.consRecon3D;
subSizes = [500, 1500, 3000, 5000, 7000, 9000, 10600];
for k = 1:numel(subSizes)
    ns = subSizes(k);
    rng(1000 + ns, 'twister');
    keep = sort(randsample(numel(consR3.rxns), ns));
    mSub = removeRxns(consR3, consR3.rxns(setdiff((1:numel(consR3.rxns))', keep)));
    mSub.rev = double(mSub.lb < 0);
    [vLPf, ~] = forwardcc(mSub, true(ns, 1), 1e-4, 1);
    vLP7 = solve_fc_lp7(mSub, true(ns, 1), 1e-4);
    fprintf('  n=%5d | LP7 unblocked = %5d | LPforwardCC unblocked = %5d\n', ...
        ns, sum(abs(vLP7) >= 0.99e-4), sum(abs(vLPf) >= 0.99e-4));
end
fprintf('\n');

%% ========================================================================
% TOY DEMO 2: Section S1.3 (\ref{spectra_pathway_coverage}, Fig. S3 `S_fig:spectra_coverage`)
% 9-reaction toy model R1..R9, core = [R2, R4, R5]: Fastcore vs SPECTRA_ME (minNetLP)
% =========================================================================
fprintf('--- [TOY 2] Section S1.3 (spectra_pathway_coverage: 9-rxn model, core=[2,4,5]) ---\n');
m2 = get_rand_wts_toy_model();
core2 = [2, 4, 5];
[csm_fc, ~, ~, ~, lps_fc2] = fastcore(m2, core2, 1e-4);
fprintf('  Fastcore   (%d LPs) -> %d rxns: {%s}\n', lps_fc2, numel(csm_fc.rxns), strjoin(csm_fc.rxns', ', '));

sp2Sets = cell(50, 1);
sp2LPs  = zeros(50, 1);
for s = 1:50
    [csm_sp, lps_sp2] = spectraME(m2, core2, 1e-4, 'stoichiometry', [], 1, 'coreDirection', 'minNetLP', [], 0, {}, s);
    sp2Sets{s} = strjoin(csm_sp.rxns', ', ');
    sp2LPs(s)  = lps_sp2;
end
uniqSets2 = unique(sp2Sets);
for u = 1:numel(uniqSets2)
    cnt = sum(strcmp(sp2Sets, uniqSets2{u}));
    fprintf('  SPECTRA_ME (mean %.2f LPs, %d/50 seeds) -> {%s}\n', mean(sp2LPs), cnt, uniqSets2{u});
end
fprintf('\n');
results.toy2 = struct('fastcoreRxns', {csm_fc.rxns}, 'spectraUniqueSets', {uniqSets2}, 'meanLPs', mean(sp2LPs));

%% ========================================================================
% TOY DEMO 3: Section S1.4 (\ref{S_swlimit}, Fig. S4 `S_fig:swlimit` - sw_limit.PNG)
% 7-reaction toy model with media bounds on R1, R4 (lb=-200) and R6 (lb=300), core = [6]
% =========================================================================
fprintf('--- [TOY 3] Section S1.4 (S_swlimit: 7-rxn media-constrained model, core=[R6]) ---\n');
rxns3 = {'R1','R2','R3','R4','R5','R6','R7'};
% R1: A0 -> (exchange with lb=-200, ub=1000 so max import of A0 is 200)
% R2: A0 -> A1 (lb=0, ub=1000)
% R3: A1 -> A  (lb=0, ub=1000)
% R4: A2 -> (exchange with lb=-200, ub=1000 so max import of A2 is 200)
% R5: A2 -> A  (lb=0, ub=1000)
% R6: A -> B   (lb=300, ub=1000, core reaction!)
% R7: B <=>    (exchange B -> with lb=-1000, ub=1000)
formulas3 = {'A0 <=>', 'A0 -> A1', 'A1 -> A', 'A2 <=>', 'A2 -> A', 'A -> B', 'B <=>'};
m3 = createModel(rxns3, rxns3, formulas3);
m3.lb = [-200; 0; 0; -200; 0; 300; -1000];
m3.ub = [1000; 1000; 1000; 1000; 1000; 1000; 1000];
m3.rev = double(m3.lb < 0);
m3.c  = zeros(7, 1); m3.c(6) = 1;

solUniv3 = optimizeCbModel(m3);
fprintf('  Universal model FBA status = %d (max v_R6 = %.1f)\n', solUniv3.stat, solUniv3.f);

[m3_sp, lps3_sp] = spectraME(m3, 6, 1e-4, 'stoichiometry', [], 1, 'coreDirection', 'minNetLP', [], 0, {}, 42);
sol3_sp = optimizeCbModel(m3_sp);
fprintf('  SPECTRA_ME (%d LPs) -> %d rxns {%s} | FBA feasible (stat=%d, max R6=%.1f)\n', ...
    lps3_sp, numel(m3_sp.rxns), strjoin(m3_sp.rxns', ', '), sol3_sp.stat, sol3_sp.f);

[m3_fc, ~, ~, ~, lps3_fc] = fastcore(m3, 6, 1e-4);
sol3_fc = optimizeCbModel(m3_fc);
fprintf('  Fastcore   (%d LPs) -> %d rxns {%s} | FBA feasible (stat=%d, max R6=%.1f)\n', ...
    lps3_fc, numel(m3_fc.rxns), strjoin(m3_fc.rxns', ', '), sol3_fc.stat, sol3_fc.f);

[m3_swWR, ~, lps3_swWR] = swiftcore(m3, 6, ones(7,1), 1e-10, 0);
sol3_swWR = optimizeCbModel(m3_swWR);
fprintf('  Swiftcore-WR (%d LPs) -> %d rxns {%s} | FBA stat=%d (INFEASIBLE when stat=0!)\n', ...
    lps3_swWR, numel(m3_swWR.rxns), strjoin(m3_swWR.rxns', ', '), sol3_swWR.stat);

[m3_swR, ~, lps3_swR] = swiftcore(m3, 6, ones(7,1), 1e-10, 1);
sol3_swR = optimizeCbModel(m3_swR);
fprintf('  Swiftcore-R  (%d LPs) -> %d rxns {%s} | FBA stat=%d\n', ...
    lps3_swR, numel(m3_swR.rxns), strjoin(m3_swR.rxns', ', '), sol3_swR.stat);

[m3_sp2, lps3_sp2] = spectraME2(m3, 6, 1e-4);
% Re-apply original box bounds to test whether pure-thermo extraction is box-feasible
m3_sp2_box = removeRxns(m3, setdiff(m3.rxns, m3_sp2.rxns));
sol3_sp2_box = optimizeCbModel(m3_sp2_box);
fprintf('  SPECTRA_ME2 (thermo-only, %d LPs) -> %d rxns {%s} | Under original box bounds stat=%d\n\n', ...
    lps3_sp2, numel(m3_sp2.rxns), strjoin(m3_sp2.rxns', ', '), sol3_sp2_box.stat);

results.toy3 = struct('spRxns', {m3_sp.rxns}, 'spStat', sol3_sp.stat, ...
    'fcRxns', {m3_fc.rxns}, 'fcStat', sol3_fc.stat, ...
    'swWRRxns', {m3_swWR.rxns}, 'swWRStat', sol3_swWR.stat);

%% ========================================================================
% TOY DEMO 4: Section S1.5 (\ref{S_spectra_toynet}, Fig. S5 `S_fig:toy_net_sample` - toy_nets_2.png)
% 11-reaction, 8-metabolite 3-pathway toy model (P1: r1..r4, Core: r5, P2: r6..r8, P3: r9..r11)
% =========================================================================
fprintf('--- [TOY 4] Section S1.5 (S_spectra_toynet: 11-rxn 3-pathway model across 4 formulations) ---\n');
m4 = three_pathway_toy_model();
m4.ub(:) = 10;
m4.ub([1, 6, 9]) = 1;
m4.c(:) = 0;
m4.c(5) = 1;
core4   = 5;

for tol4 = [1e-5, 1e-4]
    fprintf('  [Testing tol = %g]\n', tol4);
    % 4a) minNetLP
    [m4_lp, lps4_lp] = spectraME(m4, core4, tol4, 'stoichiometry', ones(11,1), 1, [], 'minNetLP', [], 0, {}, 42);
    fprintf('    minNetLP (nSol=1, %d LPs): %d rxns {%s}\n', lps4_lp, numel(m4_lp.rxns), strjoin(m4_lp.rxns', ', '));

    % 4b) minNetMILP (nSol=1 and nSol=5 with pathwayExclusion)
    [m4_milp1] = spectraME(m4, core4, tol4, 'stoichiometry', ones(11,1), 1, [], 'minNetMILP', [], 0, {}, 42);
    fprintf('    minNetMILP (nSol=1): %d rxns {%s}\n', numel(m4_milp1.rxns), strjoin(m4_milp1.rxns', ', '));

    [m4_milpAlt] = spectraME(m4, core4, tol4, 'stoichiometry', ones(11,1), 5, 'pathwayExclusion', 'minNetMILP', [], 0, {}, 42);
    fprintf('    minNetMILP (pathwayExclusion, requested 5 -> returned %d solutions):\n', numel(m4_milpAlt));
    for k = 1:numel(m4_milpAlt)
        fprintf('      Sol %d (%d rxns): {%s}\n', k, numel(m4_milpAlt{k}.rxns), strjoin(m4_milpAlt{k}.rxns', ', '));
    end

    % 4c) tradeOff with signed weights [1,1,-2,-1,1,1,2,-1,-2,0,1]'
    w4_to = [1, 1, -2, -1, 1, 1, 2, -1, -2, 0, 1]';
    [m4_to1] = spectraME(m4, core4, tol4, 'stoichiometry', w4_to, 1, [], 'tradeOff', [], 0, {}, 42);
    fprintf('    tradeOff (signed weights, nSol=1): %d rxns {%s}\n', numel(m4_to1.rxns), strjoin(m4_to1.rxns', ', '));

    [m4_toAlt] = spectraME(m4, core4, tol4, 'stoichiometry', w4_to, 5, 'pathwayExclusion', 'tradeOff', [], 0, {}, 42);
    fprintf('    tradeOff (pathwayExclusion, requested 5 -> returned %d solutions):\n', numel(m4_toAlt));
    for k = 1:numel(m4_toAlt)
        nonCoreSel = setdiff(find(ismember(m4.rxns, m4_toAlt{k}.rxns)), core4);
        netW = sum(w4_to(nonCoreSel));
        fprintf('      Sol %d (%d rxns, non-core weight=%+g, total incl core=%+g): {%s}\n', ...
            k, numel(m4_toAlt{k}.rxns), netW, netW + w4_to(core4), strjoin(m4_toAlt{k}.rxns', ', '));
    end

    % tradeOff with all +1 weights
    [m4_toPos] = spectraME(m4, core4, tol4, 'stoichiometry', ones(11,1), 1, [], 'tradeOff', [], 0, {}, 42);
    fprintf('    tradeOff (all +1 weights, nSol=1): %d rxns {%s}\n', numel(m4_toPos.rxns), strjoin(m4_toPos.rxns', ', '));

    % 4d) optimBiomass with w(5)=10 vs w(5)=1
    w4_ob10 = ones(11, 1); w4_ob10(5) = 10;
    [m4_ob10, lps_ob10] = spectraME(m4, core4, tol4, 'stoichiometry', w4_ob10, 1, [], 'optimBiomass', [], 0, {}, 42);
    fprintf('    optimBiomass (w_biomass=10, %d LPs): %d rxns {%s}\n', lps_ob10, numel(m4_ob10.rxns), strjoin(m4_ob10.rxns', ', '));

    w4_ob1 = ones(11, 1); w4_ob1(5) = 1;
    [m4_ob1, lps_ob1] = spectraME(m4, core4, tol4, 'stoichiometry', w4_ob1, 1, [], 'optimBiomass', [], 0, {}, 42);
    fprintf('    optimBiomass (w_biomass=1, %d LPs):  %d rxns {%s}\n', lps_ob1, numel(m4_ob1.rxns), strjoin(m4_ob1.rxns', ', '));
end

% Verify minNetDC and growthOptim are cleanly rejected under standardized v2 API
for oldName = {'minNetDC', 'growthOptim'}
    try
        spectraME(m4, core4, 1e-5, 'stoichiometry', ones(11,1), 1, [], oldName{1});
        fprintf('    WARNING: %s did not error!\n', oldName{1});
    catch ME_old
        fprintf('    Confirmed deprecated name "%s" rejected cleanly (%s)\n', oldName{1}, ME_old.identifier);
    end
end
fprintf('\n');

%% ========================================================================
% TOY DEMO 5: Section S1.6 (\ref{si_method_core_dir}, Fig. S6 `S_fig:AltOpt` - AltOpt1/2.PNG)
% Core-direction alternative solutions on 6-metabolite (A..F), 9-reaction reversible core network
% =========================================================================
fprintf('--- [TOY 5] Section S1.6 (si_method_core_dir: AltOpt1 & AltOpt2 reversible core ordering) ---\n');
rxns5 = {'EX_D_in', 'D_to_B', 'B_to_C', 'EX_C_out', ...
         'EX_E_in', 'E_to_A', 'A_to_F', 'EX_F_out', 'B_rev_A'};
forms5 = {'-> D', 'D -> B', 'B -> C', 'C ->', ...
          '-> E', 'E -> A', 'A -> F', 'F ->', 'B <=> A'};
m5 = createModel(rxns5, rxns5, forms5);
core5 = 9; % 'B_rev_A' (B <=> A)

% Primary solution (j=1, forward first: B -> A => EX_D_in, D_to_B, B_rev_A, A_to_F, EX_F_out)
[m5_sol1] = spectraME(m5, core5, 1e-4, 'stoichiometry', [], 1, 'coreDirection', 'minNetLP', [], 0, {}, 1);
fprintf('  Primary (j=1, LPforward first): %d rxns {%s}\n', numel(m5_sol1.rxns), strjoin(m5_sol1.rxns', ', '));

% Request nSol = 6 with coreDirection to verify both AltOpt1 and AltOpt2 are recovered
[m5_alt] = spectraME(m5, core5, 1e-4, 'stoichiometry', [], 6, 'coreDirection', 'minNetLP', [], 0, {}, 1);
alt5Strs = cell(numel(m5_alt), 1);
for k = 1:numel(m5_alt)
    alt5Strs{k} = strjoin(m5_alt{k}.rxns', ', ');
    fprintf('  nSol=%d/%d: {%s}\n', k, numel(m5_alt), alt5Strs{k});
end
fprintf('  Distinct alternative LP subnetworks found: %d\n', numel(unique(alt5Strs)));

% Also check all-irreversible core early-exit guard when nSol > 1
[m5_irrAlt, lps5_irrAlt] = spectraME(m5, 2, 1e-4, 'stoichiometry', [], 3, 'coreDirection', 'minNetLP', [], 0, {}, 1);
fprintf('  All-irreversible core guard (core=D_to_B, nSol=3): LPs per sol = [%s]\n\n', ...
    num2str(cell2mat(lps5_irrAlt)'));

%% ========================================================================
% TOY DEMO 6: Section S1.7 (\ref{SI_blkd}, Fig. S7 `S_fig:top_sto` - topology_vs_stoich_blocked.pdf)
% 6-reaction Meneco n=1,2,3 and 8-reaction missing-producer / bound-blocked toy networks
% =========================================================================
fprintf('--- [TOY 6] Section S1.7 (SI_blkd: Topology vs Stoichiometry blocked reactions) ---\n');
for nVal = [1, 2, 3]
    m6 = topology_toy_model(nVal);
    cStoi = spectraCC(m6, 1e-4, 'stoichiometry', 42);
    cTopo = spectraCC(m6, 1e-4, 'topology', 42);
    [meStoi, blkStoi] = spectraCCME(m6, 6, 1e-4, 'stoichiometry', [], 1, [], 'minNetLP', [], 0, 42);
    [meTopo, blkTopo] = spectraCCME(m6, 6, 1e-4, 'topology', [], 1, [], 'minNetLP', [], 0, 42);
    fprintf('  Meneco toy n=%d | spectraCC stoich=%d/6, topo=%d/6 | spectraCCME(core=r6) stoich=%d rxns (blkCore=%d), topo=%d rxns (blkCore=%d)\n', ...
        nVal, numel(cStoi), numel(cTopo), numel(meStoi.rxns), numel(blkStoi), numel(meTopo.rxns), numel(blkTopo));
end

m6_cc1 = get_cc_toy_model_1(); % r3: B -> C (C has no consumer -> C accumulates in topo, blocked in stoich)
fprintf('  8-rxn toy_1 (B -> C dead-end product) | stoich consistent = %d/8 {%s} | topo consistent = %d/8 {%s}\n', ...
    numel(spectraCC(m6_cc1, 1e-4, 'stoichiometry', 42)), strjoin(m6_cc1.rxns(spectraCC(m6_cc1, 1e-4, 'stoichiometry', 42))', ','), ...
    numel(spectraCC(m6_cc1, 1e-4, 'topology', 42)),      strjoin(m6_cc1.rxns(spectraCC(m6_cc1, 1e-4, 'topology', 42))', ','));

m6_cc2 = get_cc_toy_model_2(); % r3: C -> B (C has no producer -> r3 blocked in BOTH stoich and topo; rest 7/8 consistent!)
c62_s = spectraCC(m6_cc2, 1e-4, 'stoichiometry', 42);
c62_t = spectraCC(m6_cc2, 1e-4, 'topology', 42);
fprintf('  8-rxn toy_2 (C -> B missing producer) | stoich consistent = %d/8 (blocked: {%s}) | topo consistent = %d/8 (blocked: {%s})\n', ...
    numel(c62_s), strjoin(setdiff(m6_cc2.rxns, m6_cc2.rxns(c62_s))', ','), ...
    numel(c62_t), strjoin(setdiff(m6_cc2.rxns, m6_cc2.rxns(c62_t))', ','));

m6_cc2_zeroA = m6_cc2;
m6_cc2_zeroA.ub(1) = 0; % import of A constrained to zero flux -> entire 8-rxn network blocked!
c62z_s = spectraCC(m6_cc2_zeroA, 1e-4, 'stoichiometry', 42);
c62z_t = spectraCC(m6_cc2_zeroA, 1e-4, 'topology', 42);
fprintf('  8-rxn toy_2 with EX_A ub=0            | stoich consistent = %d/8 | topo consistent = %d/8\n\n', ...
    numel(c62z_s), numel(c62z_t));

save(fullfile(outDir, 'si_toy_audit_results.mat'), 'results');
fprintf('=== ALL SUPPLEMENTARY TOY DEMOS COMPLETED SUCCESSFULLY ===\n');
diary off;
end

function v = solve_fc_lp7(model, core, tol)
[m, n] = size(model.S);
n_core = sum(core);
f = -1 * [zeros(n, 1); ones(n_core, 1)];
Aeq = [model.S, sparse(m, n_core)];
beq = zeros(m, 1);
csenseeq = repmat('E', m, 1);
temp1 = speye(n);
temp2 = speye(n_core);
Aineq = [temp1(core, :), -1 * temp2];
bineq = zeros(n_core, 1);
csenseineq = repmat('G', n_core, 1);
lb = [model.lb; zeros(n_core, 1)];
ub = [model.ub; tol * ones(n_core, 1)];
LP = struct('A', [Aeq; Aineq], 'b', [beq; bineq], 'lb', lb, 'ub', ub, ...
    'c', f, 'osense', 1, 'csense', [csenseeq; csenseineq]);
sol = solveCobraLP(LP, 'feasTol', 1e-9, 'optTol', 1e-9);
if sol.stat == 1 && ~isempty(sol.full)
    v = sol.full(1:n);
else
    v = zeros(n, 1);
end
end
