clear
% Standalone inconsistent Recon3D extraction benchmark template (Fig. 2b).
% Unused-gene pruning (removeUnusedGenes) is disabled across all compared
% extraction methods to isolate optimization and reaction-subsetting runtime.
S = load('./consRecon3D');
model = S.consRecon3D;
changeCobraSolver('gurobi','all')

wrapDir = fullfile(pwd, 'no_remgene_wrappers');
if ~exist(wrapDir, 'dir'), mkdir(wrapDir); end
if isempty(which('fastcore_noremgene'))
    fcSrc = which('fastcore');
    assert(~isempty(fcSrc), 'fastcore not found on MATLAB path');
    fcTxt = regexprep(fileread(fcSrc), '=\s*fastcore\(', '= fastcore_noremgene(', 'once');
    fcTxt = strrep(fcTxt, 'tissueModel = removeUnusedGenes(tissueModel);', '% tissueModel = removeUnusedGenes(tissueModel);');
    fid = fopen(fullfile(wrapDir, 'fastcore_noremgene.m'), 'w'); fprintf(fid, '%s', fcTxt); fclose(fid);
end
if isempty(which('swiftcore_noremgene'))
    swSrc = which('swiftcore');
    assert(~isempty(swSrc), 'swiftcore not found on MATLAB path');
    swTxt = regexprep(fileread(swSrc), '=\s*swiftcore\(', '= swiftcore_noremgene(', 'once');
    swTxt = strrep(swTxt, 'reconstruction = removeUnusedGenes(reconstruction);', '% reconstruction = removeUnusedGenes(reconstruction);');
    fid = fopen(fullfile(wrapDir, 'swiftcore_noremgene.m'), 'w'); fprintf(fid, '%s', swTxt); fclose(fid);
end
addpath(wrapDir, '-begin');

n = 5000:500:10500;
tol = 1e-4;
nCore = [50 600 1150 1700 2250 2800 3350 3900 4450 5000];
tbl = table('Size',[numel(n)*numel(nCore)*4,5],'VariableTypes',{'string','double','double','double','double'},...
    'VariableNames',{'Algo','InconsModelSize','NoOfCoreRxns','Runtime','LPS'});
k = 1;
for i = 1:numel(n)
    RxnID = sort(randsample(numel(model.rxns), n(i)));
    InconsModel = removeRxns(model, model.rxns(setdiff((1:numel(model.rxns))', RxnID)));
    for j = 1:numel(nCore)
        core = sort(randsample(numel(InconsModel.rxns), nCore(j)));

        % FastCC + Fastcore (removeUnusedGenes disabled)
        tic
        [a,~,~,LPs1] = fastcc(InconsModel, tol, 0);
        m = removeRxns(InconsModel, InconsModel.rxns(setdiff((1:numel(InconsModel.rxns))', a)));
        cf = find(ismember(m.rxns, InconsModel.rxns(core)));
        [m1,~,~,~,LPs2] = fastcore_noremgene(m, cf, tol);
        time = toc;
        tbl(k,:) = {'FC', n(i), nCore(j), time, LPs1 + LPs2};
        k = k + 1;

        % SPECTRA_CC + SPECTRA_ME
        tic
        [a,LPs1] = spectraCC(InconsModel, tol);
        m = removeRxns(InconsModel, InconsModel.rxns(setdiff((1:numel(InconsModel.rxns))', a)));
        cf = find(ismember(m.rxns, InconsModel.rxns(core)));
        [m1,LPs2] = spectraME(m, cf, tol);
        time = toc;
        tbl(k,:) = {'SPcc_SPc', n(i), nCore(j), time, LPs1 + LPs2};
        k = k + 1;

        % SPECTRA_CC_ME
        tic
        cs = find(ismember(1:numel(InconsModel.rxns), core));
        [m1,~,LPs] = spectraCCME(InconsModel, cs, tol);
        time = toc;
        tbl(k,:) = {'SP', n(i), nCore(j), time, LPs};
        k = k + 1;

        % SwiftCC + Swiftcore (removeUnusedGenes disabled)
        tic
        S_sw = InconsModel.S;
        negIrr = (InconsModel.lb < 0) & (InconsModel.ub == 0);
        if any(negIrr), S_sw(:, negIrr) = -S_sw(:, negIrr); end
        rev_sw = (InconsModel.lb < 0) & (InconsModel.ub > 0);
        a = swiftcc(S_sw, rev_sw, 'gurobi');
        m = removeRxns(InconsModel, InconsModel.rxns(setdiff((1:numel(InconsModel.rxns))', a)));
        cs = find(ismember(m.rxns, InconsModel.rxns(core)));
        [m1,~,LPs] = swiftcore_noremgene(m, cs, ones(numel(m.rxns), 1), 1e-10, 0);
        time = toc;
        tbl(k,:) = {'SW', n(i), nCore(j), time, LPs + 1};
        k = k + 1;
    end
end
