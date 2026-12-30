clearvars -except rep seed
% Standalone consistent Recon3D extraction benchmark template (Fig. 2a).
% Unused-gene pruning (removeUnusedGenes) is disabled across all compared
% extraction methods to isolate optimization and reaction-subsetting runtime.
if ~exist('rep','var'),  rep  = 1;    end
if ~exist('seed','var'), seed = 1000 + rep; end

rng(seed, 'twister');

S = load('./consRecon3D');
model = S.consRecon3D;
changeCobraSolver('gurobi','all')

% Bootstrap isolated fastcore_noremgene & swiftcore_noremgene wrappers if needed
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

n = [20 1180 2360 3540 4700 5880 7060 8220 9400 10580];
tol = 1e-4;
weights = ones(numel(model.rxns), 1);

sprxns={}; sp2rxns={}; sp3rxns={}; swRrxns={}; swWRrxns={}; fcrxns={};
sptimes=[]; sp2times=[]; sp3times=[]; swRtimes=[]; swWRtimes=[]; fctimes=[];
spLPS=[]; sp2LPS=[]; swRLPS=[]; swWRLPS=[]; fcLPS=[];
cores={};

ModelQuality = struct();
ModelQuality.name = {};
ModelQuality.fault = {};
for i = 1:numel(n)
    core = sort(randsample(numel(model.rxns), n(i)));
    cores{i} = core;
    core_rxns = model.rxns(core);

    % Fastcore (removeUnusedGenes disabled)
    tic
    [m,~,~,~,LPs] = fastcore_noremgene(model, core, tol);
    time = toc;
    fcrxns{i} = m.rxns;
    fctimes(i) = time;
    fcLPS(i) = LPs;
    ModelQuality = checkModelQuality(ModelQuality, m, core_rxns, ['FC_', num2str(i)], tol);

    % SPECTRA_ME
    tic
    [m,LPs] = spectraME(model, core, tol);
    time = toc;
    sprxns{i} = m.rxns;
    sptimes(i) = time;
    spLPS(i) = LPs;
    ModelQuality = checkModelQuality(ModelQuality, m, core_rxns, ['SP_', num2str(i)], tol);

    % SPECTRA_ME2
    tic
    [m,LPs] = spectraME2(model, core, tol);
    time = toc;
    sp2rxns{i} = m.rxns;
    sp2times(i) = time;
    sp2LPS(i) = LPs;
    ModelQuality = checkModelQuality(ModelQuality, m, core_rxns, ['SP2_', num2str(i)], tol);

    % Swiftcore with reduction (removeUnusedGenes disabled)
    tic
    [m,~,LPs] = swiftcore_noremgene(model, core, weights, 1e-10, 1);
    time = toc;
    swRrxns{i} = m.rxns;
    swRtimes(i) = time;
    swRLPS(i) = LPs;
    ModelQuality = checkModelQuality(ModelQuality, m, core_rxns, ['SWr_', num2str(i)], tol);

    % Swiftcore without reduction (removeUnusedGenes disabled)
    tic
    [m,~,LPs] = swiftcore_noremgene(model, core, weights, 1e-10, 0);
    time = toc;
    swWRrxns{i} = m.rxns;
    swWRtimes(i) = time;
    swWRLPS(i) = LPs;
    ModelQuality = checkModelQuality(ModelQuality, m, core_rxns, ['SWwr_', num2str(i)], tol);
end
save(sprintf('Results_SPECTRA_ME_Runtime_rep%d', rep))
