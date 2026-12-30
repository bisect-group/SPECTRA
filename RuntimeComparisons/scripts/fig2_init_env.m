function fig2_init_env(withFasterCC)
% fig2_init_env  Thread-safe, git-lock-free initialization of COBRA Toolbox,
% Gurobi 11.0.3, finalized SPECTRA, optional FASTERCC, and isolated
% fastcore_noremgene / swiftcore_noremgene wrappers (unused-gene pruning
% disabled across all compared extraction methods; Methods 5.8).

if nargin < 1 || isempty(withFasterCC)
    withFasterCC = false;
end

paperRoot   = '/scratch/pavan/fig2_v2_paper';
spectraSrc  = fullfile(paperRoot, 'SPECTRA', 'src');
wrapDir     = fullfile(paperRoot, 'no_remgene_wrappers');
cobraRoot   = '/scratch/pavan/cobratoolbox';
fasterccDir = '/scratch/pavan/rFASTCORMICS/FASTERCC';

% 1. Add Gurobi MATLAB interface
gurobiHome = getenv('GUROBI_HOME');
if isempty(gurobiHome)
    gurobiHome = getenv('EBROOTGUROBI');
end
if ~isempty(gurobiHome) && exist(fullfile(gurobiHome, 'matlab'), 'dir')
    addpath(fullfile(gurobiHome, 'matlab'));
end

% 2. Add COBRA Toolbox src + external WITHOUT git-submodule lock contention
addpath(genpath(fullfile(cobraRoot, 'src')));
addpath(genpath(fullfile(cobraRoot, 'external')));

% 3. Bootstrap isolated fastcore_noremgene.m & swiftcore_noremgene.m wrappers
%    (disabling COBRA removeUnusedGenes without modifying cobratoolbox in-place)
ensure_noremgene_wrappers(cobraRoot, wrapDir);

% 4. Add optional FASTERCC (behind SPECTRA, ahead of rFASTCORMICS RNA-seq helpers)
if withFasterCC
    rRoot = fileparts(fasterccDir);
    rnaDir1 = fullfile(rRoot, 'rFASTCORMICS for RNA-seq data', 'Scripts');
    rnaDir2 = fullfile(rRoot, 'rFASTCORMICS for RNA-seq data', 'rFASTCORMICS Website Version 2019', 'Scripts');
    if exist(rnaDir1, 'dir'), addpath(rnaDir1, '-end'); end
    if exist(rnaDir2, 'dir'), addpath(rnaDir2, '-end'); end
    addpath(fasterccDir);
end

% 5. Prepend wrappers + scripts + toy_models + SPECTRA src LAST for top precedence
addpath(wrapDir, '-begin');
addpath(fullfile(paperRoot, 'toy_models'), '-begin');
addpath(fullfile(paperRoot, 'scripts'), '-begin');
addpath(spectraSrc, '-begin'); % top-level src only (avoid src/depricated)

% 6. Initialize Gurobi for LP, MILP, QP, MIQP at default COBRA session tolerances (1e-6)
changeCobraSolver('gurobi', 'LP', 0, -1);
changeCobraSolver('gurobi', 'MILP', 0, -1);
changeCobraSolver('gurobi', 'QP', 0, -1);
changeCobraSolver('gurobi', 'MIQP', 0, -1);

[feasTol, optTol] = getCobraSolverParams('LP', {'feasTol', 'optTol'});

% 7. Strict path & LP-counter assertions
reqSpectra = {'spectraME', 'spectraME2', 'spectraCCME', 'spectraCC', ...
              'minNet', 'forward', 'forwardcc', 'reverse', 'optimBiomass', 'tradeOff', 'lpTolerances'};
for k = 1:numel(reqSpectra)
    p = which(reqSpectra{k});
    assert(~isempty(p) && startsWith(canonical_path(fileparts(p)), canonical_path(spectraSrc)), ...
        'fig2_init_env:wrongSpectraPath', '%s resolved to %s instead of %s', reqSpectra{k}, p, spectraSrc);
end

assert(nargout('fastcore_noremgene') == 5, 'fig2_init_env:fastcoreWrapperBad', ...
    'Expected 5 outputs on fastcore_noremgene, got %d (%s)', nargout('fastcore_noremgene'), which('fastcore_noremgene'));
assert(nargout('fastcc') == 4, 'fig2_init_env:fastccUnpatched', ...
    'Expected 4 outputs on fastcc, got %d (%s)', nargout('fastcc'), which('fastcc'));
assert(~isempty(which('swiftcore_noremgene')) && ~isempty(which('swiftcc')), ...
    'fig2_init_env:missingSwiftcore', 'swiftcore_noremgene/swiftcc missing from path');

if withFasterCC
    pF = which('fasterCC');
    assert(~isempty(pF) && strcmp(canonical_path(fileparts(pF)), canonical_path(fasterccDir)), ...
        'fig2_init_env:wrongFasterCC', 'fasterCC resolved to %s', pF);
    assert(nargout('fasterCC') >= 3, 'fig2_init_env:fasterCCUnpatched', ...
        'fasterCC does not have 3 outputs');
end

% 8. Warm up Gurobi MEX + license checkout once before any timed region
warmLP = struct('A', sparse([1, 1]), 'b', 1, 'csense', 'L', ...
    'lb', [0; 0], 'ub', [1; 1], 'c', [-1; -1], 'osense', 1);
wSol = solveCobraLP(warmLP);
assert(wSol.stat == 1, 'fig2_init_env:gurobiWarmupFailed', 'Gurobi warm-up LP failed (stat=%d)', wSol.stat);

fprintf('fig2_init_env OK | host=%s | matlab=%s | session feasTol=%g optTol=%g | fasterCC=%d\n', ...
    getenv('HOSTNAME'), version('-release'), feasTol, optTol, double(withFasterCC));
end

function ensure_noremgene_wrappers(cobraRoot, wrapDir)
if ~exist(wrapDir, 'dir')
    mkdir(wrapDir);
end
fcDst = fullfile(wrapDir, 'fastcore_noremgene.m');
if ~exist(fcDst, 'file')
    fcSrc = fullfile(cobraRoot, 'src', 'dataIntegration', 'transcriptomics', 'FASTCORE', 'fastcore.m');
    txt = fileread(fcSrc);
    txt = regexprep(txt, '=\s*fastcore\(', '= fastcore_noremgene(', 'once');
    txt = strrep(txt, 'tissueModel = removeUnusedGenes(tissueModel);', ...
        '% tissueModel = removeUnusedGenes(tissueModel); % disabled for like-for-like extraction timing');
    fid = fopen(fcDst, 'w'); fprintf(fid, '%s', txt); fclose(fid);
end
swDst = fullfile(wrapDir, 'swiftcore_noremgene.m');
if ~exist(swDst, 'file')
    swSrc = fullfile(cobraRoot, 'src', 'dataIntegration', 'transcriptomics', 'SWIFTCORE', 'swiftcore.m');
    txt = fileread(swSrc);
    txt = regexprep(txt, '=\s*swiftcore\(', '= swiftcore_noremgene(', 'once');
    txt = strrep(txt, 'reconstruction = removeUnusedGenes(reconstruction);', ...
        '% reconstruction = removeUnusedGenes(reconstruction); % disabled for like-for-like extraction timing');
    fid = fopen(swDst, 'w'); fprintf(fid, '%s', txt); fclose(fid);
end
end

function c = canonical_path(p)
c = char(java.io.File(p).getCanonicalPath());
end
