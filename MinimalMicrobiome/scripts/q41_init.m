function q41_init(nThreads)
% Initialize COBRA Toolbox, Gurobi 11, SPECTRA, and external competitor backends on fir.
if nargin < 1 || isempty(nThreads)
    nThreads = str2double(getenv('GRB_THREADS'));
    if isnan(nThreads) || nThreads < 1
        nThreads = 4;
    end
end

cobraRoot   = '/scratch/pavan/cobratoolbox';
spectraRoot = '/scratch/pavan/q_4_1/SPECTRA';
scriptsDir  = '/scratch/pavan/q_4_1/scripts';

origPwd = pwd;
cd(cobraRoot);
initCobraToolbox(false, 'agent');
cd(origPwd);

changeCobraSolver('gurobi', 'all', 0);
changeCobraSolverParams('LP',   'feasTol', 1e-9);
changeCobraSolverParams('LP',   'optTol',  1e-9);
changeCobraSolverParams('MILP', 'feasTol', 1e-9);
changeCobraSolverParams('MILP', 'optTol',  1e-9);
changeCobraSolverParams('MILP', 'intTol',  1e-9);

addpath(genpath(fullfile(spectraRoot, 'src')));
addpath(fullfile(scriptsDir, 'minmicro_backend'));
addpath(scriptsDir);

fprintf('=== q41_init complete on %s ===\n', char(java.net.InetAddress.getLocalHost.getHostName));
fprintf('  MATLAB:             %s\n', version);
fprintf('  GRB_THREADS:        %d\n', nThreads);
fprintf('  spectraME:          %s\n', which('spectraME'));
fprintf('  minimalMicrobiome:  %s\n', which('minimalMicrobiome'));
fprintf('  minMicrobiome (ext):%s\n', which('minMicrobiome'));
fprintf('  createCommModel:    %s\n', which('createCommModel'));
end
