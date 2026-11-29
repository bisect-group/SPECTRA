% Executes every live script (.mlx) in this directory in a clean base
% workspace and exports it to HTML for the Sphinx documentation build.
%
% USAGE:
%
%    run mlx2html.m
%
% NOTE:
%    Rebuild .mlx files from src/Tutorial_*.txt via mkmlx.py first, then run
%    this script under an active display (e.g., xvfb-run -a matlab -batch ...)
%    with COBRA Toolbox initialized and SPECTRA/src on the MATLAB path.

exportAllLiveScripts(fileparts(mfilename('fullpath')));


function exportAllLiveScripts(here)
spectraSrc = fullfile(fileparts(fileparts(here)), 'src');
if exist(spectraSrc, 'dir')
    addpath(genpath(spectraSrc));
end

scripts = dir(fullfile(here, '*.mlx'));
[~, order] = sort({scripts.name});
scripts = scripts(order);

origDir = pwd;
cleanupObj = onCleanup(@() cd(origDir)); %#ok<NASGU>

for k = 1:numel(scripts)
    name = scripts(k).name;
    mlxPath = fullfile(here, name);
    htmlPath = fullfile(here, [erase(name, '.mlx') '.html']);
    fprintf('[%d/%d] executing and exporting %s ...\n', k, numel(scripts), name);
    cd(here);
    evalin('base', 'clearvars');
    matlab.internal.liveeditor.executeAndSave(mlxPath);
    export(mlxPath, htmlPath, Format='html');
end

fprintf('%d live script(s) executed and exported.\n', numel(scripts));
end
