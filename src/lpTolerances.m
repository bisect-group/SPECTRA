function params = lpTolerances(solverTol)
% Returns per-solve feasibility and optimality tolerances for solveCobraLP.
%
% USAGE:
%   params = lpTolerances(solverTol)
%
% OPTIONAL INPUTS:
%   solverTol: Positive scalar applied to feasTol and optTol, or 'default' to
%              return {} and keep active COBRA session tolerances (Default: 1e-9).
%
% OUTPUTS:
%   params:    Cell array {'feasTol', t, 'optTol', t} for solveCobraLP, or {}
%              when solverTol is 'default'.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: milpTolerances, forward, forwardcc, reverse, minNet, optimBiomass

if nargin < 1 || isempty(solverTol)
    solverTol = 1e-9;
end
milpParams = milpTolerances(solverTol);
if isempty(milpParams)
    params = {};
else
    params = milpParams(1:4);
end
end
