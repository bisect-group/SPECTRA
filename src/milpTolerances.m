function params = milpTolerances(solverTol)
% Returns per-solve feasibility, optimality, and integrality tolerances for solveCobraMILP.
%
% USAGE:
%   params = milpTolerances(solverTol)
%
% OPTIONAL INPUTS:
%   solverTol: Positive scalar applied to feasTol, optTol, and intTol, or
%              'default' to return {} and keep active COBRA session tolerances
%              (Default when omitted or []: feasTol = 1e-8, optTol = 1e-8,
%              intTol = 1e-9).
%
% OUTPUTS:
%   params:    Cell array {'feasTol', ft, 'optTol', ot, 'intTol', it} for
%              solveCobraMILP, or {} when solverTol is 'default'.
%
% NOTE:
%   Passing tolerances per solve leaves global COBRA solver settings untouched.
%   Values below 1e-9 are raised to 1e-9 with a warning, since Gurobi and CPLEX
%   reject smaller tolerances.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: lpTolerances, minNet, tradeOff, solveCobraMILP

FLOOR = 1e-9;

if nargin < 1 || isempty(solverTol)
    params = {'feasTol', 1e-8, 'optTol', 1e-8, 'intTol', FLOOR};
    return
end
if (ischar(solverTol) || (isstring(solverTol) && isscalar(solverTol))) && ...
        strcmpi(solverTol, 'default')
    params = {};
    return
end
if ~isnumeric(solverTol) || ~isscalar(solverTol) || ~isfinite(solverTol) || ...
        solverTol <= 0
    error('milpTolerances:badSolverTol', ...
        'solverTol must be a positive finite scalar or ''default''.');
end
if solverTol < FLOOR
    warning('milpTolerances:belowFloor', ...
        ['The solver tolerance cannot go below %.0e, so %.0e has been ' ...
         'raised to it. Asking for less would have the solver keep its ' ...
         'own tolerance instead, which is looser than either.'], ...
        FLOOR, solverTol);
    solverTol = FLOOR;
end

params = {'feasTol', solverTol, 'optTol', solverTol, 'intTol', solverTol};
end
