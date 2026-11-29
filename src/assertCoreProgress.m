function stalls = assertCoreProgress(remaining, before, stalls, tol, limit)
% Halts an iterative core-direction loop that makes no progress across consecutive rounds.
%
% USAGE:
%   stalls = assertCoreProgress(remaining, before, stalls, tol, limit)
%
% INPUTS:
%   remaining: Logical mask of unsettled core reactions.
%   before:    Count of unsettled core reactions at the start of the round.
%   stalls:    Number of consecutive rounds that settled zero reactions.
%
% OPTIONAL INPUTS:
%   tol:       Active flux threshold reported in the error message (Default: NaN).
%   limit:     Maximum consecutive stalled rounds allowed before raising an error
%              (Default: 3).
%
% OUTPUTS:
%   stalls:    Updated stall counter (reset to 0 when progress was made).
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: spectraME, spectraCCME, minimalReactome

if nargin < 4 || isempty(tol)
    tol = NaN;
end
if nargin < 5 || isempty(limit)
    limit = 3;
end

if sum(remaining) < before
    stalls = 0;
    return
end

stalls = stalls + 1;
if stalls < limit
    return
end

at = find(remaining, 3);
error('spectra:stalledCore', ...
    ['The direction phase has gone %d rounds without getting any of the ' ...
     '%d remaining core reactions above tol=%g. Their flux is feasible ' ...
     'but below the threshold, which no further round can change, so the ' ...
     'loop would run forever. Either tol is higher than these reactions ' ...
     'can carry, or something caps them: a coupling constraint pins every ' ...
     'reaction of a unit whose anchor cannot grow to couplingThreshold. ' ...
     'The first few are reactions %s. spectraCCME drops core reactions ' ...
     'that cannot carry flux and reports them as BlockedCoreRxns.'], ...
    stalls, sum(remaining), tol, mat2str(at(:)'));
end
