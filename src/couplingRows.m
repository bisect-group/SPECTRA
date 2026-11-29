function [A, b, csense] = couplingRows(model, nAux, useCoupling)
% Extracts linear coupling constraints from a COBRA model as padded matrix rows.
%
% USAGE:
%   [A, b, csense] = couplingRows(model, nAux, useCoupling)
%
% INPUTS:
%   model:       COBRA model structure with optional coupling fields C, d, dsense.
%
% OPTIONAL INPUTS:
%   nAux:        Number of auxiliary variables appended after the n flux columns
%                (Default: 0).
%   useCoupling: Whether to include model.C, d, dsense rows (Default: false).
%
% OUTPUTS:
%   A:           Sparse matrix [C, 0] of size (nCtrs x (n + nAux)), or empty
%                (0 x (n + nAux)) when useCoupling is false or model.C is absent.
%   b:           Right-hand side column vector (nCtrs x 1).
%   csense:      Constraint sense column vector ('L', 'G', or 'E' per row).
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%
% .. See also: coupleRxnList2Rxn, minNet, tradeOff, optimBiomass

if nargin < 2 || isempty(nAux)
    nAux = 0;
end
if nargin < 3 || isempty(useCoupling)
    useCoupling = false;
end
n = numel(model.rxns);

if ~useCoupling || ~isfield(model, 'C') || isempty(model.C)
    A = sparse(0, n + nAux);
    b = zeros(0, 1);
    csense = repmat('L', 0, 1);
    return
end

C = model.C;
if size(C, 2) ~= n
    error('couplingRows:badC', ...
        ['model.C has %d columns but the model has %d reactions, so the ' ...
         'coupling constraints cannot be read.'], size(C, 2), n);
end
nCtrs = size(C, 1);

if ~isfield(model, 'd') || numel(model.d) ~= nCtrs
    error('couplingRows:badD', ...
        ['model.d must hold one right-hand side per coupling constraint, ' ...
         'that is %d of them.'], nCtrs);
end
if ~isfield(model, 'dsense') || numel(model.dsense) ~= nCtrs
    error('couplingRows:badDsense', ...
        ['model.dsense must hold one direction per coupling constraint, ' ...
         'that is %d of them.'], nCtrs);
end

A = [sparse(C), sparse(nCtrs, nAux)];
b = reshape(model.d, [], 1);
csense = reshape(model.dsense, [], 1);
end
