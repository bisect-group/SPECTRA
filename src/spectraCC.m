function [ConsReacIDS,LPS] = spectraCC(model,tol,consistencyType,seed,detectionCutoff,useCoupling,solverTol)
% Identifies flux-consistent reactions in a metabolic model.
%
% USAGE:
%   [ConsReacIDS, LPS] = spectraCC(model, tol, consistencyType, seed, detectionCutoff, useCoupling, solverTol)
%
% INPUTS:
%   model:           COBRA model structure.
%
% OPTIONAL INPUTS:
%   tol:             Target minimum absolute flux driven by the forward and
%                    reverse consistency LPs (Default: 1e-4).
%   consistencyType: 'stoichiometry' for steady state (S*v = 0, default) or
%                    'topology' for metabolic accumulation (S*v >= 0).
%   seed:            RNG seed for reproducible random LP objective weights
%                    (Default: []).
%   detectionCutoff: Minimum absolute flux at which a reaction is marked
%                    consistent (Default: 0.99*tol). Pass the active solver
%                    feasibility tolerance to count any nonzero flux.
%   useCoupling:     Honor linear coupling constraints model.C, d, dsense
%                    (Default: false).
%   solverTol:       LP feasibility and optimality tolerance passed per solve,
%                    or 'default' to keep active COBRA session tolerances
%                    (Default: 1e-9).
%
% OUTPUTS:
%   ConsReacIDS:     Indices of flux-consistent reactions in model.rxns.
%   LPS:             Total number of LPs solved.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras

if ~exist('tol', 'var') || isempty(tol)
    tol =1e-4;    
end
if ~exist('consistencyType', 'var') || isempty(consistencyType)
    consistencyType = 'stoichiometry';
end
if ~exist('detectionCutoff', 'var') || isempty(detectionCutoff)
    detectionCutoff = 0.99*tol;
end
if ~exist('useCoupling', 'var') || isempty(useCoupling)
    useCoupling = false;
end
if ~exist('solverTol', 'var')
    solverTol = [];
end
% Seeding is opt-in. Without a seed the objective coefficients are drawn
% exactly as before, so published results stay reproducible.
if exist('seed', 'var') && ~isempty(seed)
    rng(seed);
end

[~,n] = size(model.S);
IrR = model.ub<=0; % reactions irreversible in reverse direction
temp = model.ub(IrR);
model.S(:,IrR) = -model.S(:,IrR);
% A coupling constraint is written over the same fluxes, so flipping a
% reaction's column in S without flipping it in C would silently change
% what the constraint says about that reaction.
if isfield(model,'C') && ~isempty(model.C)
    model.C(:,IrR) = -model.C(:,IrR);
end
model.ub(IrR) = -1*model.lb(IrR);
model.lb(IrR) = -1*temp;
rev = ones(n,1);
rev(model.lb>=0) = 0;
model.rev=rev;
LPS=0;
prev_rxns = false(numel(model.rxns),1);
temp_core = true(numel(model.rxns),1);

if strcmp(consistencyType,'stoichiometry')
    steadystate = 1;
elseif strcmp(consistencyType,'topology')
    steadystate = 0;
else
    error('spectraCC:badConsistencyType', ...
        ['consistencyType must be ''stoichiometry'' or ''topology'', ' ...
         'not ''%s''.'], consistencyType);
end

while sum(temp_core)~=sum(prev_rxns)
    prev_rxns = temp_core;
    LPS = LPS+2;
    iterWeights = zeros(n,1);
    iterWeights(temp_core) = unifrnd(1,1.1,sum(temp_core),1);
    [flux1,~] = forwardcc(model,temp_core,tol,steadystate,useCoupling,solverTol,iterWeights);
    temp_core(abs(flux1)>=detectionCutoff)=false;
    [flux2,~] = reverse(model,temp_core,tol,steadystate,useCoupling,solverTol,iterWeights);
    temp_core(abs(flux2)>=detectionCutoff)=false;
end

ConsReacIDS=setdiff(1:numel(model.rxns),find(temp_core))';