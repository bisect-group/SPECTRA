function [flux,z] = forwardcc(model,core,tol,steadyState,useCoupling,solverTol,objWeights)
% Solves the forward consistency LP, driving all target reactions towards +tol.
%
% USAGE:
%   [flux, z] = forwardcc(model, core, tol, steadyState, useCoupling, solverTol, objWeights)
%
% INPUTS:
%   model:       COBRA model structure (with reverse-only reactions oriented forward).
%   core:        Logical or binary vector marking candidate reactions to test.
%   tol:         Target positive flux threshold.
%   steadyState: 1 for stoichiometric steady state (S*v = 0),
%                0 for topological accumulation (S*v >= 0).
%
% OPTIONAL INPUTS:
%   useCoupling: Honor linear coupling constraints model.C, d, dsense (Default: false).
%   solverTol:   LP feasibility and optimality tolerance, or 'default' (Default: 1e-9).
%   objWeights:  Vector (n x 1) of positive objective weights shared with reverse.
%
% OUTPUTS:
%   flux:        Reaction flux vector (n x 1), or NaN on non-optimal termination.
%   z:           Auxiliary variable values for tested reactions.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras

[m,n] = size(model.S);
n_core = sum(core);% number of core reactions

% objective
if exist('objWeights','var') && ~isempty(objWeights)
    w = reshape(objWeights(core), n_core, 1);
else
    w = unifrnd(1,1.1,n_core,1);
end
f = -1*[zeros(n,1);w];

% equalities
Aeq = [model.S, sparse(m,n_core)];
beq = zeros(m,1);
if steadyState
    csenseeq = repmat('E',m,1); % equality (For consistency based gap filling)
else
    csenseeq = repmat('G',m,1); % greater than (For topology based gap filling)
end

% inequalities
temp1 = speye(n);
temp2 = speye(n_core);
Aineq = [temp1(core,:),-1*temp2 ];
bineq = zeros(n_core,1);
csenseineq = repmat('G',n_core,1); % greater than

% bounds
lb = model.lb;
ub = model.ub;
lb = [lb;-Inf(n_core,1)];
ub = [ub; tol*ones(n_core,1)];

% coupling constraints, where the model has any
if ~exist('useCoupling','var'); useCoupling = false; end
[Acpl,bcpl,csensecpl] = couplingRows(model,n_core,useCoupling);

% Set up LP problem
LPproblem.A=[Aeq;Aineq;Acpl];
LPproblem.b=[beq;bineq;bcpl];
LPproblem.lb=lb;
LPproblem.ub=ub;
LPproblem.c=f;
LPproblem.osense=1;%minimise
LPproblem.csense = [csenseeq; csenseineq; csensecpl];

if ~exist('solverTol','var'); solverTol = []; end
lpParams = lpTolerances(solverTol);
solution = solveCobraLP(LPproblem, lpParams{:});
if solution.stat~=1
    fprintf('%s%s\n',num2str(solution.stat),' = solution.stat')
    fprintf('%s%s\n',num2str(solution.origStat),' = solution.origStat')
    warning('LP solution may not be optimal')
end
x=solution.full;

if solution.stat==1 && ~isempty(x)
    flux = x(1:n);
    z = x(n+1:end);
else
    flux=nan(n,1);
    z=nan(n_core,1);
end

