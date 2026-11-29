function [flux,z] = reverse(model,core,tol,steadyState,useCoupling,solverTol,objWeights)
% Solves the reverse LP, driving reversible target reactions towards -tol.
%
% USAGE:
%   [flux, z] = reverse(model, core, tol, steadyState, useCoupling, solverTol, objWeights)
%
% INPUTS:
%   model:       COBRA model structure (with reverse-only reactions oriented forward).
%   core:        Logical or binary vector marking candidate reactions to test.
%   tol:         Target flux magnitude threshold.
%   steadyState: 1 for stoichiometric steady state (S*v = 0),
%                0 for topological accumulation (S*v >= 0).
%
% OPTIONAL INPUTS:
%   useCoupling: Honor linear coupling constraints model.C, d, dsense (Default: false).
%   solverTol:   LP feasibility and optimality tolerance, or 'default' (Default: 1e-9).
%   objWeights:  Vector (n x 1) of positive objective weights shared with forward/forwardcc.
%
% OUTPUTS:
%   flux:        Reaction flux vector (n x 1), or NaN on non-optimal termination.
%   z:           Auxiliary variable values for reversible target reactions.
%
% .. Author:
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras

[m,n] = size(model.S);
rev_core = model.rev & core; % reversible core reactions
n_rev_core = sum(rev_core);% number of reversible core reactions


% objective
if exist('objWeights','var') && ~isempty(objWeights)
    w = reshape(objWeights(rev_core), n_rev_core, 1);
else
    w = unifrnd(1,1.1,n_rev_core,1);
end
f = [zeros(n,1);w];

% equalities
Aeq = [model.S, sparse(m,n_rev_core)];
beq = zeros(m,1);
if steadyState
    csenseeq = repmat('E',m,1); % equality (For consistency based gap filling)
else
    csenseeq = repmat('G',m,1); % greater than (For topology based gap filling)
end

% inequalities
temp1 = speye(n);
temp2 = speye(n_rev_core);
Aineq = [temp1(rev_core,:),-1*temp2 ];
bineq = zeros(n_rev_core,1);
csenseineq = repmat('L',n_rev_core,1); % lesser than

% bounds
lb = model.lb;
ub = model.ub;
lb = [lb;-tol*ones(n_rev_core,1)];
ub = [ub; Inf(n_rev_core,1)];

% coupling constraints, where the model has any
if ~exist('useCoupling','var'); useCoupling = false; end
[Acpl,bcpl,csensecpl] = couplingRows(model,n_rev_core,useCoupling);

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
    z=nan(n_rev_core,1);
end

