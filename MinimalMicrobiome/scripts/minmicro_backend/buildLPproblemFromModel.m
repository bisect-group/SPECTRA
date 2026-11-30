function optProblem = buildLPproblemFromModel(model, verify)
if nargin < 2 || isempty(verify)
    verify = false;
end
optProblem = buildOptProblemFromModel(model, verify);
end
