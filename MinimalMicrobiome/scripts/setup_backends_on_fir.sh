#!/usr/bin/env bash
set -euo pipefail

BASE="/scratch/pavan/q_4_1"
VENDOR="${BASE}/vendor"
MM_DIR="${BASE}/scripts/minmicro_backend"

mkdir -p "${MM_DIR}"

cp "${VENDOR}/minMicrobiome/minMicrobiome.m" "${MM_DIR}/minMicrobiome.m"
sed -i "s/modelCom.rxns(n_rB), c, u);/modelCom.rxns(n_rB), c, u); if toc(startTime)>time_budget, disp('Time budget exceeded during coupling!'); supp_out.elapsedTime = toc(startTime); return; end;/" "${MM_DIR}/minMicrobiome.m"
sed -i "s/gr_max = res_Com.f; gr_ind = res_Com.v(bm);/if isempty(res_Com.v) || res_Com.stat ~= 1, disp('Coupled community infeasible!'); supp_out.elapsedTime = toc(startTime); return; end; gr_max = res_Com.f; gr_ind = res_Com.v(bm);/" "${MM_DIR}/minMicrobiome.m"
sed -i "s/while(l>maxMILP && ii<=n_org_actual && del_rounds<max_del_rounds)/while(l>maxMILP \&\& ii<=n_org_actual \&\& del_rounds<max_del_rounds \&\& toc(startTime)<=time_budget)/" "${MM_DIR}/minMicrobiome.m"
sed -i "s/if l>milp_max/if toc(startTime)>time_budget, disp('Time budget exceeded during deletion walk!'); supp_out.elapsedTime = toc(startTime); break; end; if l>milp_max/" "${MM_DIR}/minMicrobiome.m"
sed -i "s/supp_out.scfa_minMicrobiome(end+1) = solutionPert_model_scfa_calc.obj;/if isempty(solutionPert_model_scfa_calc.obj), supp_out.scfa_minMicrobiome(end+1) = 0; else, supp_out.scfa_minMicrobiome(end+1) = solutionPert_model_scfa_calc.obj; end/" "${MM_DIR}/minMicrobiome.m"
sed -i "s/getOpt(options, 'spATPM',    {})/getOpt(options, 'spATPM',    [])/" "${MM_DIR}/createCommModel.m"

# COBRA 3 compatibility shim: upstream minMicrobiome calls buildLPproblemFromModel(model) with 1 arg
cat > "${MM_DIR}/buildLPproblemFromModel.m" << 'EOF'
function optProblem = buildLPproblemFromModel(model, verify)
if nargin < 2 || isempty(verify)
    verify = false;
end
optProblem = buildOptProblemFromModel(model, verify);
end
EOF

echo "Backend configured cleanly in ${MM_DIR}"
