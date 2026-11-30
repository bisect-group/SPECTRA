#!/bin/bash
#SBATCH --account=def-mahadeva_cpu
#SBATCH --job-name=v2_cm104s
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/pavan/q_4_3/logs_v2/cm104_saf_%j.out
#SBATCH --error=/scratch/pavan/q_4_3/logs_v2/cm104_saf_%j.err

set -euo pipefail
module load StdEnv/2023 matlab/2023b.2 gurobi/11.0.3
cd /scratch/pavan/q_4_3/scripts_v2
matlab -nodisplay -nosplash -r "try, run_v2_commit_k104('safeguarded'); exit(0); catch e, disp(getReport(e,'extended')); exit(1); end"
