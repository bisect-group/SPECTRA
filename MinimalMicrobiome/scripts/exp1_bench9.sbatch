#!/bin/bash
#SBATCH --job-name=q41_e1_b9
#SBATCH --account=def-mahadeva
#SBATCH --array=1-8
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/pavan/q_4_1/logs/exp1_bench9_%A_%a.out
#SBATCH --error=/scratch/pavan/q_4_1/logs/exp1_bench9_%A_%a.err

set -euo pipefail
module load matlab/2023b.2
module load gurobi/11.0.3
export GUROBI_PATH="${GUROBI_HOME}"
export GUROBI_MATLAB_DIR="${GUROBI_HOME}/matlab"
export COBRA_SRC="${HOME}/scratch/cobratoolbox"
export GRB_THREADS=4

cd /scratch/pavan/q_4_1/scripts
matlab -nodisplay -nosplash -r "try, run_exp1_microbiome('bench9_task', ${SLURM_ARRAY_TASK_ID}); exit(0); catch ME, disp(getReport(ME, 'extended')); exit(1); end"
