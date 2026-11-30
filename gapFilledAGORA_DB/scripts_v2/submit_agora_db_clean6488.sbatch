#!/bin/bash
#SBATCH --job-name=agdb_cl6488
#SBATCH --account=def-mahadeva
#SBATCH --array=1-109
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=11:50:00
#SBATCH --output=/home/pavan/scratch/q_4_2/logs/slurm_agdb_cl6488_%A_%a.out
#SBATCH --error=/home/pavan/scratch/q_4_2/logs/slurm_agdb_cl6488_%A_%a.err

set -euo pipefail
module load matlab/2023b.2
module load gurobi/11.0.3
export GUROBI_PATH="${GUROBI_HOME}"
export GUROBI_MATLAB_DIR="${GUROBI_HOME}/matlab"
export COBRA_SRC="${HOME}/scratch/cobratoolbox"

cd "${HOME}/scratch/q_4_2/run_env_16thr"
matlab -nodisplay -nosplash -r "try, addpath('${HOME}/scratch/q_4_2/scripts'); run_agora_db_gapfill_chunk('clean6488', ${SLURM_ARRAY_TASK_ID}, 60); catch ME, disp(getReport(ME)); exit(1); end; exit(0);"
