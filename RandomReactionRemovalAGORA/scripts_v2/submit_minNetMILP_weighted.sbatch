#!/bin/bash
#SBATCH --job-name=mmilp_wcl_30
#SBATCH --account=def-mahadeva
#SBATCH --array=1-33
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=11:55:00
#SBATCH --output=/home/pavan/scratch/q_4_2/logs/slurm_mmilp_wcl_%A_%a.out
#SBATCH --error=/home/pavan/scratch/q_4_2/logs/slurm_mmilp_wcl_%A_%a.err

set -euo pipefail
module load matlab/2023b.2
module load gurobi/11.0.3
export GUROBI_PATH="${GUROBI_HOME}"
export GUROBI_MATLAB_DIR="${GUROBI_HOME}/matlab"
export COBRA_SRC="${HOME}/scratch/cobratoolbox"
export GRB_THREADS=1

cd "${HOME}/scratch/q_4_2/scripts"
matlab -singleCompThread -nodisplay -nosplash -r "try, run_spectrame_chunk('minNetMILP', 'weighted', ${SLURM_ARRAY_TASK_ID}, 200); catch ME, disp(getReport(ME)); exit(1); end; exit(0);"
