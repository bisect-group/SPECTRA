#!/bin/bash
#SBATCH --job-name=fig2b_v2
#SBATCH --account=def-mahadeva_cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:30:00
#SBATCH --array=0-11
#SBATCH --output=/scratch/pavan/fig2_v2_paper/logs/fig2b_%A_%a.out
#SBATCH --error=/scratch/pavan/fig2_v2_paper/logs/fig2b_%A_%a.err

set -euo pipefail
module load matlab/2023b.2 gurobi/11.0.3 scipy-stack/2024a
export GUROBI_PATH="${GUROBI_HOME}"

cd /scratch/pavan/fig2_v2_paper
TASK_IDX=$(( SLURM_ARRAY_TASK_ID + 1 ))
echo "=== Starting Fig2b task ${TASK_IDX} on $(hostname) at $(date) ==="
sleep $(( SLURM_ARRAY_TASK_ID * 5 ))

matlab -nodisplay -nosplash -singleCompThread \
       -batch "addpath('/scratch/pavan/fig2_v2_paper/scripts'); run_fig2b_ccme_task(${TASK_IDX});"
echo "=== Completed Fig2b task ${TASK_IDX} at $(date) ==="
