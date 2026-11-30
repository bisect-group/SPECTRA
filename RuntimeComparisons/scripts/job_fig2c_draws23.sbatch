#!/bin/bash
#SBATCH --job-name=fig2c_d23
#SBATCH --account=def-mahadeva_cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=01:15:00
#SBATCH --array=1-20
#SBATCH --output=/scratch/pavan/fig2_v2_paper/logs/fig2c_d23_%A_%a.out
#SBATCH --error=/scratch/pavan/fig2_v2_paper/logs/fig2c_d23_%A_%a.err

set -euo pipefail
module load matlab/2023b.2 gurobi/11.0.3 scipy-stack/2024a
export GUROBI_PATH="${GUROBI_HOME}"

cd /scratch/pavan/fig2_v2_paper
sleep $(( SLURM_ARRAY_TASK_ID * 3 ))

matlab -nodisplay -nosplash -singleCompThread \
       -batch "addpath('/scratch/pavan/fig2_v2_paper/scripts'); run_fig2c_single_draw(${SLURM_ARRAY_TASK_ID});"
