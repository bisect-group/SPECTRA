#!/bin/bash
#SBATCH --job-name=si_toys_v2
#SBATCH --account=def-mahadeva_cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --output=/scratch/pavan/fig2_v2_paper/logs/si_toys_%j.out
#SBATCH --error=/scratch/pavan/fig2_v2_paper/logs/si_toys_%j.err

set -euo pipefail
module load matlab/2023b.2 gurobi/11.0.3 scipy-stack/2024a
export GUROBI_PATH="${GUROBI_HOME}"

cd /scratch/pavan/fig2_v2_paper
echo "=== Starting SI Toy Network Audit on $(hostname) at $(date) ==="
matlab -nodisplay -nosplash -singleCompThread \
       -batch "addpath('/scratch/pavan/fig2_v2_paper/scripts'); run_all_si_toys();"
echo "=== Completed SI Toy Network Audit at $(date) ==="
