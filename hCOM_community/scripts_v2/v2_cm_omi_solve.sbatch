#!/bin/bash
#SBATCH --account=def-mahadeva_cpu
#SBATCH --job-name=v2_omi_solv
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=03:25:00
#SBATCH --output=/scratch/pavan/q_4_3/logs_v2/omi_solv_%j.out
#SBATCH --error=/scratch/pavan/q_4_3/logs_v2/omi_solv_%j.err

if [ -f /scratch/pavan/q_4_3/results_v2/pkg2_agora/consmodel_summary_COMM_OPEN_MILP.csv ]; then
    echo "COMM_OPEN_MILP already completed; skipping."
    exit 0
fi
module load StdEnv/2023 matlab/2023b.2 gurobi/11.0.3
export OMP_NUM_THREADS=8
cd /scratch/pavan/q_4_3/scripts_v2
matlab -batch "run_v2_consmodel_open_2stage('SOLVE')"
