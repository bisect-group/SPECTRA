#!/bin/bash
#SBATCH --account=def-mahadeva_cpu
#SBATCH --job-name=v2_cm_omi16c
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=09:00:00
#SBATCH --output=/scratch/pavan/q_4_3/logs_v2/cm_omi16c_%j.out
#SBATCH --error=/scratch/pavan/q_4_3/logs_v2/cm_omi16c_%j.err

if [ -f /scratch/pavan/q_4_3/results_v2/pkg2_agora/consmodel_summary_COMM_OPEN_MILP.csv ]; then
    echo "COMM_OPEN_MILP already completed; skipping."
    exit 0
fi
module load StdEnv/2023 matlab/2023b.2 gurobi/11.0.3
export OMP_NUM_THREADS=16
cd /scratch/pavan/q_4_3/scripts_v2
matlab -batch "run_v2_consmodel('COMM_OPEN_MILP')"
