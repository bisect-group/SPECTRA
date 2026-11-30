#!/bin/bash
#SBATCH --account=def-mahadeva_cpu
#SBATCH --job-name=v2_cm_cmi
#SBATCH --array=1-2
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/pavan/q_4_3/logs_v2/cm_cmi_%A_%a.out
#SBATCH --error=/scratch/pavan/q_4_3/logs_v2/cm_cmi_%A_%a.err

module load StdEnv/2023 matlab/2023b.2 gurobi/11.0.3
export OMP_NUM_THREADS=8
cd /scratch/pavan/q_4_3/scripts_v2
if [ "$SLURM_ARRAY_TASK_ID" -eq 1 ]; then
    MODE="COMM_SAAC_MILP"
else
    MODE="COMM_OPEN_MILP"
fi
matlab -batch "run_v2_consmodel('$MODE')"
