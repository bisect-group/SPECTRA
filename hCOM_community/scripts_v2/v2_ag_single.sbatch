#!/bin/bash
#SBATCH --account=def-mahadeva_cpu
#SBATCH --job-name=v2_ag_sng
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:30:00
#SBATCH --output=/scratch/pavan/q_4_3/logs_v2/ag_sng_%j.out
#SBATCH --error=/scratch/pavan/q_4_3/logs_v2/ag_sng_%j.err

module load StdEnv/2023 matlab/2023b.2 gurobi/11.0.3
export OMP_NUM_THREADS=1
cd /scratch/pavan/q_4_3/scripts_v2
matlab -batch "run_v2_agora_main('SINGLE_ALL')"
