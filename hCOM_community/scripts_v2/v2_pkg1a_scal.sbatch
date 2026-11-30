#!/bin/bash
#SBATCH --account=def-mahadeva_cpu
#SBATCH --job-name=v2_p1ascal
#SBATCH --array=1-12
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/pavan/q_4_3/logs_v2/p1ascal_%A_%a.out
#SBATCH --error=/scratch/pavan/q_4_3/logs_v2/p1ascal_%A_%a.err

module load StdEnv/2023 matlab/2023b.2 gurobi/11.0.3
export OMP_NUM_THREADS=4
cd /scratch/pavan/q_4_3/scripts_v2
matlab -batch "run_v2_pkg1a_scaling(str2double(getenv('SLURM_ARRAY_TASK_ID')))"
