#!/bin/bash
#SBATCH --job-name=q424_clust
#SBATCH --account=def-mahadeva
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output=/home/pavan/scratch/q_4_2/logs/q424_clust_%j.out
#SBATCH --error=/home/pavan/scratch/q_4_2/logs/q424_clust_%j.err

set -euo pipefail
module load python/3.11 scipy-stack
export OMP_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=8
python3 /home/pavan/scratch/q_4_2/scripts/run_q424_taxonomic_clustering.py
