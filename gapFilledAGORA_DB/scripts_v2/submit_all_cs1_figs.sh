#!/bin/bash
#SBATCH --account=def-mahadeva
#SBATCH --job-name=cs1_figs_final
#SBATCH --cpus-per-task=4
#SBATCH --mem=14G
#SBATCH --time=00:25:00
#SBATCH --output=/home/pavan/scratch/q_4_2/logs/cs1_figs_final_%j.out
#SBATCH --error=/home/pavan/scratch/q_4_2/logs/cs1_figs_final_%j.err

set -euo pipefail

module load python/3.11 scipy-stack

virtualenv --no-download --system-site-packages "$SLURM_TMPDIR/venv_figs"
source "$SLURM_TMPDIR/venv_figs/bin/activate"
pip install --no-index --upgrade scikit_learn seaborn

export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
export MKL_NUM_THREADS=4

echo "=== Step 1: Generating Fig. 3b (gapFillAGORA) & Data_S9 ==="
python3 /home/pavan/scratch/q_4_2/scripts/render_fig3b_phylo_fir.py

echo "=== Step 2: Generating Fig. 3a, Fig. 3c, & Case Study 1 SI Figures ==="
python3 /home/pavan/scratch/q_4_2/scripts/render_fig3ac_and_si_fir.py

echo "=== ALL DONE ==="
ls -lh /home/pavan/scratch/q_4_2/figs_final/
