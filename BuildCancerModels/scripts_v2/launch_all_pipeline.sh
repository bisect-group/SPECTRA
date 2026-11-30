#!/usr/bin/env bash
set -euo pipefail

R=/scratch/pavan/q_4_4/rerun_69d2281
mkdir -p "$R/logs" "$R/sp_chunks" "$R/models/spectra" "$R/fva" "$R/sampling/chains" "$R/results" "$R/figures"

cp /scratch/pavan/SPECTRA_review_2/scripts/sampling_tasks.txt "$R/sampling_tasks.txt"

cat << 'EOF' > "$R/submit_stage1_sp1479.sbatch"
#!/bin/bash
#SBATCH --job-name=sp69_1479
#SBATCH --account=def-mahadeva
#SBATCH --array=1-74
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/pavan/q_4_4/rerun_69d2281/logs/s1_sp_%A_%a.out
#SBATCH --error=/scratch/pavan/q_4_4/rerun_69d2281/logs/s1_sp_%A_%a.err

module load matlab/2023b.2
module load gurobi/11.0.3
export GUROBI_PATH="${GUROBI_HOME}"
cd /scratch/pavan/q_4_4/rerun_69d2281
matlab -nodisplay -nosplash -singleCompThread -batch "addpath('/scratch/pavan/q_4_4/rerun_69d2281'); run_sp_new_array(${SLURM_ARRAY_TASK_ID}, 74);"
EOF

cat << 'EOF' > "$R/submit_stage2a_fva20.sbatch"
#!/bin/bash
#SBATCH --job-name=sp69_fva20
#SBATCH --account=def-mahadeva
#SBATCH --array=1-20
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=/scratch/pavan/q_4_4/rerun_69d2281/logs/s2a_fva_%A_%a.out
#SBATCH --error=/scratch/pavan/q_4_4/rerun_69d2281/logs/s2a_fva_%A_%a.err

module load matlab/2023b.2
module load gurobi/11.0.3
export GUROBI_PATH="${GUROBI_HOME}"
cd /scratch/pavan/q_4_4/rerun_69d2281
matlab -nodisplay -nosplash -batch "addpath('/scratch/pavan/q_4_4/rerun_69d2281'); run_fva20_array(${SLURM_ARRAY_TASK_ID});"
EOF

cat << 'EOF' > "$R/submit_stage2a_summary.sbatch"
#!/bin/bash
#SBATCH --job-name=sp69_s2asum
#SBATCH --account=def-mahadeva
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --output=/scratch/pavan/q_4_4/rerun_69d2281/logs/s2a_summary_%j.out
#SBATCH --error=/scratch/pavan/q_4_4/rerun_69d2281/logs/s2a_summary_%j.err

module load python/3.11 scipy-stack
/scratch/pavan/q_4_4/plotenv/bin/python /scratch/pavan/q_4_4/rerun_69d2281/analyze_stage2a_1479_and_fsr_fea.py
EOF

cat << 'EOF' > "$R/submit_stage2b_mcmc80.sbatch"
#!/bin/bash
#SBATCH --job-name=sp69_mcmc80
#SBATCH --account=def-mahadeva
#SBATCH --array=1-80%80
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=05:00:00
#SBATCH --output=/scratch/pavan/q_4_4/rerun_69d2281/logs/s2b_mcmc_%A_%a.out
#SBATCH --error=/scratch/pavan/q_4_4/rerun_69d2281/logs/s2b_mcmc_%A_%a.err

module purge
module load matlab/2024b.1

R=/scratch/pavan/q_4_4/rerun_69d2281
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$R/sampling_tasks.txt")
export MODEL_ID=$(echo $LINE | cut -d' ' -f1)
export CHAIN=$(echo $LINE | cut -d' ' -f2)
export NSAMPLES=2500
export MAXTIME=16200
export OUTDIR="$R/sampling/chains"
export MODELDIR="$R/models/spectra"

cd "$R"
matlab -nodisplay -nosplash -nodesktop -r "try, run('$R/run_rhmc_new_chain.m'); catch e, disp(getReport(e)); exit(1); end; exit(0);"
EOF

cat << 'EOF' > "$R/submit_stage3_final.sbatch"
#!/bin/bash
#SBATCH --job-name=sp69_s3fin
#SBATCH --account=def-mahadeva
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --output=/scratch/pavan/q_4_4/rerun_69d2281/logs/s3_final_%j.out
#SBATCH --error=/scratch/pavan/q_4_4/rerun_69d2281/logs/s3_final_%j.err

module load python/3.11 scipy-stack
/scratch/pavan/q_4_4/plotenv/bin/python /scratch/pavan/q_4_4/rerun_69d2281/finalize_stage3_mcmc_and_plots.py
EOF

J1=$(sbatch --parsable "$R/submit_stage1_sp1479.sbatch")
echo "Submitted Stage 1 (1,479 SPECTRA_ME models, array 1-74): JobID=$J1"

J2A=$(sbatch --parsable --dependency=afterok:$J1 "$R/submit_stage2a_fva20.sbatch")
echo "Submitted Stage 2A (20-model FVA, array 1-20, afterok:$J1): JobID=$J2A"

J2ASUM=$(sbatch --parsable --dependency=afterok:$J2A "$R/submit_stage2a_summary.sbatch")
echo "Submitted Stage 2A Summary (1,479 stats + Fig 5c + prelim FSR/FEA, afterok:$J2A): JobID=$J2ASUM"

J2B=$(sbatch --parsable --dependency=afterok:$J1 "$R/submit_stage2b_mcmc80.sbatch")
echo "Submitted Stage 2B (80-chain RHMC MCMC sampling, array 1-80, afterok:$J1): JobID=$J2B"

J3=$(sbatch --parsable --dependency=afterok:$J2A:$J2B "$R/submit_stage3_final.sbatch")
echo "Submitted Stage 3 Final (MCMC merge + corroboration + Data S4-S6 + Fig 5d, afterok:$J2A:$J2B): JobID=$J3"

squeue -u "$USER"
