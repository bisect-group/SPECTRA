#!/bin/bash
#SBATCH --job-name=fin_30del_v2
#SBATCH --account=def-mahadeva
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=/home/pavan/scratch/q_4_2/logs/finalize_30del_v2_%j.out
#SBATCH --error=/home/pavan/scratch/q_4_2/logs/finalize_30del_v2_%j.err

set -euo pipefail
cd /home/pavan/scratch/q_4_2
echo "=== 1. Verifying model counts ==="
for d in Gapfilled_fastGapFill_unweighted_30 Gapfilled_fastGapFill_weighted_30 Gapfilled_minNetLP_unweighted_30 Gapfilled_minNetLP_weighted_30 Gapfilled_minNetMILP_unweighted_30 Gapfilled_minNetMILP_weighted_30; do
  echo "${d}: $(ls ${d} | wc -l)"
done

echo "=== 2. Zipping updated minNetMILP folders ==="
rm -f zips/GapfilledModels_minNetMILP_unweighted_30.zip zips/GapfilledModels_minNetMILP_CLEAN_30.zip
zip -r -q zips/GapfilledModels_minNetMILP_unweighted_30.zip Gapfilled_minNetMILP_unweighted_30 &
PID1=$!
zip -r -q zips/GapfilledModels_minNetMILP_CLEAN_30.zip Gapfilled_minNetMILP_weighted_30 &
PID2=$!
wait ${PID1} ${PID2}
ls -lh zips/GapfilledModels_minNetMILP_*.zip

echo "=== 3. Running MATLAB aggregate_all_30del() ==="
module load matlab/2023b.2
cd /home/pavan/scratch/q_4_2/scripts
matlab -nodisplay -nosplash -r "try, aggregate_all_30del(); catch ME, disp(getReport(ME)); exit(1); end; exit(0);"

echo "=== 4. Running Python plot_30del_performance.py ==="
module load python/3.11 scipy-stack
python3 /home/pavan/scratch/q_4_2/scripts/plot_30del_performance.py
echo "=== ALL DONE ==="
