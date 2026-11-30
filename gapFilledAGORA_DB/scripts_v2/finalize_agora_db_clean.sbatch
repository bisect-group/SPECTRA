#!/bin/bash
#SBATCH --job-name=fin_agdb_cl
#SBATCH --account=def-mahadeva
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=/home/pavan/scratch/q_4_2/logs/finalize_agora_db_clean_%j.out
#SBATCH --error=/home/pavan/scratch/q_4_2/logs/finalize_agora_db_clean_%j.err

set -euo pipefail
cd /home/pavan/scratch/q_4_2
echo "=== 1. Verifying full AGORA2 DB model counts ==="
echo "AGORA_new_db_CLEAN:             $(ls AGORA_new_db_CLEAN | wc -l)"
echo "Gapfilled_AGORA2_DB_cons_CLEAN: $(ls Gapfilled_AGORA2_DB_cons_CLEAN | wc -l)"

echo "=== 2. Zipping AGORA_new_db_CLEAN and Gapfilled_AGORA2_DB_cons_CLEAN ==="
rm -f zips/AGORA_new_db_CLEAN.zip zips/Gapfilled_AGORA2_DB_cons_CLEAN.zip
zip -r -q zips/AGORA_new_db_CLEAN.zip AGORA_new_db_CLEAN &
PID1=$!
zip -r -q zips/Gapfilled_AGORA2_DB_cons_CLEAN.zip Gapfilled_AGORA2_DB_cons_CLEAN &
PID2=$!
wait ${PID1} ${PID2}
ls -lh zips/*AGORA*CLEAN.zip

echo "=== 3. Running MATLAB aggregate_agora_db_and_tsne() ==="
module load matlab/2023b.2
cd /home/pavan/scratch/q_4_2/scripts
matlab -nodisplay -nosplash -r "try, aggregate_agora_db_and_tsne(); catch ME, disp(getReport(ME)); exit(1); end; exit(0);"
echo "=== ALL DONE ==="
