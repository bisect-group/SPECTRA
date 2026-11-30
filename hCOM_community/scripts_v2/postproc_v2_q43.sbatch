#!/bin/bash
#SBATCH --job-name=v2_q43_plot
#SBATCH --account=def-mahadeva_cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/scratch/pavan/q_4_3/logs_v2/plot_v2_%j.out
#SBATCH --error=/scratch/pavan/q_4_3/logs_v2/plot_v2_%j.err

module load StdEnv/2023 python/3.11 scipy-stack

python3 - << 'EOF'
import os
import numpy as np
import pandas as pd

RES = "/scratch/pavan/q_4_3/results_v2"
FIG = os.path.join(RES, "figures")
os.makedirs(FIG, exist_ok=True)

# 1. Build k=104 scaling_task_13.csv from V2 SPECTRA k=104 + fresh V2 COMMIT k=104 runs & aggregate k=5..104
scal_d = os.path.join(RES, "pkg1_hcom_scaling")
t13_p = os.path.join(scal_d, "scaling_task_13.csv")
t13_parts = []
for fn in ["scaling_k104_comm_bio_lp.csv", "scaling_k104_comm_bio_milp.csv",
           "scaling_task_13_actual.csv", "scaling_task_13_safeguarded.csv"]:
    fp = os.path.join(scal_d, fn)
    if os.path.exists(fp):
        t13_parts.append(pd.read_csv(fp))
if t13_parts:
    t13_new = pd.concat(t13_parts, ignore_index=True).drop_duplicates(
        subset=["k", "rep", "Method", "Permutations_P"], keep="last")
    t13_new.to_csv(t13_p, index=False)
    print("Rebuilt scaling_task_13.csv:", list(zip(t13_new["Method"], t13_new["Permutations_P"], t13_new["TotalAddedNonEX"])))

# 1b. Merge AGORA93 Actual + Safeguarded COMMIT CSVs cleanly
ag_cm_d = os.path.join(RES, "pkg1_agora_commit")
if os.path.exists(ag_cm_d):
    sa_f = os.path.join(ag_cm_d, "job4_commit_agora93_summary_actual.csv")
    ss_f = os.path.join(ag_cm_d, "job4_commit_agora93_summary_safeguarded.csv")
    if os.path.exists(sa_f) and os.path.exists(ss_f):
        s_comb = pd.concat([pd.read_csv(sa_f), pd.read_csv(ss_f)], ignore_index=True)
        s_comb.to_csv(os.path.join(ag_cm_d, "job4_commit_agora93_summary.csv"), index=False)
        s_comb.to_csv(os.path.join(FIG, "job4_commit_agora93_summary.csv"), index=False)
        print("\n=== V2 AGORA93 COMMIT Summary ===")
        print(s_comb.to_string(index=False))
    pa_f = os.path.join(ag_cm_d, "job4_commit_agora93_per_species_actual.csv")
    ps_f = os.path.join(ag_cm_d, "job4_commit_agora93_per_species_safeguarded.csv")
    if os.path.exists(pa_f) and os.path.exists(ps_f):
        p_comb = pd.concat([pd.read_csv(pa_f), pd.read_csv(ps_f)], ignore_index=True)
        p_comb.to_csv(os.path.join(ag_cm_d, "job4_commit_agora93_per_species.csv"), index=False)

csvs = [os.path.join(scal_d, f"scaling_task_{i:02d}.csv")
        for i in range(1, 14) if os.path.exists(os.path.join(scal_d, f"scaling_task_{i:02d}.csv"))]
if csvs:
    df = pd.concat([pd.read_csv(f) for f in csvs], ignore_index=True)
    df = df.drop_duplicates(subset=["k", "rep", "Method", "Permutations_P"], keep="last").reset_index(drop=True)
    df.to_csv(os.path.join(scal_d, "scaling_all_tasks_raw.csv"), index=False)
    df["SimGrowPct01"] = 100.0 * df["SimGrowSAAC01"] / df["k"]
    df["SimGrowPct1e3"] = 100.0 * df["SimGrowSAAC1e3"] / df["k"]
    df["MonoGrowPct01"] = 100.0 * df["MonoGrowSAAC01"] / df["k"]
    agg = (df.groupby(["k", "Method", "Permutations_P"], as_index=False)
           .agg(n_runs=("rep", "count"),
                AddedNonEX_mean=("TotalAddedNonEX", "mean"),
                AddedNonEX_sd=("TotalAddedNonEX", "std"),
                AddedNonEX_med=("TotalAddedNonEX", "median"),
                AddedNonEX_iqr=("TotalAddedNonEX", lambda s: float(np.subtract(*np.percentile(s, [75, 25])))),
                WallTime_mean=("WallTimeSec", "mean"),
                WallTime_sd=("WallTimeSec", "std"),
                NumLPs_mean=("NumLPs", "mean"),
                PeakRSS_MB_max=("PeakRSS_MB", "max"),
                SimGrowSAAC01_mean=("SimGrowSAAC01", "mean"),
                SimGrowPct01_mean=("SimGrowPct01", "mean"),
                SimGrowPct1e3_mean=("SimGrowPct1e3", "mean"),
                MonoGrowPct01_mean=("MonoGrowPct01", "mean"),
                CrossFedRescued01_mean=("CrossFedRescued01", "mean")))
    agg.to_csv(os.path.join(scal_d, "scaling_summary_by_k.csv"), index=False)
    agg.to_csv(os.path.join(FIG, "scaling_summary_by_k.csv"), index=False)
    print("\n=== V2 Scaling Summary by k ===")
    print(agg.to_string(index=False))

# 2. Combine CarveMe hCom 8 SPECTRA Variations (Biomass-Only + Full-Core)
cdir = os.path.join(RES, "pkg1b_carveme_fullcore")
csum_dfs, csp_dfs = [], []
for tag in ["single_bio", "single_fc", "comm_bio_lp", "comm_bio_milp", "comm_fc_lp", "comm_fc_milp"]:
    ps = os.path.join(cdir, f"carveme_v2_{tag}_summary.csv")
    pp = os.path.join(cdir, f"carveme_v2_{tag}_per_species.csv")
    if os.path.exists(ps) and os.path.exists(pp):
        csum_dfs.append(pd.read_csv(ps))
        csp_dfs.append(pd.read_csv(pp))

if csum_dfs:
    cs = pd.concat(csum_dfs, ignore_index=True).drop_duplicates(subset=["Method"], keep="last")
    cp = pd.concat(csp_dfs, ignore_index=True).drop_duplicates(subset=["Method", "Strain"], keep="last")
    cs.to_csv(os.path.join(cdir, "carveme_all8_spectra_summary.csv"), index=False)
    cp.to_csv(os.path.join(cdir, "carveme_all8_spectra_per_species.csv"), index=False)
    cs.to_csv(os.path.join(FIG, "carveme_all8_spectra_summary.csv"), index=False)
    cp.to_csv(os.path.join(FIG, "carveme_all8_spectra_per_species.csv"), index=False)
    print("\n=== V2 CarveMe 8 SPECTRA Variations Summary ===")
    print(cs.to_string(index=False))

# 3. Combine AGORA2 ConsComIncomModel 12 SPECTRA Conditions
adir = os.path.join(RES, "pkg2_agora")
asum_dfs, asp_dfs = [], []
for tag in ["SINGLE_ALL", "COMM_FC_LP", "COMM_FC_MILP", "COMM_BIO_LP", "COMM_BIO_MILP"]:
    ps = os.path.join(adir, f"agora_main_summary_{tag}.csv")
    pp = os.path.join(adir, f"agora_main_per_species_{tag}.csv")
    if os.path.exists(ps) and os.path.exists(pp):
        asum_dfs.append(pd.read_csv(ps))
        asp_dfs.append(pd.read_csv(pp))

if asum_dfs:
    asum = pd.concat(asum_dfs, ignore_index=True).drop_duplicates(subset=["Condition"], keep="last")
    asp  = pd.concat(asp_dfs, ignore_index=True).drop_duplicates(subset=["Condition", "Strain"], keep="last")
    asum.to_csv(os.path.join(adir, "job1_agora_summary.csv"), index=False)
    asp.to_csv(os.path.join(adir, "job1_agora_per_species.csv"), index=False)
    asum.to_csv(os.path.join(FIG, "job1_agora_summary.csv"), index=False)
    asp.to_csv(os.path.join(FIG, "job1_agora_per_species.csv"), index=False)
    print("\n=== V2 AGORA2 ConsComIncomModel Summary ===")
    print(asum.to_string(index=False))

# 4. Combine Unbiased Pre-Community ConsModel 8 SPECTRA Conditions
cmsum_dfs, cmsp_dfs = [], []
for tag in ["SINGLE_ALL", "COMM_SAAC_LP", "COMM_SAAC_MILP", "COMM_OPEN_LP", "COMM_OPEN_MILP"]:
    ps = os.path.join(adir, f"consmodel_summary_{tag}.csv")
    pp = os.path.join(adir, f"consmodel_per_species_{tag}.csv")
    if os.path.exists(ps) and os.path.exists(pp):
        cmsum_dfs.append(pd.read_csv(ps))
        cmsp_dfs.append(pd.read_csv(pp))

if cmsum_dfs:
    cms = pd.concat(cmsum_dfs, ignore_index=True).drop_duplicates(subset=["Condition"], keep="last")
    cmp = pd.concat(cmsp_dfs, ignore_index=True).drop_duplicates(subset=["Condition", "Strain"], keep="last")
    cms.to_csv(os.path.join(adir, "job2_consmodel_control_summary.csv"), index=False)
    cmp.to_csv(os.path.join(adir, "job2_consmodel_control_per_species.csv"), index=False)
    cms.to_csv(os.path.join(FIG, "job2_consmodel_control_summary.csv"), index=False)
    cmp.to_csv(os.path.join(FIG, "job2_consmodel_control_per_species.csv"), index=False)
    print("\n=== V2 Unbiased ConsModel Summary ===")
    print(cms.to_string(index=False))
EOF

python3 /scratch/pavan/q_4_3/scripts_v2/make_v2_q43_figures_and_stats.py
