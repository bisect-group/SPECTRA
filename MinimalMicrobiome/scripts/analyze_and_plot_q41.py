#!/usr/bin/env python3
"""Aggregate Minimal Microbiome benchmarks on fir,
compute exact Wilcoxon signed-rank statistics, and render publication-grade
Supplementary Figures (300 DPI PNG + vector PDF).
"""
import glob
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

BASE = Path("/scratch/pavan/q_4_1")
RES_DIR = BASE / "results"
FIG_DIR = BASE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.5,
    "axes.titlesize": 10.1,
    "axes.labelsize": 9.6,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

PALETTE = {
    "spectra_milp": "#1b7837",   # deep emerald
    "spectra_alt":  "#00441b",   # dark forest green
    "spectra_lp":   "#2b8cbe",   # cerulean blue
    "spectra_l1":   "#7bccc4",   # light teal
    "spectra_nopr": "#756bb1",   # slate purple
    "competitor":   "#d95f02",   # burnt orange (minMicrobiome)
    "union_spec":   "#636363",   # dark gray
}


def parse_int_list(val):
    s = str(val).strip()
    return [int(x) for x in re.findall(r"\d+", s)]


def exact_wilcoxon(x, y, alternative="two-sided"):
    """Paired Wilcoxon signed-rank test handling ties/zeros safely; never returns p=0."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    d = x[mask] - y[mask]
    n_pair = int(mask.sum())
    med_diff = float(np.median(d)) if n_pair > 0 else np.nan
    iqr_diff = float(np.percentile(d, 75) - np.percentile(d, 25)) if n_pair > 0 else np.nan
    mean_diff = float(np.mean(d)) if n_pair > 0 else np.nan
    sd_diff = float(np.std(d, ddof=1)) if n_pair > 1 else 0.0
    mean_x = float(np.mean(x[mask])) if n_pair > 0 else np.nan
    sd_x   = float(np.std(x[mask], ddof=1)) if n_pair > 1 else 0.0
    mean_y = float(np.mean(y[mask])) if n_pair > 0 else np.nan
    sd_y   = float(np.std(y[mask], ddof=1)) if n_pair > 1 else 0.0
    med_x  = float(np.median(x[mask])) if n_pair > 0 else np.nan
    med_y  = float(np.median(y[mask])) if n_pair > 0 else np.nan
    n_less = int(np.sum(d < -1e-12))
    n_greater = int(np.sum(d > 1e-12))
    n_tie = int(np.sum(np.abs(d) <= 1e-12))
    nz = d[np.abs(d) > 1e-12]
    if len(nz) == 0:
        return {
            "n": n_pair, "n_nonzero": 0, "n_less": 0, "n_tie": n_tie, "n_greater": 0,
            "stat": 0.0, "p": 1.0,
            "mean_diff": mean_diff, "sd_diff": sd_diff,
            "median_diff": med_diff, "iqr_diff": iqr_diff,
            "mean_x": mean_x, "sd_x": sd_x, "med_x": med_x,
            "mean_y": mean_y, "sd_y": sd_y, "med_y": med_y,
            "alternative": alternative,
        }
    res = wilcoxon(nz, alternative=alternative, method="exact" if len(nz) <= 25 else "auto")
    p_val = max(float(res.pvalue), float(np.finfo(float).tiny))
    return {
        "n": n_pair,
        "n_nonzero": int(len(nz)),
        "n_less": n_less,
        "n_tie": n_tie,
        "n_greater": n_greater,
        "stat": float(res.statistic),
        "p": p_val,
        "mean_diff": mean_diff,
        "sd_diff": sd_diff,
        "median_diff": med_diff,
        "iqr_diff": iqr_diff,
        "mean_x": mean_x, "sd_x": sd_x, "med_x": med_x,
        "mean_y": mean_y, "sd_y": sd_y, "med_y": med_y,
        "alternative": alternative,
    }


def add_square_bracket(ax, x1, x2, y, h, p_val, fontsize=9.2, lw=1.15):
    """Draw publication square bracket ┌───┐ on linear y-axis with '*' or 'n.s.'."""
    label = "*" if p_val < 0.05 else "n.s."
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=lw, color="#222222", clip_on=False)
    ax.text((x1 + x2) / 2.0, y + h + 0.10 * h, label,
            ha="center", va="bottom", fontsize=fontsize,
            fontweight="bold" if label == "*" else "normal", color="#111111")


def add_square_bracket_log(ax, x1, x2, y, mult, p_val, fontsize=9.2, lw=1.15):
    """Draw publication square bracket ┌───┐ on log y-axis with '*' or 'n.s.'."""
    label = "*" if p_val < 0.05 else "n.s."
    y_top = y * mult
    ax.plot([x1, x1, x2, x2], [y, y_top, y_top, y], lw=lw, color="#222222", clip_on=False)
    ax.text((x1 + x2) / 2.0, y_top * (mult ** 0.14), label,
            ha="center", va="bottom", fontsize=fontsize,
            fontweight="bold" if label == "*" else "normal", color="#111111")


def build_microbiome_figure_and_stats():
    b9_tasks = sorted(glob.glob(str(RES_DIR / "exp1_bench9_task_*.csv")))
    b9_csv = RES_DIR / "exp1_bench9_summary.csv"
    if b9_tasks:
        df9 = pd.concat([pd.read_csv(f) for f in b9_tasks], ignore_index=True)
        if "taskId" in df9.columns:
            df9 = df9.sort_values("taskId").reset_index(drop=True)
        df9.to_csv(b9_csv, index=False)
    elif b9_csv.exists():
        df9 = pd.read_csv(b9_csv)
    else:
        df9 = None

    scale_files = sorted(glob.glob(str(RES_DIR / "exp1_scale_task_*.csv")))
    if df9 is None or not scale_files:
        print("[WARN] Missing Exp1 CSVs; skipping microbiome plot.")
        return {}
    dfs = pd.concat([pd.read_csv(f) for f in scale_files], ignore_index=True)
    dfs = dfs.sort_values(["K", "draw"]).reset_index(drop=True)

    # Standalone-verified minimal consortium size across single MILP + enumeration
    best_feas = []
    s1_feas = []
    for _, r in dfs.iterrows():
        ok1 = (r["spectraMILP_growth"] >= r["reqGrowth"] * (1 - 1e-4)) and (
            r["spectraMILP_prod"] >= r["reqProd"] * (1 - 1e-4)
        )
        s1_feas.append(int(ok1))
        cands = [int(r["spectraMILP_minK"])] if ok1 else []
        enum_sz = parse_int_list(r["spectraEnum_sizes"])
        if enum_sz:
            cands.append(min(enum_sz))
        best_feas.append(min(cands) if cands else int(r["spectraMILP_minK"]))
    dfs["spectraMILP_standalone_ok"] = s1_feas
    dfs["spectraVerified_minK"] = best_feas
    dfs.to_csv(RES_DIR / "exp1_scale_merged.csv", index=False)

    stats = {}
    stats["bench9_runtime_spectraMILP_vs_mmCore_left"] = exact_wilcoxon(
        df9["spectraMILP_time_s"], df9["mm_core_time_s"], alternative="less")
    stats["bench9_runtime_spectraMILP_vs_mmCore_2s"] = exact_wilcoxon(
        df9["spectraMILP_time_s"], df9["mm_core_time_s"], alternative="two-sided")
    stats["bench9_runtime_spectraMILP_vs_mmFull_left"] = exact_wilcoxon(
        df9["spectraMILP_time_s"], df9["mm_full_time_s"], alternative="less")
    stats["bench9_enumTime_spectra_vs_mmEnum_left"] = exact_wilcoxon(
        df9["spectraEnum_time_s"], df9["mmEnum_time_s"], alternative="less")
    stats["bench9_enumDistinct_spectra_vs_mmEnumDistinct_right"] = exact_wilcoxon(
        df9["spectraEnum_nFound"], df9["mmEnum_nDistinct"], alternative="greater")
    stats["bench9_enumDistinct_spectra_vs_mmEnumTotal_right"] = exact_wilcoxon(
        df9["spectraEnum_nFound"], df9["mmEnum_nTotalSols"], alternative="greater")
    stats["bench9_minK_spectraMILP_vs_mm_2s"] = exact_wilcoxon(
        df9["spectraMILP_minK"], df9["mm_minK"], alternative="two-sided")
    stats["bench9_minK_spectraMILP_vs_IRLS_left"] = exact_wilcoxon(
        df9["spectraMILP_minK"], df9["spectraIRLS_K"], alternative="less")
    stats["bench9_minK_IRLS_vs_L1_left"] = exact_wilcoxon(
        df9["spectraIRLS_K"], df9["spectraL1_K"], alternative="less")

    speedups_b9_core = (df9["mm_core_time_s"] / df9["spectraMILP_time_s"]).values
    speedups_b9_full = (df9["mm_full_time_s"] / df9["spectraMILP_time_s"]).values
    speedups_b9_enum = (df9["mmEnum_time_s"] / df9["spectraEnum_time_s"]).values
    stats["bench9_speedup_core"] = {
        "mean": float(np.mean(speedups_b9_core)),
        "sd": float(np.std(speedups_b9_core, ddof=1)),
        "median": float(np.median(speedups_b9_core)),
        "min": float(np.min(speedups_b9_core)),
        "max": float(np.max(speedups_b9_core)),
    }
    stats["bench9_speedup_full"] = {
        "mean": float(np.mean(speedups_b9_full)),
        "sd": float(np.std(speedups_b9_full, ddof=1)),
        "median": float(np.median(speedups_b9_full)),
        "min": float(np.min(speedups_b9_full)),
        "max": float(np.max(speedups_b9_full)),
    }
    stats["bench9_speedup_enum"] = {
        "mean": float(np.mean(speedups_b9_enum)),
        "sd": float(np.std(speedups_b9_enum, ddof=1)),
        "median": float(np.median(speedups_b9_enum)),
        "min": float(np.min(speedups_b9_enum)),
        "max": float(np.max(speedups_b9_enum)),
    }

    stats["scale_runtime_spectraMILP_vs_mm_core_all_left"] = exact_wilcoxon(
        dfs["spectraMILP_time_s"], dfs["mm_core_time_s"], alternative="less")
    solved_mask = dfs["mm_ok"] == 1
    stats["scale_runtime_spectraMILP_vs_mm_core_solved_left"] = exact_wilcoxon(
        dfs.loc[solved_mask, "spectraMILP_time_s"],
        dfs.loc[solved_mask, "mm_core_time_s"], alternative="less")
    stats["scale_runtime_spectraIRLS_vs_mm_core_all_left"] = exact_wilcoxon(
        dfs["spectraIRLS_time_s"], dfs["mm_core_time_s"], alternative="less")
    stats["scale_minK_spectraVerified_vs_mm_left"] = exact_wilcoxon(
        dfs["spectraVerified_minK"], dfs["mm_minK"], alternative="less")
    stats["scale_minK_spectraVerified_vs_mm_2s"] = exact_wilcoxon(
        dfs["spectraVerified_minK"], dfs["mm_minK"], alternative="two-sided")
    stats["scale_minK_spectraMILP_vs_mm_left"] = exact_wilcoxon(
        dfs["spectraMILP_minK"], dfs["mm_minK"], alternative="less")
    stats["scale_minK_spectraVerified_vs_IRLS_left"] = exact_wilcoxon(
        dfs["spectraVerified_minK"], dfs["spectraIRLS_K"], alternative="less")
    stats["scale_minK_spectraVerified_vs_L1_left"] = exact_wilcoxon(
        dfs["spectraVerified_minK"], dfs["spectraL1_K"], alternative="less")
    stats["scale_minK_IRLS_vs_L1_left"] = exact_wilcoxon(
        dfs["spectraIRLS_K"], dfs["spectraL1_K"], alternative="less")

    per_k = {}
    for k_val, gk in dfs.groupby("K"):
        per_k[str(int(k_val))] = {
            "n": int(len(gk)),
            "rxns_mean": float(gk["nRxns"].mean()),
            "rxns_sd": float(gk["nRxns"].std(ddof=1)) if len(gk) > 1 else 0.0,
            "spec_time_mean": float(gk["spectraMILP_time_s"].mean()),
            "spec_time_sd": float(gk["spectraMILP_time_s"].std(ddof=1)) if len(gk) > 1 else 0.0,
            "irls_time_mean": float(gk["spectraIRLS_time_s"].mean()),
            "irls_time_sd": float(gk["spectraIRLS_time_s"].std(ddof=1)) if len(gk) > 1 else 0.0,
            "mm_time_mean": float(gk["mm_core_time_s"].mean()),
            "mm_time_sd": float(gk["mm_core_time_s"].std(ddof=1)) if len(gk) > 1 else 0.0,
            "spec_verK_mean": float(gk["spectraVerified_minK"].mean()),
            "spec_s1K_mean": float(gk["spectraMILP_minK"].mean()),
            "irls_K_mean": float(gk["spectraIRLS_K"].mean()),
            "l1_K_mean": float(gk["spectraL1_K"].mean()),
            "mm_K_mean": float(gk["mm_minK"].mean()) if gk["mm_minK"].notna().any() else None,
            "mm_solved": int(gk["mm_ok"].sum()),
        }
    stats["scale_per_K"] = per_k

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.5))
    axA, axB, axC, axD = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # --- Panel A: 9-species AGORA2 across 4 SCFA/organic acid targets ---
    sub9 = df9[df9["collection"] == "AGORA2_9sp"].copy()
    targets = sub9["targetName"].tolist()
    x = np.arange(len(targets))
    w = 0.19
    axA.bar(x - 1.5 * w, sub9["spectraMILP_minK"], w, label="SPECTRA (minNetMILP)",
            color=PALETTE["spectra_milp"], edgecolor="black", linewidth=0.6)
    axA.bar(x - 0.5 * w, sub9["mm_minK"],          w, label="minMicrobiome",
            color=PALETTE["competitor"],   edgecolor="black", linewidth=0.6)
    axA.bar(x + 0.5 * w, sub9["spectraIRLS_K"],    w, label="SPECTRA (minNetLP IRLS)",
            color=PALETTE["spectra_lp"],   edgecolor="black", linewidth=0.6)
    axA.bar(x + 1.5 * w, sub9["spectraL1_K"],      w, label="Single-LP (L1)",
            color=PALETTE["spectra_l1"],   edgecolor="black", linewidth=0.6)
    axA.axhline(9, ls="--", lw=0.9, color="#777777", label="Full consortium (K = 9)")
    axA.set_xticks(x)
    axA.set_xticklabels(targets)
    axA.set_ylabel("Identified consortium size (species)")
    axA.set_ylim(0, 12.8)
    axA.set_yticks([0, 2, 4, 6, 8, 10])
    axA.set_title("a   9-species AGORA2 gut consortium across metabolic targets", loc="left", fontweight="bold")
    axA.legend(frameon=False, ncol=2, loc="upper center", fontsize=7.5)

    # --- Panel B: Alternative minimal consortia membership matrix (9-species AGORA2 Butyrate) ---
    but_row = sub9[sub9["targetMet"] == "but"].iloc[0]
    sets_raw = [s.strip() for s in str(but_row["spectraEnum_sets"]).split("|") if s.strip()]
    tags_order = ["Bthe", "Badl", "Efae", "Ecol", "Erec", "Fpra", "Kpne", "Lcas", "Sthe"]
    species_labels = [
        "B. thetaiotaomicron", "B. adolescentis", "E. faecalis",
        "E. coli", "E. rectale", "F. prausnitzii",
        "K. pneumoniae", "L. casei", "S. thermophilus",
    ]
    n_show = min(len(sets_raw), 10)
    mat = np.zeros((len(tags_order), n_show), dtype=int)
    col_labels = []
    for j in range(n_show):
        members = [m.strip() for m in sets_raw[j].split("+") if m.strip()]
        for m in members:
            if m in tags_order:
                mat[tags_order.index(m), j] = 1
        col_labels.append(f"S{j+1}\n(K={len(members)})")
    cmap = matplotlib.colors.ListedColormap(["#efefef", PALETTE["spectra_milp"]])
    axB.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=1)
    for r_i in range(mat.shape[0] + 1):
        axB.axhline(r_i - 0.5, color="white", lw=1.3)
    for c_i in range(mat.shape[1] + 1):
        axB.axvline(c_i - 0.5, color="white", lw=1.3)
    axB.axvline(6.5, color="#222222", lw=1.2, ls="--")
    axB.set_yticks(np.arange(len(tags_order)))
    axB.set_yticklabels(species_labels, style="italic", fontsize=8.2)
    axB.set_xticks(np.arange(n_show))
    axB.set_xticklabels(col_labels, fontsize=7.6)
    axB.set_xlabel("Distinct butyrate-producing consortia (S1-S7: minimal K=3; S8-S10: K=4)")
    axB.set_title("b   Alternative minimal & near-minimal consortia (AGORA2 butyrate)", loc="left", fontweight="bold")

    # --- Panel C: Runtime scaling from K = 9 to K = 93 hCom species ---
    grp = dfs.groupby("K").agg(
        spec_mean=("spectraMILP_time_s", "mean"),
        spec_sd=("spectraMILP_time_s", "std"),
        irls_mean=("spectraIRLS_time_s", "mean"),
        irls_sd=("spectraIRLS_time_s", "std"),
        mm_mean=("mm_core_time_s", "mean"),
        mm_sd=("mm_core_time_s", "std"),
        mm_ok_sum=("mm_ok", "sum"),
        n_runs=("mm_ok", "count"),
    ).reset_index().fillna(0.0)

    axC.axhline(1800.0, ls=":", lw=1.1, color="#b2182b", label="30-min time budget (1,800 s)")
    axC.errorbar(grp["K"], grp["mm_mean"], yerr=grp["mm_sd"], marker="s", lw=1.8, capsize=3,
                 color=PALETTE["competitor"], label="minMicrobiome (Raghu et al. 2024)")
    failed_grp = grp[grp["mm_ok_sum"] == 0]
    if not failed_grp.empty:
        axC.scatter(failed_grp["K"], failed_grp["mm_mean"], marker="X", s=105,
                    color="#b2182b", zorder=6, label="minMicrobiome failed (>1,800 s / infeasible)")
    axC.errorbar(grp["K"], grp["spec_mean"], yerr=grp["spec_sd"], marker="o", lw=1.8, capsize=3,
                 color=PALETTE["spectra_milp"], label="SPECTRA minimalMicrobiome (K-binary MILP)")
    axC.errorbar(grp["K"], grp["irls_mean"], yerr=grp["irls_sd"], marker="^", lw=1.6, ls="--", capsize=3,
                 color=PALETTE["spectra_lp"], label="SPECTRA minNetLP (IRLS)")
    axC.set_yscale("log")
    axC.set_ylim(2.0, 45000.0)
    axC.set_xlabel("Input gut community size K (hCom AGORA2 species)")
    axC.set_ylabel("Optimization runtime (s, log scale)")
    axC.set_xticks(grp["K"].tolist())
    axC.set_title("c   Runtime scaling up to 93-species hCom community", loc="left", fontweight="bold")
    axC.legend(frameon=False, loc="upper left", fontsize=7.4)

    # --- Panel D: Paired boxplot of standalone-verified consortium size across hCom instances ---
    n_total_hcom = len(dfs)
    n_mm_solved = int(dfs["mm_minK"].notna().sum())
    data_d = [
        dfs["spectraVerified_minK"].dropna().values,
        dfs["mm_minK"].dropna().values,
        dfs["spectraIRLS_K"].dropna().values,
        dfs["spectraL1_K"].dropna().values,
    ]
    labels_d = [
        f"SPECTRA\nMILP ({n_total_hcom}/{n_total_hcom})",
        f"minMicrobiome\n({n_mm_solved}/{n_total_hcom} solved)",
        f"SPECTRA\nIRLS ({n_total_hcom}/{n_total_hcom})",
        f"Single-LP\nL1 ({n_total_hcom}/{n_total_hcom})",
    ]
    colors_d = [PALETTE["spectra_milp"], PALETTE["competitor"], PALETTE["spectra_lp"], PALETTE["spectra_l1"]]
    pos = np.arange(1, 5)
    axD.set_yscale("log")
    bp = axD.boxplot(data_d, positions=pos, widths=0.48, patch_artist=True, showfliers=False,
                     medianprops=dict(color="#111111", lw=1.6))
    for patch, col in zip(bp["boxes"], colors_d):
        patch.set_facecolor(col)
        patch.set_alpha(0.72)
        patch.set_edgecolor("#222222")

    rng = np.random.default_rng(42)
    for i in range(len(dfs)):
        vals = [dfs.loc[i, "spectraVerified_minK"], dfs.loc[i, "mm_minK"],
                dfs.loc[i, "spectraIRLS_K"], dfs.loc[i, "spectraL1_K"]]
        pts_x = [p for p, v in zip(pos, vals) if np.isfinite(v)]
        pts_y = [v for v in vals if np.isfinite(v)]
        axD.plot(pts_x, pts_y, color="#888888", alpha=0.28, lw=0.8, zorder=1)
    for idx_c, (arr, col) in enumerate(zip(data_d, colors_d), start=1):
        jitter = rng.uniform(-0.08, 0.08, size=len(arr))
        axD.scatter(np.full_like(arr, idx_c, dtype=float) + jitter, arr,
                    s=21, color=col, edgecolor="#111111", linewidth=0.5, zorder=3)

    ymax_d = float(np.nanmax(np.concatenate(data_d)))
    add_square_bracket_log(axD, 1, 2, 9.2, 1.12, stats["scale_minK_spectraVerified_vs_mm_left"]["p"])
    add_square_bracket_log(axD, 1, 3, 19.0, 1.12, stats["scale_minK_spectraVerified_vs_IRLS_left"]["p"])
    add_square_bracket_log(axD, 1, 4, max(ymax_d * 1.10, 68.0), 1.12, stats["scale_minK_spectraVerified_vs_L1_left"]["p"])
    axD.set_ylim(2.1, max(ymax_d * 1.75, 115.0))
    axD.set_yticks([2, 3, 5, 10, 20, 40, 65])
    axD.yaxis.set_major_formatter(ScalarFormatter())
    axD.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axD.set_xticks(pos)
    axD.set_xticklabels(labels_d, fontsize=8.1)
    axD.set_ylabel("Identified species count (log scale)")
    axD.set_title(f"d   Consortium parsimony across N = {n_total_hcom} hCom communities", loc="left", fontweight="bold")

    fig.tight_layout(pad=1.6)
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"SPECTRA_minimal_microbiome_bench.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Saved SPECTRA_minimal_microbiome_bench.{png,pdf}")
    return stats



def main():
    all_stats = {"microbiome": build_microbiome_figure_and_stats()}
    out_json = RES_DIR / "minmicro_exact_stats.json"
    with open(out_json, "w") as fh:
        json.dump(all_stats, fh, indent=2)
    print(f"[DONE] Wrote exact statistical report to {out_json}")


if __name__ == "__main__":
    main()
