#!/usr/bin/env python3
"""plot_and_summarize_fig2_v2.py
Runs exclusively on `fir` (SLURM compute node with scipy-stack/2024a) to:
  1. Aggregate & validate all Figure 2a, 2b, and 2c SLURM benchmark CSVs under
     finalized MATLAB SPECTRA (commit 69d2281).
  2. Regenerate:
       - Figure 2a: SPECTRA_ME_runtime_reps.png & SPECTRA_ME_runtime_reps_merged.{png,pdf}
       - Supplementary Fig S_fig:sp2_sw: SPECTRA_ME_runtime2.{png,pdf}
       - Supplementary Fig S_fig:sp_swR: SPECTRA_ME_runtime3.{png,pdf}
       - Figure 2b: SPECTRA_CC_ME_runtime.png & SPECTRA_CC_ME_runtime_merged.{png,pdf}
       - Figure 2c: SPECTRA_CC_FASTERCC_runtime.png & SPECTRA_CC_FASTERCC_runtime_merged.{png,pdf}
  3. Create NEW Supplementary Figure comparing extracted model reaction counts:
       - SPECTRA_extracted_model_sizes.{pdf,png}
         Panel (a): Consistent Recon3D (10,600 rxns) across core sizes 20..10,580
                    (Fastcore, Swiftcore-WR, Swiftcore-R, SPECTRA_ME, SPECTRA_ME2)
         Panel (b): Inconsistent Recon3D subnetworks across universal sizes 5,000..10,500
                    (FastCC+Fastcore, SwiftCC+Swiftcore, SPECTRA_CC+SPECTRA_ME, SPECTRA_CC_ME)
         Panel (c): Inconsistent Recon3D subnetworks across core sizes 50..5,000
                    (FastCC+Fastcore, SwiftCC+Swiftcore, SPECTRA_CC+SPECTRA_ME, SPECTRA_CC_ME)
  4. Write clean CSV summary tables and ready-to-paste LaTeX tables.
"""

import glob
import os
import shutil
import tempfile
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from PIL import Image, ImageDraw, ImageFont

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]

ROOT = "/scratch/pavan/fig2_v2_paper"
ME_DIR = os.path.join(ROOT, "results_me")
CCME_DIR = os.path.join(ROOT, "results_ccme")
CC_DIR = os.path.join(ROOT, "results_cc")
SLIDE_DIR = os.path.join(ROOT, "assets", "consistency_bg")
FIG_DIR = os.path.join(ROOT, "figures")
TAB_DIR = os.path.join(ROOT, "tables")


# ==============================================================================
# Merge Helpers (Exact Reproduction of merge_runtime_images.ipynb)
# ==============================================================================
def merge_side_by_side(im1_path, im2_path, out_path, match_to="right", padding=10, bgcolor=(255, 255, 255)):
    im1 = Image.open(im1_path).convert("RGBA")
    im2 = Image.open(im2_path).convert("RGBA")
    target_h = im2.height if match_to == "right" else im1.height

    def resize_to_height(img, h):
        if img.height == h:
            return img
        new_w = max(1, int(img.width * (h / img.height)))
        return img.resize((new_w, h), resample=Image.LANCZOS)

    im1_r = resize_to_height(im1, target_h)
    im2_r = resize_to_height(im2, target_h)
    total_w = im1_r.width + im2_r.width + padding
    canvas = Image.new("RGBA", (total_w, target_h), (0, 0, 0, 0))
    canvas.paste(im1_r, (0, 0), im1_r)
    canvas.paste(im2_r, (im1_r.width + padding, 0), im2_r)

    bg = Image.new("RGB", canvas.size, bgcolor)
    bg.paste(canvas, mask=canvas.split()[3])
    bg.save(out_path)
    return out_path


def add_top_caption(image_path, output_png_path, caption_text, caption_font_size=50, caption_height=100):
    font_path = os.path.join(matplotlib.get_data_path(), "fonts", "ttf", "DejaVuSans-Bold.ttf")
    img_orig = Image.open(image_path).convert("RGBA")
    w, h = img_orig.size
    cap_img = Image.new("RGBA", (w, caption_height), "white")
    draw = ImageDraw.Draw(cap_img)
    font = ImageFont.truetype(font_path, caption_font_size)
    bbox = draw.textbbox((0, 0), caption_text, font=font)
    tw = bbox[2] - bbox[0]
    th = bbox[3] - bbox[1]
    tx = (w - tw) / 2
    ty = (caption_height - th) / 2 - 5
    draw.text((tx, ty), caption_text, font=font, fill="black")

    merged = Image.new("RGB", (w, h + caption_height), "white")
    merged.paste(cap_img.convert("RGB"), (0, 0))
    merged.paste(img_orig.convert("RGB"), (0, caption_height))
    merged.save(output_png_path)
    # Also save matching PDF wrapper
    pdf_path = os.path.splitext(output_png_path)[0] + ".pdf"
    merged.save(pdf_path, "PDF", resolution=150.0)


# ==============================================================================
# 1. FIGURE 2a + S_fig:sp_swR + S_fig:sp2_sw + S_tab:me_runtime
# ==============================================================================
def process_fig2a():
    files = sorted(glob.glob(os.path.join(ME_DIR, "me_size_*.csv")))
    if len(files) != 10:
        raise RuntimeError(f"Expected 10 Fig2a CSV files, found {len(files)}")
    raw = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    raw.to_csv(os.path.join(TAB_DIR, "fig2a_me_all_runs.csv"), index=False)

    ms_arms = ["Fastcore", "Swiftcore-R", "Swiftcore-WR", "SPECTRA_ME", "SPECTRA_ME2"]
    sub = raw[raw["Algorithm"].isin(ms_arms)].copy()

    # Check zero failures and 100% core retention
    n_err = sub["error"].notna().sum() if "error" in sub else 0
    blk_msg = ""
    if "nBlockedBox" in sub.columns:
        blk_msg = f" | max nBlockedBox (non-ME2): {sub[sub['Algorithm'] != 'SPECTRA_ME2']['nBlockedBox'].max()}"
    print(f"[Fig2a] Total rows (5 arms): {len(sub)} | errors: {n_err} | "
          f"allCoreRetained min: {sub['allCoreRetained'].min()}{blk_msg}")

    agg = (
        sub.groupby(["n_rxns", "Algorithm"], as_index=False)
        .agg(
            runtime_mean=("runtimeSec", "mean"),
            runtime_sd=("runtimeSec", "std"),
            LPs_mean=("LPs", "mean"),
            LPs_sd=("LPs", "std"),
            nExt_mean=("nExtracted", "mean"),
            nExt_sd=("nExtracted", "std"),
            nAdded_mean=("nAddedNonCore", "mean"),
            runs=("runtimeSec", "count"),
        )
    )
    agg.to_csv(os.path.join(TAB_DIR, "fig2a_me_summary_by_size.csv"), index=False)

    # Overall mean across the 10 sizes
    ov = (
        agg.groupby("Algorithm", as_index=False)
        .agg(
            MeanRuntimeSec=("runtime_mean", "mean"),
            MeanLPs=("LPs_mean", "mean"),
            MeanExtractedRxns=("nExt_mean", "mean"),
            MeanAddedNonCore=("nAdded_mean", "mean"),
        )
    )
    ov.to_csv(os.path.join(TAB_DIR, "fig2a_me_overall_means.csv"), index=False)
    print("\n=== Fig 2a Overall Means (commit 69d2281) ===")
    print(ov.to_string(index=False))

    # Also compare SPECTRA_ME_dtol if present
    if "SPECTRA_ME_dtol" in raw["Algorithm"].values:
        dt = raw[raw["Algorithm"] == "SPECTRA_ME_dtol"]
        print(f"  [Diagnostic SPECTRA_ME solverTol='default' (1e-6)]: "
              f"mean runtime = {dt['runtimeSec'].mean():.3f} s, mean LPs = {dt['LPs'].mean():.2f}, "
              f"mean rxns = {dt['nExtracted'].mean():.1f}")

    # Plot helper matching Runtime_SPECTRA_ME_reps.py
    def plot_bar_me(df_agg, col_key, algos, ax):
        labels = sorted(df_agg["n_rxns"].unique())
        x = np.arange(len(labels))
        width = 0.25
        ax.xaxis.grid(False)
        ax.yaxis.grid(True, linestyle="-", alpha=0.5)
        ax.set_axisbelow(True)
        colors = {
            "Fastcore": "#008080",
            "Swiftcore-WR": "#004080",
            "Swiftcore-R": "#004080",
            "SPECTRA_ME": "#80c080",
            "SPECTRA_ME2": "#80c080",
        }
        for k, algo in enumerate(algos):
            vals = df_agg[df_agg["Algorithm"] == algo].set_index("n_rxns").reindex(labels)[col_key].values
            ax.bar(x + k * width, vals, width, color=colors[algo], label=algo)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=28, rotation=45, ha="right")
        ax.tick_params(axis="y", labelsize=28)
        ax.legend(fontsize=28, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=len(algos), frameon=False)
        ylabel = "Runtime in seconds" if "runtime" in col_key else "Number of LPs solved"
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("Number of core reactions", fontsize=32, fontweight="bold")
        ax.set_ylabel(ylabel, fontsize=32, fontweight="bold")

    # Main Fig 2a
    fig, ax = plt.subplots(1, 2, figsize=(30, 10))
    plot_bar_me(agg, "runtime_mean", ["Fastcore", "Swiftcore-WR", "SPECTRA_ME"], ax[0])
    plot_bar_me(agg, "LPs_mean", ["Fastcore", "Swiftcore-WR", "SPECTRA_ME"], ax[1])
    plt.tight_layout()
    raw_2a_png = os.path.join(FIG_DIR, "SPECTRA_ME_runtime_reps.png")
    fig.savefig(raw_2a_png, bbox_inches="tight", dpi=150)
    fig.savefig(os.path.join(FIG_DIR, "SPECTRA_ME_runtime_reps.pdf"), bbox_inches="tight")
    plt.close(fig)

    merged_2a = os.path.join(FIG_DIR, "SPECTRA_ME_runtime_reps_merged.png")
    merge_side_by_side(os.path.join(SLIDE_DIR, "Slide1.PNG"), raw_2a_png, merged_2a, match_to="right", padding=10)
    add_top_caption(merged_2a, merged_2a, "Efficiency comparison for model extraction from a consistent GEM", 50, 100)

    # Supplementary Fig S_fig:sp2_sw (SPECTRA_ME_runtime2)
    fig, ax0 = plt.subplots(1, 1, figsize=(15, 10))
    plot_bar_me(agg, "runtime_mean", ["Swiftcore-WR", "SPECTRA_ME2"], ax0)
    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "SPECTRA_ME_runtime2.png"), bbox_inches="tight", dpi=150)
    fig.savefig(os.path.join(FIG_DIR, "SPECTRA_ME_runtime2.pdf"), bbox_inches="tight")
    plt.close(fig)

    # Supplementary Fig S_fig:sp_swR (SPECTRA_ME_runtime3)
    fig, ax1 = plt.subplots(1, 1, figsize=(15, 10))
    plot_bar_me(agg, "runtime_mean", ["Swiftcore-R", "SPECTRA_ME"], ax1)
    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "SPECTRA_ME_runtime3.png"), bbox_inches="tight", dpi=150)
    fig.savefig(os.path.join(FIG_DIR, "SPECTRA_ME_runtime3.pdf"), bbox_inches="tight")
    plt.close(fig)

    # Generate LaTeX snippet for S_tab:me_runtime
    lines = []
    sizes = sorted(agg["n_rxns"].unique())
    col_order = ["Fastcore", "Swiftcore-R", "Swiftcore-WR", "SPECTRA_ME", "SPECTRA_ME2"]
    for sz in sizes:
        cells = [f"{sz:,}"]
        for alg in col_order:
            r = agg[(agg["n_rxns"] == sz) & (agg["Algorithm"] == alg)].iloc[0]
            cells.append(f"${r['runtime_mean']:.2f} \\pm {r['runtime_sd']:.2f}$ ({r['LPs_mean']:.1f})")
        lines.append(" & ".join(cells) + " \\\\ \\hline")
    mean_cells = ["\\textbf{Mean}"]
    for alg in col_order:
        sub_a = agg[agg["Algorithm"] == alg]
        mean_cells.append(f"\\textbf{{{sub_a['runtime_mean'].mean():.2f}}} ({sub_a['LPs_mean'].mean():.1f})")
    lines.append(" & ".join(mean_cells) + " \\\\ \\hline")
    with open(os.path.join(TAB_DIR, "S_tab_me_runtime_rows.tex"), "w") as f:
        f.write("\n".join(lines) + "\n")

    return raw, agg


# ==============================================================================
# 2. FIGURE 2b + S_tab:ccme_runtime
# ==============================================================================
def process_fig2b():
    files = sorted(glob.glob(os.path.join(CCME_DIR, "ccme_size_*.csv")))
    if len(files) != 12:
        raise RuntimeError(f"Expected 12 Fig2b CSV files, found {len(files)}")
    raw = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    raw.to_csv(os.path.join(TAB_DIR, "fig2b_ccme_all_runs.csv"), index=False)

    blk_cc_msg = f" | max nBlockedInExtracted: {raw['nBlockedInExtracted'].max()}" if "nBlockedInExtracted" in raw.columns else ""
    print(f"\n[Fig2b] Total rows (4 pipelines): {len(raw)} | "
          f"valid Runtime rows: {raw['Runtime'].notna().sum()}/{len(raw)}{blk_cc_msg} | "
          f"FC empty-noncore bug count: {raw['fcEmptyNonCoreBug'].sum()}")

    agg = (
        raw.groupby(["InconsModelSize", "Algo"], as_index=False)
        .agg(
            Runtime_mean=("Runtime", "mean"),
            Runtime_sd=("Runtime", "std"),
            LPs_mean=("LPS", "mean"),
            LPs_sd=("LPS", "std"),
            nExt_raw_mean=("nExtracted", "mean"),
            nExt_mean=("nExtractedFixedFC", "mean"),
            nExt_sd=("nExtractedFixedFC", "std"),
            nAdded_mean=("nAddedNonCore", "mean"),
            runs=("Runtime", "count"),
        )
    )
    agg.to_csv(os.path.join(TAB_DIR, "fig2b_ccme_summary_by_size.csv"), index=False)

    ov = (
        agg.groupby("Algo", as_index=False)
        .agg(
            MeanRuntimeSec=("Runtime_mean", "mean"),
            MeanLPs=("LPs_mean", "mean"),
            MeanExtractedRxns=("nExt_mean", "mean"),
            MeanExtractedRawRxns=("nExt_raw_mean", "mean"),
            MeanAddedNonCore=("nAdded_mean", "mean"),
        )
    )
    ov.to_csv(os.path.join(TAB_DIR, "fig2b_ccme_overall_means.csv"), index=False)
    print("\n=== Fig 2b Overall Means Across 12 Universal Sizes (commit 69d2281) ===")
    print(ov.to_string(index=False))

    def plot_bar_ccme(df_agg, col_prefix, algos, ax):
        labels = sorted(df_agg["InconsModelSize"].unique())
        algo_map = {
            "FC": "FastCC+Fastcore",
            "SW": "SwiftCC+Swiftcore",
            "SP": "SPECTRA_CC_ME",
        }
        colors = {"FC": "#008080", "SW": "#004080", "SP": "#80c080"}
        x = np.arange(len(labels))
        width = 0.25
        ax.xaxis.grid(False)
        ax.yaxis.grid(True, linestyle="-", alpha=0.5)
        ax.set_axisbelow(True)
        for k, algo in enumerate(algos):
            vals = df_agg[df_agg["Algo"] == algo].set_index("InconsModelSize").reindex(labels)[f"{col_prefix}_mean"].values
            ax.bar(x + k * width, vals, width, color=colors[algo], label=algo_map[algo])
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=28, rotation=45, ha="right")
        ax.set_yscale("log")
        ax.tick_params(axis="y", labelsize=28)
        ax.legend(fontsize=24, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3, frameon=False)
        ylabel = "Runtime in seconds" if col_prefix == "Runtime" else "Number of LPs solved"
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("Number of reactions in the universal model", fontsize=32, fontweight="bold")
        ax.set_ylabel(ylabel, fontsize=32, fontweight="bold")

    fig, ax = plt.subplots(1, 2, figsize=(30, 10))
    plot_bar_ccme(agg, "Runtime", ["FC", "SW", "SP"], ax[0])
    ax[0].set_ylim(bottom=0.8)
    plot_bar_ccme(agg, "LPs", ["FC", "SP"], ax[1])
    ax[1].set_ylim(bottom=5.0)
    plt.tight_layout()
    raw_2b_png = os.path.join(FIG_DIR, "SPECTRA_CC_ME_runtime.png")
    fig.savefig(raw_2b_png, bbox_inches="tight", dpi=150)
    fig.savefig(os.path.join(FIG_DIR, "SPECTRA_CC_ME_runtime.pdf"), bbox_inches="tight")
    plt.close(fig)

    merged_2b = os.path.join(FIG_DIR, "SPECTRA_CC_ME_runtime_merged.png")
    merge_side_by_side(os.path.join(SLIDE_DIR, "Slide3.PNG"), raw_2b_png, merged_2b, match_to="right", padding=10)
    add_top_caption(merged_2b, merged_2b, "Efficiency comparison for model extraction from a GEM", 50, 100)

    # Generate LaTeX snippet for S_tab:ccme_runtime
    lines = []
    u_sizes = sorted(agg["InconsModelSize"].unique())
    for sz in u_sizes:
        r_fc = agg[(agg["InconsModelSize"] == sz) & (agg["Algo"] == "FC")].iloc[0]
        r_sw = agg[(agg["InconsModelSize"] == sz) & (agg["Algo"] == "SW")].iloc[0]
        r_2s = agg[(agg["InconsModelSize"] == sz) & (agg["Algo"] == "SPcc_SPc")].iloc[0]
        r_sp = agg[(agg["InconsModelSize"] == sz) & (agg["Algo"] == "SP")].iloc[0]
        lines.append(
            f"{sz:,} & ${r_fc['Runtime_mean']:.2f} \\pm {r_fc['Runtime_sd']:.2f}$ ({r_fc['LPs_mean']:,.1f}) "
            f"& ${r_sw['Runtime_mean']:.2f} \\pm {r_sw['Runtime_sd']:.2f}$ "
            f"& ${r_2s['Runtime_mean']:.2f} \\pm {r_2s['Runtime_sd']:.2f}$ ({r_2s['LPs_mean']:.1f}) "
            f"& ${r_sp['Runtime_mean']:.2f} \\pm {r_sp['Runtime_sd']:.2f}$ ({r_sp['LPs_mean']:.1f}) \\\\ \\hline"
        )
    lines.append(
        f"\\textbf{{Mean}} "
        f"& \\textbf{{{agg[agg['Algo']=='FC']['Runtime_mean'].mean():.2f}}} ({agg[agg['Algo']=='FC']['LPs_mean'].mean():,.1f}) "
        f"& \\textbf{{{agg[agg['Algo']=='SW']['Runtime_mean'].mean():.2f}}} "
        f"& \\textbf{{{agg[agg['Algo']=='SPcc_SPc']['Runtime_mean'].mean():.2f}}} ({agg[agg['Algo']=='SPcc_SPc']['LPs_mean'].mean():.1f}) "
        f"& \\textbf{{{agg[agg['Algo']=='SP']['Runtime_mean'].mean():.2f}}} ({agg[agg['Algo']=='SP']['LPs_mean'].mean():.1f}) \\\\ \\hline"
    )
    with open(os.path.join(TAB_DIR, "S_tab_ccme_runtime_rows.tex"), "w") as f:
        f.write("\n".join(lines) + "\n")

    return raw, agg


# ==============================================================================
# 3. FIGURE 2c + S_tab:fva Verification
# ==============================================================================
def process_fig2c():
    files_main = sorted(glob.glob(os.path.join(CC_DIR, "cc_size_*.csv")))
    files_d23 = sorted(glob.glob(os.path.join(ROOT, "results_cc_draws", "cc_size_*_d*.csv")))
    all_files = files_main + files_d23
    if not all_files:
        raise RuntimeError("No Fig2c CSV files found")
    frames = [pd.read_csv(f) for f in all_files if os.path.getsize(f) > 90]
    raw = pd.concat(frames, ignore_index=True)
    raw = raw.drop_duplicates(subset=["nRxns", "draw", "rep", "arm"], keep="first")
    raw = raw.sort_values(["nRxns", "draw", "rep", "arm"]).reset_index(drop=True)
    if len(raw) != 450:
        raise RuntimeError(f"Expected 450 Fig2c rows (10 sizes x 3 draws x 3 reps x 5 arms), got {len(raw)}")
    raw.to_csv(os.path.join(TAB_DIR, "fig2c_cc_all_runs.csv"), index=False)

    arm_map = {
        "fastcc": "FastCC",
        "swiftcc": "SwiftCC",
        "fastercc_r0": "FASTERCC",
        "spectracc": "SPECTRA_CC",
        "spectracc_1e9": "SPECTRA_CC_1e9",
    }
    raw["Algorithm"] = raw["arm"].map(arm_map)
    agg = (
        raw.groupby(["nRxns", "Algorithm"], as_index=False)
        .agg(
            runtime_mean=("runtimeSec", "mean"),
            runtime_sd=("runtimeSec", "std"),
            LPs_mean=("nLPs", "mean"),
            LPs_sd=("nLPs", "std"),
            nCons_mean=("nConsistent", "mean"),
            runs=("runtimeSec", "count"),
        )
        .rename(columns={"nRxns": "n_rxns"})
    )
    agg.to_csv(os.path.join(TAB_DIR, "fig2c_cc_summary_by_size.csv"), index=False)

    tot = agg.groupby("Algorithm", as_index=False).agg(
        SumRuntime10Sizes=("runtime_mean", "sum"),
        MeanRuntime=("runtime_mean", "mean"),
        MinLPs=("LPs_mean", "min"),
        MaxLPs=("LPs_mean", "max"),
        MeanLPs=("LPs_mean", "mean"),
    )
    tot.to_csv(os.path.join(TAB_DIR, "fig2c_cc_overall_totals.csv"), index=False)
    print("\n=== Fig 2c Totals Over 10 Sizes (commit 69d2281) ===")
    print(tot.to_string(index=False))

    # FVA disagreement totals across the 30 unique instances (rep == 1)
    rep1 = raw[raw["rep"] == 1]
    fva_tot = rep1.groupby("Algorithm", as_index=False)[
        ["overclaim_1e6", "underclaim_1e6", "overclaim_1e9", "underclaim_1e9"]
    ].sum()
    fva_tot.to_csv(os.path.join(TAB_DIR, "fig2c_fva_adjudication.csv"), index=False)
    print("\n=== Fig 2c FVA Adjudication Across 30 Instances ===")
    print(fva_tot.to_string(index=False))

    colors = {
        "FastCC": "#008080",
        "SwiftCC": "#004080",
        "FASTERCC": "#00a0a0",
        "SPECTRA_CC": "#80c080",
    }

    def plot_bar_cc(df_agg, var_prefix, algos, ax):
        labels = sorted(df_agg["n_rxns"].unique())
        x = np.arange(len(labels))
        width = 0.8 / len(algos)
        ax.xaxis.grid(False)
        ax.yaxis.grid(True, linestyle="-", alpha=0.5)
        ax.set_axisbelow(True)
        for k, algo in enumerate(algos):
            vals = df_agg[df_agg["Algorithm"] == algo].set_index("n_rxns").reindex(labels)[f"{var_prefix}_mean"].values
            ax.bar(x + k * width, vals, width, color=colors[algo], label=algo)
        ax.set_xticks(x + width * (len(algos) - 1) / 2)
        ax.set_xticklabels(labels, fontsize=28, rotation=45, ha="right")
        ax.set_yscale("log")
        ax.tick_params(axis="y", labelsize=28)
        ax.legend(fontsize=28, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=len(algos), frameon=False)
        ylabel = "Runtime in seconds" if var_prefix == "runtime" else "Number of LPs solved"
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("Number of reactions in the input model", fontsize=32, fontweight="bold")
        ax.set_ylabel(ylabel, fontsize=32, fontweight="bold")

    fig, ax = plt.subplots(1, 2, figsize=(30, 10))
    plot_bar_cc(agg, "runtime", ["FastCC", "SwiftCC", "FASTERCC", "SPECTRA_CC"], ax[0])
    plot_bar_cc(agg, "LPs", ["FastCC", "FASTERCC", "SPECTRA_CC"], ax[1])
    plt.tight_layout()
    raw_2c_png = os.path.join(FIG_DIR, "SPECTRA_CC_FASTERCC_runtime.png")
    fig.savefig(raw_2c_png, bbox_inches="tight", dpi=150)
    fig.savefig(os.path.join(FIG_DIR, "SPECTRA_CC_FASTERCC_runtime.pdf"), bbox_inches="tight")
    plt.close(fig)

    merged_2c = os.path.join(FIG_DIR, "SPECTRA_CC_FASTERCC_runtime_merged.png")
    merge_side_by_side(os.path.join(SLIDE_DIR, "Slide2.PNG"), raw_2c_png, merged_2c, match_to="right", padding=10)
    add_top_caption(merged_2c, merged_2c, "Efficiency comparison for consistency check (CC)", 50, 100)

    return raw, agg


# ==============================================================================
# 4. NEW SUPPLEMENTARY FIGURE: Extracted Model Reaction Counts
#    Panel (a): Consistent Recon3D (10,600 rxns) across core sizes 20..10,580
#    Panel (b): Inconsistent Recon3D subnetworks across universal sizes 5,000..10,500
#    Panel (c): Inconsistent Recon3D subnetworks across core sizes 50..5,000
# ==============================================================================
def plot_extracted_model_sizes(me_raw, ccme_raw):
    # --- Panel (a) data: average across 3 timing repeats per draw first -> mean & SD across 3 draws ---
    me_arms = ["Fastcore", "Swiftcore-WR", "Swiftcore-R", "SPECTRA_ME", "SPECTRA_ME2"]
    me_sub = me_raw[me_raw["Algorithm"].isin(me_arms)].copy()
    me_by_draw = (
        me_sub.groupby(["n_rxns", "draw", "Algorithm"], as_index=False)["nExtracted"]
        .mean()
    )
    me_stats = (
        me_by_draw.groupby(["n_rxns", "Algorithm"], as_index=False)
        .agg(mean=("nExtracted", "mean"), sd=("nExtracted", "std"))
    )
    me_stats["sd"] = me_stats["sd"].fillna(0.0)
    me_stats.to_csv(os.path.join(TAB_DIR, "si_extracted_sizes_panel_a_consistent.csv"), index=False)

    # --- Panel (b) data: Inconsistent subnetworks by universal model size (5,000..10,500) ---
    # Average over the 10 core-set sizes per (InconsModelSize, Draw) -> mean & SD across 3 independent universal draws
    ccme_arms = ["FC", "SW", "SPcc_SPc", "SP"]
    ccme_labels = {
        "FC": "FastCC + Fastcore",
        "SW": "SwiftCC + Swiftcore",
        "SPcc_SPc": "SPECTRA_CC + SPECTRA_ME",
        "SP": "SPECTRA_CC_ME",
    }
    ccme_by_u_draw = (
        ccme_raw[ccme_raw["Algo"].isin(ccme_arms)]
        .groupby(["InconsModelSize", "Draw", "Algo"], as_index=False)["nExtractedFixedFC"]
        .mean()
    )
    ccme_u_stats = (
        ccme_by_u_draw.groupby(["InconsModelSize", "Algo"], as_index=False)
        .agg(mean=("nExtractedFixedFC", "mean"), sd=("nExtractedFixedFC", "std"))
    )
    ccme_u_stats["sd"] = ccme_u_stats["sd"].fillna(0.0)
    ccme_u_stats.to_csv(os.path.join(TAB_DIR, "si_extracted_sizes_panel_b_by_univ_size.csv"), index=False)

    # --- Panel (c) data: Inconsistent subnetworks by core-set size (50..5,000) ---
    # Average over the 12 universal sizes per (NoOfCoreRxns, Draw) -> mean & SD across 3 draws
    ccme_by_c_draw = (
        ccme_raw[ccme_raw["Algo"].isin(ccme_arms)]
        .groupby(["NoOfCoreRxns", "Draw", "Algo"], as_index=False)["nExtractedFixedFC"]
        .mean()
    )
    ccme_c_stats = (
        ccme_by_c_draw.groupby(["NoOfCoreRxns", "Algo"], as_index=False)
        .agg(mean=("nExtractedFixedFC", "mean"), sd=("nExtractedFixedFC", "std"))
    )
    ccme_c_stats["sd"] = ccme_c_stats["sd"].fillna(0.0)
    ccme_c_stats.to_csv(os.path.join(TAB_DIR, "si_extracted_sizes_panel_c_by_core_size.csv"), index=False)

    print("\n=== Extracted Model Size Summary - Consistent Recon3D (Mean across 10 core sizes) ===")
    print(me_stats.groupby("Algorithm")["mean"].mean().reindex(me_arms).round(1).to_string())
    print("\n=== Extracted Model Size Summary - Inconsistent Recon3D (Mean across 360 instances) ===")
    print(ccme_u_stats.groupby("Algo")["mean"].mean().reindex(ccme_arms).round(1).to_string())

    # --- Render publication-grade 2-row difference-bar figure (matching SI Fig. S11) ---
    piv_me = me_by_draw.pivot(index=["n_rxns", "draw"], columns="Algorithm", values="nExtracted").reset_index()
    for alg in ["Fastcore", "Swiftcore-WR", "Swiftcore-R", "SPECTRA_ME2"]:
        piv_me[f"diff_{alg}"] = piv_me[alg] - piv_me["SPECTRA_ME"]

    piv_cc = ccme_raw.pivot_table(
        index=["InconsModelSize", "Draw", "NoOfCoreRxns"], columns="Algo", values="nExtractedFixedFC", aggfunc="mean"
    ).reset_index()
    for alg in ["FC", "SW", "SPcc_SPc"]:
        piv_cc[f"diff_{alg}"] = piv_cc[alg] - piv_cc["SP"]

    PAL = {
        "SPECTRA": "#0D7A78",
        "SPECTRA_MILP": "#0B3C68",
        "Swiftcore": "#4E79A7",
        "Fastcore": "#D97736",
        "Single": "#64748B",
        "SPINE": "#1E293B",
        "GRID": "#CBD5E1",
    }

    def style_sub(ax):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color(PAL["SPINE"])
        ax.spines["bottom"].set_color(PAL["SPINE"])
        ax.spines["left"].set_linewidth(0.9)
        ax.spines["bottom"].set_linewidth(0.9)
        ax.grid(axis="y", linestyle="--", linewidth=0.55, color=PAL["GRID"], alpha=0.55, zorder=0)
        ax.set_axisbelow(True)

    fig_ex = plt.figure(figsize=(12.2, 7.4), dpi=300)
    gs_ex = fig_ex.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.44, wspace=0.24)
    ax_ea = fig_ex.add_subplot(gs_ex[0, :])
    ax_eb = fig_ex.add_subplot(gs_ex[1, 0])
    ax_ec = fig_ex.add_subplot(gs_ex[1, 1])

    sizes_ea = sorted(piv_me["n_rxns"].unique())
    x_ea = np.arange(len(sizes_ea))
    w_ea = 0.19
    sp_me_mean = piv_me["SPECTRA_ME"].mean()
    ax_ea.axhline(0.0, color=PAL["SPECTRA"], ls="--", lw=1.5, zorder=2,
                  label=f"SPECTRA_ME baseline (0 excess; mean {sp_me_mean:,.1f} rxns)")
    for idx, (alg, col_h, s_tag) in enumerate([
        ("Fastcore",     PAL["Fastcore"],     "*"),
        ("Swiftcore-WR", PAL["Swiftcore"],    "*"),
        ("Swiftcore-R",  PAL["Single"],       "n.s."),
        ("SPECTRA_ME2",  PAL["SPECTRA_MILP"], "*"),
    ]):
        m_v = [piv_me.loc[piv_me["n_rxns"] == s, f"diff_{alg}"].mean() for s in sizes_ea]
        s_v = [piv_me.loc[piv_me["n_rxns"] == s, f"diff_{alg}"].std(ddof=1) for s in sizes_ea]
        ov_m = piv_me[f"diff_{alg}"].mean()
        ax_ea.bar(x_ea + (idx - 1.5) * w_ea, m_v, width=w_ea, yerr=s_v, capsize=2.2,
                  color=col_h, edgecolor=PAL["SPINE"], lw=0.55, error_kw=dict(lw=0.8, ecolor="#334155"),
                  label=f"{alg} (mean {ov_m:+.1f} rxns, {s_tag})", zorder=3)
    style_sub(ax_ea)
    ax_ea.set_xticks(x_ea)
    ax_ea.set_xticklabels([f"{int(s):,}" for s in sizes_ea])
    ax_ea.set_xlabel("Core reaction set size |C| (flux-consistent Recon3D, 10,600 reactions)", fontweight="bold")
    ax_ea.set_ylabel("Excess reactions over SPECTRA_ME\n(Delta|N| = |N_method| - |N_SPECTRA_ME|)", fontweight="bold")
    ax_ea.set_title("a   Consistent Recon3D extraction: extra non-core reactions retained relative to SPECTRA_ME",
                    loc="left", fontweight="bold", pad=8)
    ax_ea.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.2)

    by_u_draw = piv_cc.groupby(["InconsModelSize", "Draw"], as_index=False)[["diff_FC", "diff_SW", "diff_SPcc_SPc"]].mean()
    by_c_draw = piv_cc.groupby(["NoOfCoreRxns", "Draw"], as_index=False)[["diff_FC", "diff_SW", "diff_SPcc_SPc"]].mean()
    sp_cc_mean = piv_cc["SP"].mean()
    pal_bc = [
        ("diff_FC",       PAL["Fastcore"],     f"FastCC+Fastcore (mean {piv_cc['diff_FC'].mean():+.1f} rxns, *)"),
        ("diff_SW",       PAL["Swiftcore"],    f"SwiftCC+Swiftcore (mean {piv_cc['diff_SW'].mean():+.1f} rxns, *)"),
        ("diff_SPcc_SPc", PAL["SPECTRA_MILP"], f"SPECTRA_CC+SPECTRA_ME (mean {piv_cc['diff_SPcc_SPc'].mean():+.1f} rxns, n.s.)"),
    ]
    for ax_sub, df_g, g_col, xlab, tit in [
        (ax_eb, by_u_draw, "InconsModelSize", "Inconsistent universal subnetwork size |U|", "b   Inconsistent subnetworks (by universal size |U|)"),
        (ax_ec, by_c_draw, "NoOfCoreRxns",    "Requested core set size |C|",                "c   Inconsistent subnetworks (by requested core size |C|)"),
    ]:
        g_vals = sorted(df_g[g_col].unique())
        xg = np.arange(len(g_vals))
        ax_sub.axhline(0.0, color=PAL["SPECTRA"], ls="--", lw=1.5, zorder=2,
                       label=f"SPECTRA_CC_ME baseline (mean {sp_cc_mean:,.1f} rxns)")
        for idx, (ck, ch, lb) in enumerate(pal_bc):
            mv = [df_g.loc[df_g[g_col] == u, ck].mean() for u in g_vals]
            sv = [df_g.loc[df_g[g_col] == u, ck].std(ddof=1) for u in g_vals]
            ax_sub.bar(xg + (idx - 1) * 0.26, mv, width=0.26, yerr=sv, capsize=2.0,
                       color=ch, edgecolor=PAL["SPINE"], lw=0.5, error_kw=dict(lw=0.8, ecolor="#334155"), label=lb, zorder=3)
        style_sub(ax_sub)
        ax_sub.set_xticks(xg)
        ax_sub.set_xticklabels([f"{int(u):,}" for u in g_vals], rotation=35, ha="right")
        ax_sub.set_xlabel(xlab, fontweight="bold")
        ax_sub.set_ylabel("Excess reactions over SPECTRA_CC_ME (Delta|N|)", fontweight="bold")
        ax_sub.set_title(tit, loc="left", fontweight="bold", pad=8)
    ax_eb.set_ylim(-118, 136)
    ax_ec.set_ylim(-46, 60)
    ax_eb.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.6)

    out_pdf = os.path.join(FIG_DIR, "SPECTRA_extracted_model_sizes.pdf")
    out_png = os.path.join(FIG_DIR, "SPECTRA_extracted_model_sizes.png")
    fig_ex.savefig(out_pdf, bbox_inches="tight")
    fig_ex.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig_ex)
    print(f"Saved Supplementary Figure: {out_pdf} & {out_png}")


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    os.makedirs(TAB_DIR, exist_ok=True)

    me_raw, me_agg = process_fig2a()
    ccme_raw, ccme_agg = process_fig2b()
    cc_raw, cc_agg = process_fig2c()
    plot_extracted_model_sizes(me_raw, ccme_raw)
    print("\n=== ALL FIGURES AND SUMMARY TABLES GENERATED SUCCESSFULLY ===")


if __name__ == "__main__":
    main()
