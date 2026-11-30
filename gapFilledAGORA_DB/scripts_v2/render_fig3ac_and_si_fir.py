#!/usr/bin/env python3
"""
render_fig3ac_and_si_fir.py
Regenerates Main Figures 3a & 3c and all Case Study 1 Supplementary Figures on fir,
strictly matching the SPECTRA manuscript color palette:
  - fastGapFill: #80c080 (sage green)   [light tint: #c2e0c2]
  - minNetLP:    #008080 (deep teal)    [light tint: #7fc4c4]
  - minNetMILP:  #004080 (deep navy)    [light tint: #6b93bd]
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, gaussian_kde

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch
import seaborn as sns
from sklearn.manifold import TSNE

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]

INK = "#111827"
C_FGF = "#80c080"
C_LP = "#008080"
C_MILP = "#004080"

C_FGF_LT = "#c2e0c2"
C_LP_LT = "#7fc4c4"
C_MILP_LT = "#6b93bd"


def draw_full_violin(ax, vals, x_center, color, width=0.54, clip_min=0.0, clip_max=None):
    vals = np.asarray(vals, dtype=float)
    vals_kde = vals if clip_max is None else vals[vals <= clip_max]
    kde = gaussian_kde(vals_kde, bw_method="scott")
    bw = kde.factor * np.std(vals_kde, ddof=1)
    y_lo = max(clip_min, vals_kde.min() - 1.1 * bw) if clip_min is not None else vals_kde.min() - 1.1 * bw
    y_hi = min(clip_max, vals_kde.max() + 1.1 * bw) if clip_max is not None else vals_kde.max() + 1.1 * bw
    y_grid = np.linspace(y_lo, y_hi, 300)
    dens = kde(y_grid)
    dens_max = dens.max()
    half_w = 0.5 * width * (dens / dens_max)

    ax.fill_betweenx(
        y_grid, x_center - half_w, x_center + half_w,
        facecolor=color, edgecolor=INK, linewidth=1.75, alpha=0.92, zorder=2
    )
    q_col = "#ffffff" if color == C_MILP else INK
    for q, q_lw in [(25, 1.55), (50, 2.30), (75, 1.55)]:
        qv = np.percentile(vals, q)
        if y_lo <= qv <= y_hi:
            hw = 0.5 * width * float(kde([qv])[0]) / dens_max
            ax.plot([x_center - hw, x_center + hw], [qv, qv],
                    linestyle="--", linewidth=q_lw, color=q_col, zorder=3)
    return y_hi


def draw_half_violin(ax, vals, x_center, side, color, width=0.30, gap=0.045, clip_min=0.0, clip_max=None):
    vals = np.asarray(vals, dtype=float)
    vals_kde = vals if clip_max is None else vals[vals <= clip_max]
    kde = gaussian_kde(vals_kde, bw_method="scott")
    bw = kde.factor * np.std(vals_kde, ddof=1)
    y_lo = max(clip_min, vals_kde.min() - 1.1 * bw) if clip_min is not None else vals_kde.min() - 1.1 * bw
    y_hi = min(clip_max, vals_kde.max() + 1.1 * bw) if clip_max is not None else vals_kde.max() + 1.1 * bw
    y_grid = np.linspace(y_lo, y_hi, 300)
    dens = kde(y_grid)
    dens_max = dens.max()
    sign = -1.0 if side == "left" else 1.0
    x_base = x_center + sign * gap
    x_edge = x_base + sign * (dens / dens_max * width)

    ax.fill_betweenx(
        y_grid, x_base, x_edge,
        facecolor=color, edgecolor=INK, linewidth=1.6, alpha=0.93, zorder=2
    )
    q_col = "#ffffff" if color == C_MILP else INK
    for q, q_lw in [(25, 1.45), (50, 2.15), (75, 1.45)]:
        qv = np.percentile(vals, q)
        if y_lo <= qv <= y_hi:
            dq = float(kde([qv])[0]) / dens_max * width
            ax.plot([x_base, x_base + sign * dq], [qv, qv],
                    linestyle="--", linewidth=q_lw, color=q_col, zorder=3)
    return y_hi


def add_sq_bracket(ax, x1, x2, y, h, pval, lw=2.6, star_fs=25, ns_fs=15):
    label = "*" if pval < 0.05 else "n.s."
    ax.plot(
        [x1, x1, x2, x2], [y, y + h, y + h, y],
        color=INK, linewidth=lw, solid_joinstyle="miter", solid_capstyle="butt",
        clip_on=False, zorder=6
    )
    fs = star_fs if label == "*" else ns_fs
    dy = 0.02 * h if label == "*" else 0.16 * h
    txt = ax.text(
        0.5 * (x1 + x2), y + h + dy, label,
        ha="center", va="bottom", fontweight="bold", fontsize=fs, color=INK,
        clip_on=False, zorder=7
    )
    if label == "*":
        txt.set_path_effects([pe.withStroke(linewidth=0.9, foreground=INK)])


# ==============================================================================
# 1. MAIN FIGURE 3a (N = 6,488 CLEAN-weighted) & SI Unweighted (N = 7,302)
# ==============================================================================
def render_3algo_vertical(df_fgf, df_lp, df_milp, out_stem, out_dir, is_main_3a=True):
    rng = np.random.default_rng(42)
    idx100 = np.sort(rng.choice(len(df_lp), size=100, replace=False))

    metrics = [
        ("jaccard",   "Jaccard index"),
        ("f1",        "F1 score"),
        ("precision", "Precision"),
        ("recall",    "Recall"),
    ]

    fig, axes = plt.subplots(4, 1, figsize=(7.40, 18.85), dpi=400)
    plt.subplots_adjust(left=0.215, right=0.975, top=0.972, bottom=0.068, hspace=0.165)

    for row_i, (col, ylabel) in enumerate(metrics):
        ax = axes[row_i]
        v_fgf = df_fgf[col].to_numpy(float)
        v_lp = df_lp[col].to_numpy(float)
        v_milp = df_milp[col].to_numpy(float)

        t0 = draw_full_violin(ax, v_fgf,  0.0, C_FGF,  width=0.54, clip_min=0.0, clip_max=1.0)
        t1 = draw_full_violin(ax, v_lp,   1.0, C_LP,   width=0.54, clip_min=0.0, clip_max=1.0)
        t2 = draw_full_violin(ax, v_milp, 2.0, C_MILP, width=0.54, clip_min=0.0, clip_max=1.0)

        # 100 paired sample lines between adjacent algorithms
        for xa, xb, va, vb in [(0.0, 1.0, v_fgf[idx100], v_lp[idx100]),
                               (1.0, 2.0, v_lp[idx100],  v_milp[idx100])]:
            segs = np.column_stack([np.full(100, xa), va, np.full(100, xb), vb]).reshape(-1, 2, 2)
            ax.add_collection(LineCollection(segs, colors=INK, linewidths=0.65, alpha=0.24, zorder=1))

        ax.set_xlim(-0.48, 2.48)
        ax.set_ylim(0.0, 1.30)
        ax.set_yticks([0, 0.5, 1])
        ax.set_yticklabels(["0", "0.5", "1"], fontweight="bold", fontsize=21.5, color=INK)
        ax.set_ylabel(ylabel, fontweight="bold", fontsize=23.5, labelpad=8, color=INK)

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(3.0)
        ax.spines["left"].set_color(INK)
        ax.spines["left"].set_bounds(0.0, 1.0)
        ax.spines["bottom"].set_linewidth(3.0)
        ax.spines["bottom"].set_color(INK)
        ax.tick_params(axis="y", direction="out", length=8.0, width=3.0, pad=6, colors=INK)

        # Pairwise two-sided Wilcoxon signed-rank brackets
        p01 = wilcoxon(v_lp,   v_fgf,  alternative="two-sided").pvalue
        p12 = wilcoxon(v_milp, v_lp,   alternative="two-sided").pvalue
        p02 = wilcoxon(v_milp, v_fgf,  alternative="two-sided").pvalue

        y_base = max(t0, t1, t2, 0.94) + 0.035
        h_b = 0.042
        add_sq_bracket(ax, 0.0, 0.96, y_base, h_b, p01, lw=2.8, star_fs=27, ns_fs=16)
        add_sq_bracket(ax, 1.04, 2.0, y_base, h_b, p12, lw=2.8, star_fs=27, ns_fs=16)
        add_sq_bracket(ax, 0.0, 2.0,  y_base + 0.145, h_b, p02, lw=2.8, star_fs=27, ns_fs=16)

        if row_i == 3:
            ax.set_xticks([0.0, 1.0, 2.0])
            ax.set_xticklabels(["fastGapFill", "minNetLP", "minNetMILP"],
                               fontweight="bold", fontsize=17.5, color=INK)
            ax.tick_params(axis="x", direction="out", length=8.0, width=3.0, pad=7, colors=INK)
            ax.set_xlabel("Algorithm", fontweight="bold", fontsize=23.5, labelpad=11, color=INK)
        else:
            ax.set_xticks([])

    pdf_p = os.path.join(out_dir, f"{out_stem}.pdf")
    png_p = os.path.join(out_dir, f"{out_stem}.png")
    fig.savefig(pdf_p, facecolor="white")
    fig.savefig(png_p, dpi=400, facecolor="white")
    plt.close(fig)
    print(f"Saved {out_stem}:", pdf_p, png_p)


# ==============================================================================
# 2. SI FIGURE: 6-Way Split-Violin (Unweighted vs. CLEAN-Weighted, N = 6,488)
# ==============================================================================
def render_6way_split_supply(fgf_u, fgf_w, lp_u, lp_w, milp_u, milp_w, out_dir):
    # Align on the 6,488 CLEAN models
    models_w = lp_w["model"]
    fgf_u6 = fgf_u.set_index("model").loc[models_w].reset_index()
    lp_u6 = lp_u.set_index("model").loc[models_w].reset_index()
    milp_u6 = milp_u.set_index("model").loc[models_w].reset_index()

    rng = np.random.default_rng(42)
    idx100 = np.sort(rng.choice(len(lp_w), size=100, replace=False))

    metrics = [
        ("jaccard",   "Jaccard index"),
        ("f1",        "F1 score"),
        ("precision", "Precision"),
        ("recall",    "Recall"),
    ]

    fig, axes = plt.subplots(4, 1, figsize=(10.5, 18.2), dpi=350)
    plt.subplots_adjust(left=0.11, right=0.98, top=0.945, bottom=0.065, hspace=0.18)

    gap = 0.048
    width = 0.31

    for row_i, (col, ylabel) in enumerate(metrics):
        ax = axes[row_i]
        pairs = [
            (0.0, fgf_u6[col].to_numpy(float),  fgf_w[col].to_numpy(float),  C_FGF_LT,  C_FGF),
            (1.0, lp_u6[col].to_numpy(float),   lp_w[col].to_numpy(float),   C_LP_LT,   C_LP),
            (2.0, milp_u6[col].to_numpy(float), milp_w[col].to_numpy(float), C_MILP_LT, C_MILP),
        ]

        tops = []
        for xc, vu, vw, cu, cw in pairs:
            tu = draw_half_violin(ax, vu, xc, "left",  cu, width=width, gap=gap, clip_min=0.0, clip_max=1.0)
            tw = draw_half_violin(ax, vw, xc, "right", cw, width=width, gap=gap, clip_min=0.0, clip_max=1.0)
            tops.extend([tu, tw])

            segs = np.column_stack([
                np.full(100, xc - gap), vu[idx100],
                np.full(100, xc + gap), vw[idx100]
            ]).reshape(-1, 2, 2)
            ax.add_collection(LineCollection(segs, colors=INK, linewidths=0.70, alpha=0.35, zorder=3))

            pw_in = wilcoxon(vw, vu, alternative="greater").pvalue
            add_sq_bracket(ax, xc - 0.23, xc + 0.23, max(tu, tw) + 0.03, 0.038, pw_in, lw=2.1, star_fs=21, ns_fs=13)

        # Inter-algorithm brackets on CLEAN-weighted right halves
        y_inter = max(tops) + 0.175
        p_fgf_lp = wilcoxon(lp_w[col].to_numpy(float),   fgf_w[col].to_numpy(float), alternative="two-sided").pvalue
        p_lp_milp = wilcoxon(milp_w[col].to_numpy(float), lp_w[col].to_numpy(float),  alternative="two-sided").pvalue
        p_fgf_milp = wilcoxon(milp_w[col].to_numpy(float), fgf_w[col].to_numpy(float), alternative="two-sided").pvalue

        add_sq_bracket(ax, 0.0 + gap, 1.0 - 0.02, y_inter, 0.038, p_fgf_lp, lw=2.1, star_fs=21, ns_fs=13)
        add_sq_bracket(ax, 1.0 + 0.02, 2.0 + gap, y_inter, 0.038, p_lp_milp, lw=2.1, star_fs=21, ns_fs=13)
        add_sq_bracket(ax, 0.0 + gap, 2.0 + gap, y_inter + 0.135, 0.038, p_fgf_milp, lw=2.1, star_fs=21, ns_fs=13)

        ax.set_xlim(-0.50, 2.50)
        ax.set_ylim(0.0, 1.38)
        ax.set_yticks([0.0, 0.5, 1.0])
        ax.set_yticklabels(["0.0", "0.5", "1.0"], fontweight="bold", fontsize=16, color=INK)
        ax.set_ylabel(ylabel, fontweight="bold", fontsize=19, color=INK)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(2.4)
        ax.spines["left"].set_bounds(0.0, 1.0)
        ax.spines["bottom"].set_linewidth(2.4)
        ax.tick_params(axis="y", direction="out", length=6.5, width=2.4, colors=INK)

        if row_i == 0:
            leg_handles = [
                Patch(facecolor=C_FGF_LT,  edgecolor=INK, label="fastGapFill - Unweighted ($w_i = 1$)"),
                Patch(facecolor=C_FGF,     edgecolor=INK, label="fastGapFill - CLEAN-weighted"),
                Patch(facecolor=C_LP_LT,   edgecolor=INK, label="minNetLP - Unweighted ($w_i = 1$)"),
                Patch(facecolor=C_LP,      edgecolor=INK, label="minNetLP - CLEAN-weighted"),
                Patch(facecolor=C_MILP_LT, edgecolor=INK, label="minNetMILP - Unweighted ($w_i = 1$)"),
                Patch(facecolor=C_MILP,    edgecolor=INK, label="minNetMILP - CLEAN-weighted"),
            ]
            ax.legend(handles=leg_handles, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.03),
                      frameon=True, fontsize=11.5)

        if row_i == 3:
            ax.set_xticks([0.0, 1.0, 2.0])
            ax.set_xticklabels(["fastGapFill", "minNetLP", "minNetMILP"], fontweight="bold", fontsize=17, color=INK)
            ax.tick_params(axis="x", direction="out", length=6.5, width=2.4, colors=INK)
            ax.set_xlabel("Algorithm - Left: Unweighted ($w_i = 1$) | Right: CLEAN-Weighted ($N = 6{,}488$)",
                          fontweight="bold", fontsize=14.5, labelpad=10, color=INK)
        else:
            ax.set_xticks([0.0, 1.0, 2.0])
            ax.set_xticklabels([])
            ax.tick_params(axis="x", direction="out", length=5.0, width=2.2, colors=INK)

    for ext in ("pdf", "png"):
        p = os.path.join(out_dir, f"fig_30del_6way_split_6488.{ext}")
        fig.savefig(p, dpi=350, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print("Saved SI 6-way split figure.")


# ==============================================================================
# 3. SI FIGURE: Reaction-Recovery Counts (TP, FN, FP) & Runtime (cm_random_rxn_rem)
# ==============================================================================
def render_cm_and_runtime(fgf_w, lp_w, milp_w, out_dir):
    rng = np.random.default_rng(42)
    idx100 = np.sort(rng.choice(len(lp_w), size=100, replace=False))

    fig, axes = plt.subplots(2, 2, figsize=(15.2, 11.2), dpi=350)
    axes = axes.ravel()

    specs = [
        ("tp",          "True Positives (TP)",      None,  False),
        ("fn",          "False Negatives (FN)",     None,  False),
        ("fp",          "False Positives (FP)",     420.0, False),
        ("runtime_sec", "Runtime per model (s)",    None,  True),
    ]

    for i, (col, ylabel, clip_hi, is_log) in enumerate(specs):
        ax = axes[i]
        v0 = fgf_w[col].to_numpy(float)
        v1 = lp_w[col].to_numpy(float)
        v2 = milp_w[col].to_numpy(float)

        if not is_log:
            t0 = draw_full_violin(ax, v0, 0.0, C_FGF,  width=0.55, clip_min=0.0, clip_max=clip_hi)
            t1 = draw_full_violin(ax, v1, 1.0, C_LP,   width=0.55, clip_min=0.0, clip_max=clip_hi)
            t2 = draw_full_violin(ax, v2, 2.0, C_MILP, width=0.55, clip_min=0.0, clip_max=clip_hi)

            for xa, xb, va, vb in [(0.0, 1.0, v0[idx100], v1[idx100]),
                                   (1.0, 2.0, v1[idx100], v2[idx100])]:
                if clip_hi is not None:
                    mask = (va <= clip_hi) & (vb <= clip_hi)
                    va, vb = va[mask], vb[mask]
                segs = np.column_stack([np.full(len(va), xa), va, np.full(len(vb), xb), vb]).reshape(-1, 2, 2)
                ax.add_collection(LineCollection(segs, colors=INK, linewidths=0.65, alpha=0.25, zorder=1))

            ymax_data = max(t0, t1, t2)
            ax.set_ylim(0.0, ymax_data * 1.28)
            p01 = wilcoxon(v1, v0, alternative="two-sided").pvalue
            p12 = wilcoxon(v2, v1, alternative="two-sided").pvalue
            p02 = wilcoxon(v2, v0, alternative="two-sided").pvalue
            yb = ymax_data * 1.04
            hb = ymax_data * 0.038
            add_sq_bracket(ax, 0.0, 0.96, yb, hb, p01, lw=2.2, star_fs=20, ns_fs=13)
            add_sq_bracket(ax, 1.04, 2.0, yb, hb, p12, lw=2.2, star_fs=20, ns_fs=13)
            add_sq_bracket(ax, 0.0, 2.0, yb + ymax_data * 0.115, hb, p02, lw=2.2, star_fs=20, ns_fs=13)
        else:
            # Log10 KDE violin for runtime
            lv0, lv1, lv2 = np.log10(np.maximum(v0, 1e-2)), np.log10(np.maximum(v1, 1e-2)), np.log10(np.maximum(v2, 1e-2))
            t0 = draw_full_violin(ax, lv0, 0.0, C_FGF,  width=0.55, clip_min=-0.5, clip_max=3.0)
            t1 = draw_full_violin(ax, lv1, 1.0, C_LP,   width=0.55, clip_min=-0.5, clip_max=3.0)
            t2 = draw_full_violin(ax, lv2, 2.0, C_MILP, width=0.55, clip_min=-0.5, clip_max=3.0)
            for xa, xb, va, vb in [(0.0, 1.0, lv0[idx100], lv1[idx100]),
                                   (1.0, 2.0, lv1[idx100], lv2[idx100])]:
                segs = np.column_stack([np.full(len(va), xa), va, np.full(len(vb), xb), vb]).reshape(-1, 2, 2)
                ax.add_collection(LineCollection(segs, colors=INK, linewidths=0.65, alpha=0.25, zorder=1))

            ax.set_ylim(-0.2, 3.85)
            ax.set_yticks([0, 1, 2, 3])
            ax.set_yticklabels(["$10^0$", "$10^1$", "$10^2$", "$10^3$"], fontweight="bold", fontsize=14, color=INK)
            p01 = wilcoxon(v1, v0, alternative="two-sided").pvalue
            p12 = wilcoxon(v2, v1, alternative="two-sided").pvalue
            p02 = wilcoxon(v2, v0, alternative="two-sided").pvalue
            add_sq_bracket(ax, 0.0, 0.96, 3.05, 0.12, p01, lw=2.2, star_fs=20, ns_fs=13)
            add_sq_bracket(ax, 1.04, 2.0, 3.05, 0.12, p12, lw=2.2, star_fs=20, ns_fs=13)
            add_sq_bracket(ax, 0.0, 2.0,  3.42, 0.12, p02, lw=2.2, star_fs=20, ns_fs=13)

        ax.set_xlim(-0.5, 2.5)
        ax.set_xticks([0.0, 1.0, 2.0])
        ax.set_xticklabels(["fastGapFill", "minNetLP", "minNetMILP"], fontweight="bold", fontsize=14.5, color=INK)
        ax.set_xlabel("Algorithm", fontweight="bold", fontsize=15.5, labelpad=6, color=INK)
        ax.set_ylabel(ylabel, fontweight="bold", fontsize=16.5, color=INK)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(2.2)
        ax.spines["bottom"].set_linewidth(2.2)
        ax.tick_params(axis="both", labelsize=13.5, width=2.0, length=5.5, colors=INK)

    plt.tight_layout(pad=2.0)
    for ext in ("pdf", "png"):
        p = os.path.join(out_dir, f"cm_random_rxn_rem.{ext}")
        fig.savefig(p, dpi=350, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print("Saved cm_random_rxn_rem.{pdf,png}")


# ==============================================================================
# 4. SI FIGURE: Quantitative Taxonomic Clustering (Manuscript Palette + Brackets)
# ==============================================================================
def render_q424_clustering(q424_csv, null_csv, out_dir):
    df = pd.read_csv(q424_csv)
    dfn = pd.read_csv(null_csv)
    sub = df[df["scope"] == "All_7302_AGORA2"].copy()
    subn = dfn[dfn["scope"] == "All_7302_AGORA2"].copy()

    def get_row(lvl, feat):
        return sub[(sub["taxonomic_level"] == lvl) & (sub["feature_set"] == feat)].iloc[0]

    def get_sd(lvl, null_name, col):
        s = subn[(subn["taxonomic_level"] == lvl) & (subn["null_model"] == null_name)][col]
        return float(s.std(ddof=1)) if len(s) > 1 else 0.0

    cu = get_row("Class",  "Null_Uniform_CandidatePool_MeanOf100")
    cf = get_row("Class",  "Null_FreqWeighted_CandidatePool_MeanOf100")
    cn = get_row("Class",  "Newly_Added_Reactions")
    ca = get_row("Class",  "All_GapFilled_Reactions")

    fu = get_row("Family", "Null_Uniform_CandidatePool_MeanOf100")
    ff = get_row("Family", "Null_FreqWeighted_CandidatePool_MeanOf100")
    fn = get_row("Family", "Newly_Added_Reactions")
    fa = get_row("Family", "All_GapFilled_Reactions")

    # Exact manuscript palette:
    # Uniform Null: #d1dce5 | Freq-Matched Null: #94a3b8
    # SPECTRA Newly Added Rxns: #004080 (Class) & #5b84ad hatched (Family)
    # All Gap-Filled Model Rxns: #008080 (Class) & #80c080 hatched (Family)
    cols_class = ["#d1dce5", "#94a3b8", C_MILP, C_LP]
    cols_family = ["#e2e8f0", "#cbd5e1", "#5b84ad", C_FGF]

    panels = [
        ("PERMANOVA $R^2$",
         [cu["permanova_R2"], cf["permanova_R2"], cn["permanova_R2"], ca["permanova_R2"]],
         [get_sd("Class", "Null_Uniform_CandidatePool", "permanova_R2"), get_sd("Class", "Null_FreqWeighted_CandidatePool", "permanova_R2"), 0.0, 0.0],
         [fu["permanova_R2"], ff["permanova_R2"], fn["permanova_R2"], fa["permanova_R2"]],
         [get_sd("Family", "Null_Uniform_CandidatePool", "permanova_R2"), get_sd("Family", "Null_FreqWeighted_CandidatePool", "permanova_R2"), 0.0, 0.0],
         (0.0, 0.82)),
        ("5-NN Taxonomic Accuracy",
         [cu["knn5_acc"], cf["knn5_acc"], cn["knn5_acc"], ca["knn5_acc"]],
         [get_sd("Class", "Null_Uniform_CandidatePool", "knn5_acc"), get_sd("Class", "Null_FreqWeighted_CandidatePool", "knn5_acc"), 0.0, 0.0],
         [fu["knn5_acc"], ff["knn5_acc"], fn["knn5_acc"], fa["knn5_acc"]],
         [get_sd("Family", "Null_Uniform_CandidatePool", "knn5_acc"), get_sd("Family", "Null_FreqWeighted_CandidatePool", "knn5_acc"), 0.0, 0.0],
         (0.0, 1.30)),
        ("Normalized Mutual Info (NMI)",
         [cu["nmi"], cf["nmi"], cn["nmi"], ca["nmi"]],
         [get_sd("Class", "Null_Uniform_CandidatePool", "nmi"), get_sd("Class", "Null_FreqWeighted_CandidatePool", "nmi"), 0.0, 0.0],
         [fu["nmi"], ff["nmi"], fn["nmi"], fa["nmi"]],
         [get_sd("Family", "Null_Uniform_CandidatePool", "nmi"), get_sd("Family", "Null_FreqWeighted_CandidatePool", "nmi"), 0.0, 0.0],
         (0.0, 0.90)),
        ("Jaccard Silhouette Score",
         [cu["silhouette"], cf["silhouette"], cn["silhouette"], ca["silhouette"]],
         [get_sd("Class", "Null_Uniform_CandidatePool", "silhouette"), get_sd("Class", "Null_FreqWeighted_CandidatePool", "silhouette"), 0.0, 0.0],
         [fu["silhouette"], ff["silhouette"], fn["silhouette"], fa["silhouette"]],
         [get_sd("Family", "Null_Uniform_CandidatePool", "silhouette"), get_sd("Family", "Null_FreqWeighted_CandidatePool", "silhouette"), 0.0, 0.0],
         (-0.05, 0.34)),
    ]

    x = np.arange(4)
    bw = 0.35
    x_labels = [
        "Uniform Null\n($U \\setminus M_i$)",
        "Freq-Matched Null\n($U \\setminus M_i$)",
        "SPECTRA Newly\nAdded Rxns",
        "All Gap-Filled\nModel Rxns",
    ]

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 10.8), dpi=350)
    axes = axes.ravel()

    for idx, (ylabel, vc, ec, vf, ef, ylims) in enumerate(panels):
        ax = axes[idx]
        ax.axhline(0.0, color="#64748b", linestyle="--", linewidth=1.1, zorder=1)

        for j in range(4):
            ax.bar(x[j] - bw / 2 - 0.015, vc[j], width=bw, color=cols_class[j],
                   edgecolor=INK, linewidth=1.35, zorder=3)
            ax.bar(x[j] + bw / 2 + 0.015, vf[j], width=bw, color=cols_family[j],
                   edgecolor=INK, linewidth=1.35, hatch="//", zorder=3)
            if ec[j] > 0:
                ax.errorbar(x[j] - bw / 2 - 0.015, vc[j], yerr=ec[j], fmt="none",
                            ecolor=INK, elinewidth=1.5, capsize=3.5, zorder=4)
            if ef[j] > 0:
                ax.errorbar(x[j] + bw / 2 + 0.015, vf[j], yerr=ef[j], fmt="none",
                            ecolor=INK, elinewidth=1.5, capsize=3.5, zorder=4)

            # Value annotations above/below bars
            span = ylims[1] - ylims[0]
            for xp, val in [(x[j] - bw / 2 - 0.015, vc[j]), (x[j] + bw / 2 + 0.015, vf[j])]:
                if val >= 0:
                    ax.text(xp, val + 0.018 * span, f"{val:.3f}", ha="center", va="bottom",
                            fontsize=9.8, fontweight="bold", color=INK)
                else:
                    ax.text(xp, val - 0.022 * span, f"{val:.3f}", ha="center", va="top",
                            fontsize=9.8, fontweight="bold", color=INK)

        # Significance brackets comparing SPECTRA Newly Added Rxns (x=2) vs Nulls (x=0, x=1)
        span = ylims[1] - ylims[0]
        top_new = max(vc[2], vf[2])
        yb1 = top_new + 0.085 * span
        yb2 = top_new + 0.175 * span
        hb = 0.030 * span
        add_sq_bracket(ax, 1.0, 2.0, yb1, hb, 0.001, lw=1.9, star_fs=17, ns_fs=12)
        add_sq_bracket(ax, 0.0, 2.0, yb2, hb, 0.001, lw=1.9, star_fs=17, ns_fs=12)

        ax.set_xticks(x)
        ax.set_xticklabels(x_labels, fontweight="bold", fontsize=11.5, color=INK)
        ax.set_ylabel(ylabel, fontweight="bold", fontsize=14.5, color=INK)
        ax.set_ylim(ylims)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(2.0)
        ax.spines["bottom"].set_linewidth(2.0)
        ax.tick_params(axis="y", labelsize=12.0, width=1.8, length=5.0, colors=INK)

        if idx == 0:
            leg_handles = [
                Patch(facecolor=C_MILP, edgecolor=INK, label="Top 20 Classes ($N = 7{,}259$, solid)"),
                Patch(facecolor="#5b84ad", edgecolor=INK, hatch="//", label="Top 20 Families ($N = 6{,}008$, hatched)"),
            ]
            ax.legend(handles=leg_handles, loc="upper left", frameon=True, fontsize=11.2)

    fig.suptitle("Quantitative Taxonomic Clustering in Jaccard Space: Newly Added vs. Null & Full Reconstructions",
                 fontsize=16.5, fontweight="bold", color=INK, y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.97], pad=1.8)
    for ext in ("pdf", "png"):
        p = os.path.join(out_dir, f"fig_q424_taxonomic_clustering.{ext}")
        fig.savefig(p, dpi=350, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print("Saved fig_q424_taxonomic_clustering.{pdf,png}")


# ==============================================================================
# 5. MAIN FIGURE 3c & SI t-SNE FIGURES (Matching tSNE_plot_rxns.ipynb & ss)
# ==============================================================================
def load_nonzero_df(csv_path, index_names):
    mat = pd.read_csv(csv_path, index_col=0)
    mat.index = mat.index.astype(str).str.replace(".mat", "", regex=False)
    mat = mat.loc[index_names]
    mat = mat.loc[:, (mat != 0).any(axis=0)]
    return mat


def set_clean_tsne_axes(ax, emb_list, show_x, show_y):
    max_val = max(np.max(np.abs(e)) for e in emb_list)
    lim = 100 if max_val <= 98 else int(np.ceil((max_val + 5) / 25.0) * 25)
    step = 25 if lim <= 125 else 50
    ticks = np.arange(-lim, lim + 1, step)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xticklabels(ticks if show_x else [], fontsize=12)
    ax.set_yticklabels(ticks if show_y else [], fontsize=12)


def render_tsne_2x2(data_all, data_new, df_fam, df_cls, out_stem, out_dir):
    fig, ax = plt.subplots(2, 3, figsize=(25, 7.2), gridspec_kw={"width_ratios": [1, 1, 0.26]}, dpi=350)

    def plot_col(data, axes_col, show_leg, t1, t2):
        d1 = data.loc[df_fam.index]
        y1 = df_fam.loc[d1.index, "Family"].values
        d2 = data.loc[df_cls.index]
        y2 = df_cls.loc[d2.index, "Class"].values

        X_t1 = TSNE(n_components=2, perplexity=30, random_state=42, n_jobs=-1).fit_transform(d1.values)
        X_t2 = TSNE(n_components=2, perplexity=30, random_state=42, n_jobs=-1).fit_transform(d2.values)

        pal1 = sns.color_palette("hsv", len(np.unique(y1)))
        pal2 = sns.color_palette("hsv", len(np.unique(y2)))

        sns.scatterplot(x=X_t1[:, 0], y=X_t1[:, 1], hue=y1, palette=pal1,
                        legend="full" if show_leg else False, alpha=0.72, s=28, ax=axes_col[0])
        sns.scatterplot(x=X_t2[:, 0], y=X_t2[:, 1], hue=y2, palette=pal2,
                        legend="full" if show_leg else False, alpha=0.72, s=28, ax=axes_col[1])

        if show_leg:
            axes_col[0].legend(ncol=2, bbox_to_anchor=(1.04, 1.05), loc="upper left", borderaxespad=0, fontsize=12)
            axes_col[1].legend(ncol=2, bbox_to_anchor=(1.04, 1.05), loc="upper left", borderaxespad=0, fontsize=12)

        axes_col[0].set_title(t1, fontsize=15)
        axes_col[1].set_title(t2, fontsize=15)
        return X_t1, X_t2

    e_all_f, e_all_c = plot_col(
        data_all, [ax[0, 0], ax[1, 0]], False,
        "tSNE plot with top 20 abundant families (All reactions)",
        "tSNE plot with top 20 abundant classes (All reactions)"
    )
    e_new_f, e_new_c = plot_col(
        data_new, [ax[0, 1], ax[1, 1]], True,
        "tSNE plot with top 20 abundant families (New reactions)",
        "tSNE plot with top 20 abundant classes (New reactions)"
    )

    set_clean_tsne_axes(ax[0, 0], [e_all_f, e_new_f], show_x=False, show_y=True)
    set_clean_tsne_axes(ax[0, 1], [e_all_f, e_new_f], show_x=False, show_y=False)
    set_clean_tsne_axes(ax[1, 0], [e_all_c, e_new_c], show_x=True,  show_y=True)
    set_clean_tsne_axes(ax[1, 1], [e_all_c, e_new_c], show_x=True,  show_y=False)

    ax[0, 2].axis("off")
    ax[1, 2].axis("off")

    png_p = os.path.join(out_dir, f"{out_stem}.png")
    pdf_p = os.path.join(out_dir, f"{out_stem}.pdf")
    fig.savefig(png_p, dpi=350, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_p, dpi=350, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_stem}:", png_p, pdf_p)


def render_tsne_diff_perp(data, df_fam, df_cls, tit1, tit2, out_stem, out_dir):
    fig, ax = plt.subplots(4, 4, figsize=(25, 24), gridspec_kw={"width_ratios": [1, 0.52, 1, 0.52]}, dpi=300)

    d1 = data.loc[df_fam.index]
    y1 = df_fam.loc[d1.index, "Family"].values
    d2 = data.loc[df_cls.index]
    y2 = df_cls.loc[d2.index, "Class"].values

    pal1 = sns.color_palette("hsv", len(np.unique(y1)))
    pal2 = sns.color_palette("hsv", len(np.unique(y2)))

    for i, pp in enumerate([10, 20, 30, 40]):
        X_t1 = TSNE(n_components=2, perplexity=pp, random_state=42, n_jobs=-1).fit_transform(d1.values)
        X_t2 = TSNE(n_components=2, perplexity=pp, random_state=42, n_jobs=-1).fit_transform(d2.values)
        show_leg = (i == 0)

        sns.scatterplot(x=X_t1[:, 0], y=X_t1[:, 1], hue=y1, palette=pal1,
                        legend="full" if show_leg else False, alpha=0.72, s=26, ax=ax[i, 0])
        sns.scatterplot(x=X_t2[:, 0], y=X_t2[:, 1], hue=y2, palette=pal2,
                        legend="full" if show_leg else False, alpha=0.72, s=26, ax=ax[i, 2])

        if show_leg:
            ax[i, 0].legend(bbox_to_anchor=(1.04, 1.0), loc="upper left", borderaxespad=0.0, fontsize=15.5)
            ax[i, 2].legend(bbox_to_anchor=(1.04, 1.0), loc="upper left", borderaxespad=0.0, fontsize=15.5)

        ax[i, 1].axis("off")
        ax[i, 3].axis("off")
        ax[i, 0].tick_params(axis="both", labelsize=14)
        ax[i, 2].tick_params(axis="both", labelsize=14)
        ax[i, 0].set_title(f"Perplexity = {pp}", fontsize=15)
        ax[i, 2].set_title(f"Perplexity = {pp}", fontsize=15)

    fig.text(0.24, 0.905, tit1, ha="center", fontsize=18, fontweight="bold")
    fig.text(0.67, 0.905, tit2, ha="center", fontsize=18, fontweight="bold")

    png_p = os.path.join(out_dir, f"{out_stem}.png")
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_stem}:", png_p)


if __name__ == "__main__":
    base = "/home/pavan/scratch/q_4_2"
    r30 = f"{base}/results_30del"
    rdb = f"{base}/results_agora_db"
    out_dir = f"{base}/figs_final"
    os.makedirs(out_dir, exist_ok=True)

    # Load 30% deletion summaries
    fgf_u  = pd.read_csv(f"{r30}/summary_fastGapFill_unweighted_30.csv").sort_values("model").reset_index(drop=True)
    lp_u   = pd.read_csv(f"{r30}/summary_minNetLP_unweighted_30.csv").sort_values("model").reset_index(drop=True)
    milp_u = pd.read_csv(f"{r30}/summary_minNetMILP_unweighted_30.csv").sort_values("model").reset_index(drop=True)

    fgf_w  = pd.read_csv(f"{r30}/summary_fastGapFill_weighted_30.csv").sort_values("model").reset_index(drop=True)
    lp_w   = pd.read_csv(f"{r30}/summary_minNetLP_weighted_30.csv").sort_values("model").reset_index(drop=True)
    milp_w = pd.read_csv(f"{r30}/summary_minNetMILP_weighted_30.csv").sort_values("model").reset_index(drop=True)

    # 1. Main Fig. 3a (CLEAN-weighted, N = 6,488) & SI Unweighted (N = 7,302) - skip if already built
    if not os.path.exists(f"{out_dir}/pre_rec_f1_jac_ran_rem.pdf"):
        render_3algo_vertical(fgf_w, lp_w, milp_w, "pre_rec_f1_jac_ran_rem", out_dir, is_main_3a=True)
    if not os.path.exists(f"{out_dir}/fig_30del_unweighted_7302_supply.pdf"):
        render_3algo_vertical(fgf_u, lp_u, milp_u, "fig_30del_unweighted_7302_supply", out_dir, is_main_3a=False)

    # 2. SI 6-way split-violin - skip if already built
    if not os.path.exists(f"{out_dir}/fig_30del_6way_split_6488.pdf"):
        render_6way_split_supply(fgf_u, fgf_w, lp_u, lp_w, milp_u, milp_w, out_dir)

    # 3. SI Confusion counts (TP, FN, FP) & Runtime - skip if already built
    if not os.path.exists(f"{out_dir}/cm_random_rxn_rem.pdf"):
        render_cm_and_runtime(fgf_w, lp_w, milp_w, out_dir)

    # 4. SI Quantitative Jaccard Taxonomic Clustering (q4.2.4) - skip if already built
    if not os.path.exists(f"{out_dir}/fig_q424_taxonomic_clustering.pdf"):
        render_q424_clustering(
            f"{rdb}/q424_taxonomic_clustering_summary.csv",
            f"{rdb}/q424_null_distributions_B100.csv",
            out_dir
        )

    # 5. Main Fig. 3c & SI t-SNE plots from new CLEAN-weighted minNetMILP 7,302 DB
    df_sum = pd.read_csv(f"{rdb}/summary_agora2_db_gapfill_7302.csv")
    model_order = df_sum["model"].tolist()   # alphabetical order matching Build_tsne_matrix_*.m

    df_tax = pd.read_csv(f"{rdb}/agora2_taxonomy_7302.csv").set_index("MicrobeID").loc[model_order]
    top_families = df_tax["Family"].value_counts().nlargest(20).index
    top_classes = df_tax["Class"].value_counts().nlargest(20).index
    df_fam = df_tax[df_tax["Family"].isin(top_families)]
    df_cls = df_tax[df_tax["Class"].isin(top_classes)]

    mat_all_rxns = load_nonzero_df(f"{rdb}/tsne_mat_all_rxns.csv", model_order)
    mat_new_rxns = load_nonzero_df(f"{rdb}/tsne_mat_new_rxns.csv", model_order)
    mat_all_ss   = load_nonzero_df(f"{rdb}/tsne_mat_all_ss.csv",   model_order)
    mat_new_ss   = load_nonzero_df(f"{rdb}/tsne_mat_new_ss.csv",   model_order)

    render_tsne_2x2(mat_all_rxns, mat_new_rxns, df_fam, df_cls, "tsne_agora", out_dir)
    render_tsne_2x2(mat_all_ss,   mat_new_ss,   df_fam, df_cls, "tsne_agora_ss", out_dir)

    render_tsne_diff_perp(
        mat_all_rxns, df_fam, df_cls,
        "tSNE plot with top 20 abundant families (All reactions)",
        "tSNE plot with top 20 abundant classes (All reactions)",
        "tsne_all_rxns_diff_perp", out_dir
    )
    render_tsne_diff_perp(
        mat_new_rxns, df_fam, df_cls,
        "tSNE plot with top 20 abundant families (New reactions)",
        "tSNE plot with top 20 abundant classes (New reactions)",
        "tsne_new_rxns_diff_perp", out_dir
    )
    print("ALL CASE STUDY 1 MAIN & SI FIGURES GENERATED SUCCESSFULLY.")
