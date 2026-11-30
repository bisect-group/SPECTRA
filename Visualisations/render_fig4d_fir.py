#!/usr/bin/env python3
"""Render publication-quality Fig. 4d (hcom_gapfill_performance.{pdf,png}) on fir
from exact v2 q4_3 93-species AGORA2 30%-deletion results (job1_agora_per_species.csv).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import gaussian_kde, wilcoxon

CSV_PATH = "/scratch/pavan/ms_methods_compile/job1_agora_per_species.csv"
OUT_DIR = "/scratch/pavan/ms_methods_compile/Figures"

df = pd.read_csv(CSV_PATH)
s_lp = df[df["Condition"] == "Single_SAAC_FullCore_LP"].sort_values("Strain").reset_index(drop=True)
c_lp = df[df["Condition"] == "Community_SAAC_FullCore_LP"].sort_values("Strain").reset_index(drop=True)
s_mi = df[df["Condition"] == "Single_SAAC_FullCore_MILP"].sort_values("Strain").reset_index(drop=True)
c_mi = df[df["Condition"] == "Community_SAAC_FullCore_MILP"].sort_values("Strain").reset_index(drop=True)

assert list(s_lp["Strain"]) == list(c_lp["Strain"]) == list(s_mi["Strain"]) == list(c_mi["Strain"])

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.95,
})

fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.55), dpi=300)
fig.subplots_adjust(wspace=0.25, bottom=0.24, top=0.86)

col_single = "#0b4f8a"
col_comm = "#7fc97f"
edge_col = "#1e293b"

def draw_split_violin(ax, x0, v_left, v_right, width=0.34):
    for side, vals, fc in [(-1, v_left, col_single), (+1, v_right, col_comm)]:
        lo, hi = np.min(vals), np.max(vals)
        pad = 0.04 * (hi - lo)
        ys = np.linspace(max(0.0, lo - pad), min(1.0, hi + pad), 200)
        kde = gaussian_kde(vals, bw_method=0.32)
        dens = kde(ys)
        dens = dens / np.max(dens) * width
        offset = side * 0.035
        xs_outer = x0 + offset + side * dens
        xs_inner = np.full_like(ys, x0 + offset)
        if side < 0:
            ax.fill_betweenx(ys, xs_outer, xs_inner, facecolor=fc, edgecolor=edge_col, linewidth=0.85, alpha=0.92, zorder=3)
        else:
            ax.fill_betweenx(ys, xs_inner, xs_outer, facecolor=fc, edgecolor=edge_col, linewidth=0.85, alpha=0.92, zorder=3)
        for q, lw, ls in [(25, 0.85, "--"), (50, 1.35, "-"), (75, 0.85, "--")]:
            qv = np.percentile(vals, q)
            qd = float(kde([qv])[0]) / np.max(kde(ys)) * width
            x_a, x_b = (x0 + offset - qd, x0 + offset) if side < 0 else (x0 + offset, x0 + offset + qd)
            ax.plot([x_a, x_b], [qv, qv], color="#0f172a", lw=lw, ls=ls, zorder=4)

    # Subtle paired slope lines in the narrow central gap
    for vl, vr in zip(v_left, v_right):
        ax.plot([x0 - 0.033, x0 + 0.033], [vl, vr], color="#475569", lw=0.45, alpha=0.30, zorder=2)

    # Bracket on top (dynamic right-tailed Wilcoxon signed-rank test: Community > Single)
    _, p_val = wilcoxon(v_right, v_left, alternative="greater")
    sig_lbl = "*" if p_val < 0.05 else "n.s."
    print(f"x0={x0}: med_single={np.median(v_left):.4f}, med_comm={np.median(v_right):.4f}, right-tailed p={p_val:.3e} ({sig_lbl})")
    top_y = max(np.max(v_left), np.max(v_right)) + 0.045
    h_t = 0.018
    ax.plot([x0 - 0.20, x0 - 0.20, x0 + 0.20, x0 + 0.20], [top_y - h_t, top_y, top_y, top_y - h_t], color=edge_col, lw=0.95)
    ax.text(x0, top_y + 0.004, sig_lbl, ha="center", va="bottom", fontsize=12 if sig_lbl == "*" else 9.5, fontweight="bold", color="#0f172a")

metrics = [
    ("F1", "F1-score", (0.10, 0.72), [0.2, 0.4, 0.6]),
    ("Precision", "Precision", (0.08, 0.72), [0.2, 0.4, 0.6]),
    ("Recall", "Recall", (0.15, 0.72), [0.2, 0.4, 0.6]),
]

for ax, (col, title, ylim, yticks) in zip(axes, metrics):
    draw_split_violin(ax, 1.0, s_lp[col].values, c_lp[col].values)
    draw_split_violin(ax, 2.0, s_mi[col].values, c_mi[col].values)
    ax.set_title(title, fontsize=12.0, fontweight="bold", pad=8)
    ax.set_xticks([1.0, 2.0])
    ax.set_xticklabels(["minNetLP", "minNetMILP"], fontsize=10.5, fontweight="semibold")
    ax.set_xlim(0.45, 2.55)
    ax.set_ylim(ylim)
    ax.set_yticks(yticks)
    ax.tick_params(axis="y", labelsize=9.8, width=0.9)
    ax.tick_params(axis="x", length=3.2, width=0.9)
    ax.grid(axis="y", linestyle=":", linewidth=0.65, alpha=0.45, zorder=0)

fig.text(0.5, 0.095, "Network Inference Method", ha="center", va="center", fontsize=11.0, fontweight="bold")
handles = [
    Patch(facecolor=col_single, edgecolor=edge_col, label="Single"),
    Patch(facecolor=col_comm, edgecolor=edge_col, label="Community"),
]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=10.5, bbox_to_anchor=(0.5, -0.01))

fig.savefig(os.path.join(OUT_DIR, "hcom_gapfill_performance.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(OUT_DIR, "hcom_gapfill_performance.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("Saved updated hcom_gapfill_performance.{pdf,png}")
