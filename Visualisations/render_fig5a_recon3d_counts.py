#!/usr/bin/env python3
"""
render_fig5a_recon3d_counts.py
Runs exclusively on `fir` via SLURM (ZERO local compute on Mac).
Renders Figure 5a (`Figures/recon3d_plus_counts.{pdf,png}`) as a clean 1x3 graphical
comparison panel replacing the former embedded LaTeX table (Option 5B), aligned
column-for-column with Figure 5c (`cancer_pareto_speed_coverage.pdf`) directly below it.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MS_DIR  = "/scratch/pavan/ms_methods_compile"
FIG_DIR = os.path.join(MS_DIR, "Figures")

SPINE = "#1E293B"
INK   = "#0F172A"
GRID  = "#CBD5E1"

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.6,
    "axes.titlesize": 9.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.6,
    "axes.labelweight": "bold",
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.85,
    "axes.edgecolor": SPINE,
    "xtick.color": SPINE,
    "ytick.color": SPINE,
    "text.color": INK,
})

fig, axes = plt.subplots(1, 3, figsize=(6.2, 2.08), dpi=350)

models = ["Recon3D+", "Recon3D\n(cons.)", "Recon3D\n(full)"]
cols   = ["#0D7A78", "#475569", "#94A3B8"]

panels = [
    ("Reactions",   "Count (×10³)", [11.303, 10.600, 13.543], ["11,303", "10,600", "13,543"], 0.0, 16.2),
    ("Genes",       "Count (×10³)", [3.092,  2.248,  3.697],  ["3,092",  "2,248",  "3,697"],  0.0, 4.45),
    ("Metabolites", "Count (×10³)", [6.388,  5.835,  8.399],  ["6,388",  "5,835",  "8,399"],  0.0, 10.1),
]

for ax, (tit, ylab, vals, txts, y_lo, y_hi) in zip(axes, panels):
    bars = ax.bar([0, 1, 2], vals, width=0.62, color=cols, edgecolor=SPINE, lw=0.75, zorder=3)
    # Subtle hatch on Recon3D_full to visually distinguish the inconsistent (2,943 blocked) model
    bars[2].set_hatch("///")
    for xi, (v, txt) in enumerate(zip(vals, txts)):
        ax.text(xi, v + 0.045 * y_hi, txt, ha="center", va="bottom",
                fontsize=7.2, fontweight="bold" if xi == 0 else "semibold",
                color="#0D7A78" if xi == 0 else INK, zorder=5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SPINE)
    ax.spines["bottom"].set_color(SPINE)
    ax.grid(axis="y", linestyle="--", linewidth=0.5, color=GRID, alpha=0.55, zorder=0)
    ax.set_axisbelow(True)
    ax.set_ylim(y_lo, y_hi)
    ax.set_xlim(-0.52, 2.52)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(models, fontsize=6.8, fontweight="bold", rotation=12)
    ax.set_ylabel(ylab, fontsize=8.3)
    ax.set_title(tit, fontsize=9.2, pad=5)

fig.tight_layout(w_pad=0.6)
fig.savefig(f"{FIG_DIR}/recon3d_plus_counts.pdf", bbox_inches="tight")
fig.savefig(f"{FIG_DIR}/recon3d_plus_counts.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("Saved graphical Fig. 5a: recon3d_plus_counts.{pdf,png}")
