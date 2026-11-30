#!/usr/bin/env python3
"""
calibrate_fig5b_height_fir.py
Runs exclusively on `fir` via SLURM (ZERO local compute on Mac).
Automatically calibrates `Top_20_recon3d_pathways.{pdf,png}` (`Fig. 5b`) height using
TeX's exact `\ht\figFiveLeft + \dp\figFiveLeft` vs `\ht\figFiveRight + \dp\figFiveRight`
registers so that `Fig. 5b` matches the combined height of `Fig. 5a` + `Fig. 5c`
to sub-point (< 0.25 pt) precision!
"""
import os
import re
import subprocess
import numpy as np
import pandas as pd
import scipy.io as sio

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MS_DIR  = "/scratch/pavan/ms_methods_compile"
FIG_DIR = os.path.join(MS_DIR, "Figures")

SPINE = "#1E293B"
INK   = "#0F172A"
GRID  = "#CBD5E1"
C_SP  = "#0D7A78"

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.0,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.85,
    "axes.edgecolor": SPINE,
    "xtick.color": SPINE,
    "ytick.color": SPINE,
    "text.color": INK,
})

mat_plus = sio.loadmat("/scratch/pavan/spectra/Recon3D+/UpdatedRecon3D.mat", simplify_cells=True)["model"]
mat_cons_raw = sio.loadmat("/scratch/pavan/Recon3DModel_301.mat", simplify_cells=True)
mat_cons = mat_cons_raw[[k for k in mat_cons_raw.keys() if not k.startswith("__")][0]]

rxns_plus = list(mat_plus["rxns"])
rxns_cons = set(mat_cons["rxns"])
sub_plus  = mat_plus["subSystems"]
new_ss = []
for r, ss in zip(rxns_plus, sub_plus):
    if r not in rxns_cons:
        s_val = str(ss[0]) if isinstance(ss, (list, np.ndarray)) and len(ss) > 0 else str(ss)
        new_ss.append(s_val.strip())
vc = pd.Series(new_ss).value_counts().head(20).iloc[::-1]
short_names = [
    s.replace("Transport, endoplasmic reticular", "Transport, ER")
     .replace("Transport endoplasmic reticular", "Transport, ER")
     .replace("Exchange/demand reaction", "Exchange / demand")
     .replace("Phosphatidylinositol phosphate metabolism", "Phosphatidylinositol phosphate")
    for s in vc.index
]


def render_5b(fig_h):
    fig5b, ax5b = plt.subplots(figsize=(5.6, fig_h), dpi=350)
    y5b = np.arange(len(vc))
    ax5b.barh(y5b, vc.values, height=0.72, color=C_SP, edgecolor=SPINE, lw=0.45, zorder=3)
    for yi, val in zip(y5b, vc.values):
        ax5b.text(val + 1.8, yi, f"{int(val)}", va="center", ha="left", fontsize=7.6, fontweight="semibold", color=INK)
    ax5b.spines["top"].set_visible(False)
    ax5b.spines["right"].set_visible(False)
    ax5b.spines["left"].set_color(SPINE)
    ax5b.spines["bottom"].set_color(SPINE)
    ax5b.grid(axis="x", linestyle="--", linewidth=0.55, color=GRID, alpha=0.55, zorder=0)
    ax5b.set_axisbelow(True)
    ax5b.set_yticks(y5b)
    ax5b.set_yticklabels(short_names, fontsize=8.0)
    ax5b.set_xlim(0, max(vc.values) * 1.14)
    ax5b.set_xlabel("Newly curated reactions in Recon3D+")
    ax5b.set_title("Top 20 curated subsystems in Recon3D+", pad=6)
    fig5b.tight_layout()
    fig5b.savefig(f"{FIG_DIR}/Top_20_recon3d_pathways.pdf", bbox_inches="tight")
    fig5b.savefig(f"{FIG_DIR}/Top_20_recon3d_pathways.png", dpi=350, bbox_inches="tight", facecolor="white")
    plt.close(fig5b)


def measure_tex_boxes():
    subprocess.run(
        ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "main.tex"],
        cwd=MS_DIR, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True
    )
    with open(os.path.join(MS_DIR, "main.log"), "r", encoding="utf-8", errors="ignore") as f:
        log_txt = f.read()
    m = re.search(r"FIG5_BOX_HEIGHTS:\s*LEFT=([0-9.]+)pt,\s*RIGHT=([0-9.]+)pt", log_txt)
    if not m:
        raise RuntimeError("Could not find FIG5_BOX_HEIGHTS in main.log")
    return float(m.group(1)), float(m.group(2))


h_curr = 4.95
render_5b(h_curr)
L1, R1 = measure_tex_boxes()
print(f"Iter 1 (h={h_curr:.4f}): LEFT={L1:.2f}pt, RIGHT={R1:.2f}pt, diff={L1 - R1:+.2f}pt")

# Estimate second point via proportional scaling above ~19pt caption box
h_next = h_curr * ((L1 - 19.0) / (R1 - 19.0))
render_5b(h_next)
L2, R2 = measure_tex_boxes()
print(f"Iter 2 (h={h_next:.4f}): LEFT={L2:.2f}pt, RIGHT={R2:.2f}pt, diff={L2 - R2:+.2f}pt")

for it in range(3, 6):
    if abs(L2 - R2) <= 0.25:
        break
    slope = (R2 - R1) / (h_next - h_curr)
    h_new = h_next + (L2 - R2) / slope
    h_curr, R1 = h_next, R2
    h_next = h_new
    render_5b(h_next)
    L2, R2 = measure_tex_boxes()
    print(f"Iter {it} (h={h_next:.4f}): LEFT={L2:.2f}pt, RIGHT={R2:.2f}pt, diff={L2 - R2:+.2f}pt")

print(f"FINAL CALIBRATED FIG 5B HEIGHT: h={h_next:.4f}, LEFT={L2:.2f}pt, RIGHT={R2:.2f}pt (|diff|={abs(L2-R2):.3f}pt)")
