#!/usr/bin/env python3
"""
fix_s11_s13_fir.py
Runs exclusively on `fir` via SLURM (ZERO local compute on Mac).
1. Regenerates SI Fig. S11 (`SPECTRA_extracted_model_sizes.{pdf,png}`) using the EXACT
   method color mapping of Main Figure 2:
     - Fastcore / FastCC+Fastcore:   #008080 (Fig. 2 Fastcore teal)
     - Swiftcore-WR / SwiftCC+Swiftcore: #004080 (Fig. 2 Swiftcore deep navy)
     - Swiftcore-R:                  #5b84ad (lighter tint of Fig. 2 Swiftcore navy)
     - SPECTRA_ME2 / SPECTRA_CC+ME:  #80c080 (Fig. 2 SPECTRA sage green)
     - SPECTRA_ME / SPECTRA_CC_ME 0-line: #2e7d32 (dark green matching SPECTRA #80c080)
2. Regenerates SI Fig. S13 (`cm_random_rxn_rem.{pdf,png}`) with the 100 paired lines
   merged directly into the centers of the violins (x = 0.0 -> 1.0 -> 2.0) at zorder=2.5
   (above violin fill zorder=2, below quartile lines zorder=4).
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, gaussian_kde

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

MS_DIR  = "/scratch/pavan/ms_methods_compile"
FIG_DIR = os.path.join(MS_DIR, "Figures")

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#1E293B",
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "text.color": "#0F172A",
})

SPINE = "#1E293B"
INK   = "#0F172A"
GRID  = "#CBD5E1"


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SPINE)
    ax.spines["bottom"].set_color(SPINE)
    ax.spines["left"].set_linewidth(0.9)
    ax.spines["bottom"].set_linewidth(0.9)
    ax.grid(axis="y", linestyle="--", linewidth=0.55, color=GRID, alpha=0.55, zorder=0)
    ax.set_axisbelow(True)


def holm_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, p[idx] * (m - rank))
        running_max = max(running_max, val)
        adj[idx] = running_max
    return adj


def w_1sided(a, b, alt="greater"):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    mask = ~(np.isnan(a) | np.isnan(b))
    ac, bc = a[mask], b[mask]
    diff = ac - bc
    if len(diff[diff != 0]) == 0:
        return 1.0
    return float(wilcoxon(ac, bc, alternative=alt).pvalue)


def add_bracket(ax, x1, x2, y, h, pval, lw=0.95, star_fs=11.5, ns_fs=9.0):
    label = "*" if pval < 0.05 else "n.s."
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y],
            color=SPINE, lw=lw, solid_joinstyle="miter", solid_capstyle="butt", clip_on=False, zorder=6)
    is_star = (label == "*")
    fs = star_fs if is_star else ns_fs
    fw = "bold" if is_star else "semibold"
    dy = h + (0.04 * h if is_star else 0.18 * h)
    ax.text(0.5 * (x1 + x2), y + dy, label, ha="center", va="bottom",
            fontsize=fs, fontweight=fw, color=INK, zorder=7)


# =============================================================================
# 1. SI FIG. S11: SPECTRA_extracted_model_sizes.{pdf,png} (MATCHING FIG. 2 COLORS!)
# =============================================================================
print("=== 1. Rendering SI Fig. S11 with Exact Fig. 2 Colors ===")
TAB2 = "/scratch/pavan/fig2_v2_paper/tables"
me_all = pd.read_csv(f"{TAB2}/fig2a_me_all_runs.csv")
ccme_all = pd.read_csv(f"{TAB2}/fig2b_ccme_all_runs.csv")

me_draws = me_all[me_all["Algorithm"].isin(["Fastcore", "Swiftcore-WR", "Swiftcore-R", "SPECTRA_ME", "SPECTRA_ME2"])].groupby(
    ["n_rxns", "draw", "Algorithm"], as_index=False)["nExtracted"].mean()
piv_me = me_draws.pivot(index=["n_rxns", "draw"], columns="Algorithm", values="nExtracted").reset_index()
for alg in ["Fastcore", "Swiftcore-WR", "Swiftcore-R", "SPECTRA_ME2"]:
    piv_me[f"diff_{alg}"] = piv_me[alg] - piv_me["SPECTRA_ME"]

piv_cc = ccme_all.pivot_table(index=["InconsModelSize", "Draw", "NoOfCoreRxns"], columns="Algo", values="nExtractedFixedFC", aggfunc="mean").reset_index()
for alg in ["FC", "SW", "SPcc_SPc"]:
    piv_cc[f"diff_{alg}"] = piv_cc[alg] - piv_cc["SP"]

# Exact Fig. 2 method palette:
# Fastcore = #008080, Swiftcore-WR = #004080, Swiftcore-R = #5b84ad, SPECTRA = #80c080 (baseline #2e7d32)
C_FIG2_FC   = "#008080"
C_FIG2_SW   = "#004080"
C_FIG2_SWR  = "#5B84AD"
C_FIG2_SP   = "#80C080"
C_FIG2_BASE = "#2E7D32"

fig_ex = plt.figure(figsize=(12.2, 7.4), dpi=300)
gs_ex = fig_ex.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.44, wspace=0.24)
ax_ea = fig_ex.add_subplot(gs_ex[0, :])
ax_eb = fig_ex.add_subplot(gs_ex[1, 0])
ax_ec = fig_ex.add_subplot(gs_ex[1, 1])

sizes_ea = sorted(piv_me["n_rxns"].unique())
x_ea = np.arange(len(sizes_ea))
w_ea = 0.19
ax_ea.axhline(0.0, color=C_FIG2_BASE, ls="--", lw=1.6, zorder=2,
              label=f"SPECTRA_ME baseline (0 excess; mean {piv_me['SPECTRA_ME'].mean():,.1f} rxns)")
for idx, (alg, col_h, s_tag) in enumerate([
    ("Fastcore",     C_FIG2_FC,  "*"),
    ("Swiftcore-WR", C_FIG2_SW,  "*"),
    ("Swiftcore-R",  C_FIG2_SWR, "n.s."),
    ("SPECTRA_ME2",  C_FIG2_SP,  "*"),
]):
    m_v = [piv_me.loc[piv_me["n_rxns"] == s, f"diff_{alg}"].mean() for s in sizes_ea]
    s_v = [piv_me.loc[piv_me["n_rxns"] == s, f"diff_{alg}"].std(ddof=1) for s in sizes_ea]
    ov_m = piv_me[f"diff_{alg}"].mean()
    ax_ea.bar(x_ea + (idx - 1.5) * w_ea, m_v, width=w_ea, yerr=s_v, capsize=2.2,
              color=col_h, edgecolor=SPINE, lw=0.55, error_kw=dict(lw=0.8, ecolor="#334155"),
              label=f"{alg} (mean {ov_m:+.1f} rxns, {s_tag})", zorder=3)
style_ax(ax_ea)
ax_ea.set_xticks(x_ea)
ax_ea.set_xticklabels([f"{int(s):,}" for s in sizes_ea])
ax_ea.set_xlabel("Core reaction set size |C| (flux-consistent Recon3D, 10,600 reactions)")
ax_ea.set_ylabel("Excess reactions over SPECTRA_ME\n(Δ|N| = |N_method| − |N_SPECTRA_ME|)")
ax_ea.set_title("a   Consistent Recon3D extraction: extra non-core reactions retained relative to SPECTRA_ME", loc="left", pad=8)
ax_ea.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.2)

by_u_draw = piv_cc.groupby(["InconsModelSize", "Draw"], as_index=False)[["diff_FC", "diff_SW", "diff_SPcc_SPc"]].mean()
by_c_draw = piv_cc.groupby(["NoOfCoreRxns", "Draw"], as_index=False)[["diff_FC", "diff_SW", "diff_SPcc_SPc"]].mean()
pal_bc = [
    ("diff_FC",       C_FIG2_FC, f"FastCC+Fastcore (mean {piv_cc['diff_FC'].mean():+.1f} rxns, *)"),
    ("diff_SW",       C_FIG2_SW, f"SwiftCC+Swiftcore (mean {piv_cc['diff_SW'].mean():+.1f} rxns, *)"),
    ("diff_SPcc_SPc", C_FIG2_SP, f"SPECTRA_CC+SPECTRA_ME (mean {piv_cc['diff_SPcc_SPc'].mean():+.1f} rxns, n.s.)"),
]
for ax_sub, df_g, g_col, xlab, tit in [
    (ax_eb, by_u_draw, "InconsModelSize", "Inconsistent universal subnetwork size |U|", "b   Inconsistent subnetworks (by universal size |U|)"),
    (ax_ec, by_c_draw, "NoOfCoreRxns",    "Requested core set size |C|",                "c   Inconsistent subnetworks (by requested core size |C|)"),
]:
    g_vals = sorted(df_g[g_col].unique())
    xg = np.arange(len(g_vals))
    ax_sub.axhline(0.0, color=C_FIG2_BASE, ls="--", lw=1.6, zorder=2,
                   label=f"SPECTRA_CC_ME baseline (mean {piv_cc['SP'].mean():,.1f} rxns)")
    for idx, (ck, ch, lb) in enumerate(pal_bc):
        mv = [df_g.loc[df_g[g_col] == u, ck].mean() for u in g_vals]
        sv = [df_g.loc[df_g[g_col] == u, ck].std(ddof=1) for u in g_vals]
        ax_sub.bar(xg + (idx - 1) * 0.26, mv, width=0.26, yerr=sv, capsize=2.0,
                   color=ch, edgecolor=SPINE, lw=0.5, error_kw=dict(lw=0.8, ecolor="#334155"), label=lb, zorder=3)
    style_ax(ax_sub)
    ax_sub.set_xticks(xg)
    ax_sub.set_xticklabels([f"{int(u):,}" for u in g_vals], rotation=35, ha="right")
    ax_sub.set_xlabel(xlab)
    ax_sub.set_ylabel("Excess reactions over SPECTRA_CC_ME (Δ|N|)")
    ax_sub.set_title(tit, loc="left", pad=8)
ax_eb.set_ylim(-118, 136)
ax_ec.set_ylim(-46, 60)
ax_eb.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.6)
fig_ex.savefig(f"{FIG_DIR}/SPECTRA_extracted_model_sizes.pdf", bbox_inches="tight")
fig_ex.savefig(f"{FIG_DIR}/SPECTRA_extracted_model_sizes.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig_ex)


# =============================================================================
# 2. SI FIG. S13: cm_random_rxn_rem.{pdf,png} (LINES MERGED WITH VIOLIN CENTERS!)
# =============================================================================
print("=== 2. Rendering SI Fig. S13 with Lines Merged to Centers of Violins ===")
R30 = "/scratch/pavan/q_4_2/results_30del"
fgf_w = pd.read_csv(f"{R30}/summary_fastGapFill_weighted_30.csv").sort_values("model").reset_index(drop=True)
lp_w  = pd.read_csv(f"{R30}/summary_minNetLP_weighted_30.csv").sort_values("model").reset_index(drop=True)
mi_w  = pd.read_csv(f"{R30}/summary_minNetMILP_weighted_30.csv").sort_values("model").reset_index(drop=True)

valid_mask = (~fgf_w["tp"].isna()) & (~lp_w["tp"].isna()) & (~mi_w["tp"].isna())
rng = np.random.default_rng(42)
idx100 = np.sort(rng.choice(np.where(valid_mask.values)[0], size=100, replace=False))

C_FGF  = "#D97736"
C_LP   = "#0D7A78"
C_MILP = "#0B3C68"


def draw_violin_center_ready(ax, vals, xc, color, is_dark, width=0.52, clip_min=0.0, clip_max=None):
    vals_c = vals[~np.isnan(vals)]
    vals_kde = vals_c if clip_max is None else vals_c[vals_c <= clip_max]
    kde = gaussian_kde(vals_kde, bw_method="scott")
    bw = kde.factor * np.std(vals_kde, ddof=1)
    y_lo = max(clip_min, vals_kde.min() - 1.0 * bw) if clip_min is not None else vals_kde.min() - 1.0 * bw
    y_hi = min(clip_max, vals_kde.max() + 1.0 * bw) if clip_max is not None else vals_kde.max() + 1.0 * bw
    yg = np.linspace(y_lo, y_hi, 260)
    dens = kde(yg)
    dmax = dens.max()
    hw = 0.5 * width * (dens / dmax)
    # Violin fill at zorder=2, center-connected paired lines at zorder=3, median/IQR lines on top at zorder=4!
    ax.fill_betweenx(yg, xc - hw, xc + hw, facecolor=color, edgecolor=SPINE, lw=0.95, alpha=0.86, zorder=2)
    q_col = "white" if is_dark else INK
    for q, lw_q, ls_q in [(25, 1.05, "--"), (50, 1.65, "-"), (75, 1.05, "--")]:
        qv = np.percentile(vals_c, q)
        if y_lo <= qv <= y_hi:
            q_hw = 0.5 * width * float(kde([qv])[0]) / dmax
            ax.plot([xc - q_hw, xc + q_hw], [qv, qv], color=q_col, lw=lw_q, ls=ls_q, zorder=4)
    return float(y_hi)


fig_cm, axes_cm = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=350)
axes_cm = axes_cm.ravel()
specs_cm = [
    ("tp",          "True Positives (TP)",   None,  False, "greater"),
    ("fn",          "False Negatives (FN)",  None,  False, "less"),
    ("fp",          "False Positives (FP)",  420.0, False, "less"),
    ("runtime_sec", "Runtime per model (s)", None,  True,  "less"),
]

for ax, (col, ylabel, clip_hi, is_log, alt_dir) in zip(axes_cm, specs_cm):
    v0 = fgf_w[col].to_numpy(float)
    v1 = lp_w[col].to_numpy(float)
    v2 = mi_w[col].to_numpy(float)
    p_holm_cm = holm_adjust([w_1sided(v1, v0, alt_dir), w_1sided(v2, v1, alt_dir), w_1sided(v2, v0, alt_dir)])

    if not is_log:
        t0 = draw_violin_center_ready(ax, v0, 0.0, C_FGF,  False, width=0.52, clip_min=0.0, clip_max=clip_hi)
        t1 = draw_violin_center_ready(ax, v1, 1.0, C_LP,   True,  width=0.52, clip_min=0.0, clip_max=clip_hi)
        t2 = draw_violin_center_ready(ax, v2, 2.0, C_MILP, True,  width=0.52, clip_min=0.0, clip_max=clip_hi)
        # Center-to-center (0.0 -> 1.0 and 1.0 -> 2.0) merged directly with the centers of the violins!
        for xa, xb, va, vb in [(0.0, 1.0, v0[idx100], v1[idx100]), (1.0, 2.0, v1[idx100], v2[idx100])]:
            if clip_hi is not None:
                mk = (va <= clip_hi) & (vb <= clip_hi)
                va, vb = va[mk], vb[mk]
            segs = np.column_stack([np.full(len(va), xa), va, np.full(len(vb), xb), vb]).reshape(-1, 2, 2)
            ax.add_collection(LineCollection(segs, colors="#1E293B", linewidths=0.55, alpha=0.22, zorder=3))
        ymax_d = max(t0, t1, t2)
        yb1 = ymax_d * 1.08
        hb  = ymax_d * 0.042
        yb2 = yb1 + ymax_d * 0.145
        add_bracket(ax, 0.02, 0.96, yb1, hb, p_holm_cm[0])
        add_bracket(ax, 1.04, 1.98, yb1, hb, p_holm_cm[1])
        add_bracket(ax, 0.02, 1.98, yb2, hb, p_holm_cm[2])
        ax.set_ylim(0.0, yb2 + ymax_d * 0.15)
    else:
        lv0, lv1, lv2 = np.log10(np.maximum(v0, 1e-2)), np.log10(np.maximum(v1, 1e-2)), np.log10(np.maximum(v2, 1e-2))
        draw_violin_center_ready(ax, lv0, 0.0, C_FGF,  False, width=0.52, clip_min=-0.5, clip_max=3.0)
        draw_violin_center_ready(ax, lv1, 1.0, C_LP,   True,  width=0.52, clip_min=-0.5, clip_max=3.0)
        draw_violin_center_ready(ax, lv2, 2.0, C_MILP, True,  width=0.52, clip_min=-0.5, clip_max=3.0)
        for xa, xb, va, vb in [(0.0, 1.0, lv0[idx100], lv1[idx100]), (1.0, 2.0, lv1[idx100], lv2[idx100])]:
            segs = np.column_stack([np.full(len(va), xa), va, np.full(len(vb), xb), vb]).reshape(-1, 2, 2)
            ax.add_collection(LineCollection(segs, colors="#1E293B", linewidths=0.55, alpha=0.22, zorder=3))
        add_bracket(ax, 0.02, 0.96, 3.12, 0.12, p_holm_cm[0])
        add_bracket(ax, 1.04, 1.98, 3.12, 0.12, p_holm_cm[1])
        add_bracket(ax, 0.02, 1.98, 3.55, 0.12, p_holm_cm[2])
        ax.set_ylim(-0.2, 4.05)
        ax.set_yticks([0, 1, 2, 3])
        ax.set_yticklabels(["$10^0$", "$10^1$", "$10^2$", "$10^3$"])

    style_ax(ax)
    ax.set_xlim(-0.52, 2.52)
    ax.set_xticks([0.0, 1.0, 2.0])
    ax.set_xticklabels(["fastGapFill", "minNetLP", "minNetMILP"], fontweight="bold")
    ax.set_xlabel("Algorithm")
    ax.set_ylabel(ylabel)

fig_cm.tight_layout(pad=1.6)
fig_cm.savefig(f"{FIG_DIR}/cm_random_rxn_rem.pdf", bbox_inches="tight")
fig_cm.savefig(f"{FIG_DIR}/cm_random_rxn_rem.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig_cm)
print("Saved updated S11 and S13!")
