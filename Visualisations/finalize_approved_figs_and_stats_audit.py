#!/usr/bin/env python3
"""
finalize_approved_figs_and_stats_audit.py
Runs exclusively on `fir` via SLURM (ZERO local compute on Mac).
1. Renders all user-approved Main Figures (3a-D, 4-A, 5-A; keeping Fig. 2 untouched)
   and harmonizes matching Supplementary figures with STRICT dynamic non-touching
   statistical brackets.
2. Computes a complete, dataset-verified Statistical Audit across every hypothesis test
   in main.tex and Supplementary.tex:
     - Paired (Wilcoxon signed-rank) vs. Unpaired (Mann-Whitney U)
     - One-sided vs. Two-sided alternative hypotheses
     - Uncorrected (raw p) vs. Holm-Bonferroni (FWER) vs. Benjamini-Hochberg (FDR)
"""
import os
import shutil
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.stats import wilcoxon, mannwhitneyu, gaussian_kde

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch

MS_DIR  = "/scratch/pavan/ms_methods_compile"
FIG_DIR = os.path.join(MS_DIR, "Figures")
AUDIT_OUT = os.path.join(MS_DIR, "full_manuscript_stats_audit.csv")
os.makedirs(FIG_DIR, exist_ok=True)

# =============================================================================
# UNIFIED PUBLICATION TEMPLATE & PALETTE
# =============================================================================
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
    "legend.fontsize": 8.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#1E293B",
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "text.color": "#0F172A",
})

PAL = {
    "SPECTRA":       "#0D7A78",
    "SPECTRA_LP":    "#0D7A78",
    "SPECTRA_LP_LT": "#99D8D6",
    "SPECTRA_MILP":  "#0B3C68",
    "SPECTRA_MI_LT": "#93B0CE",
    "Swiftcore":     "#4E79A7",
    "Fastcore":      "#D97736",
    "fastGapFill":   "#D97736",
    "FGF_LT":        "#F3C6AB",
    "FASTERCC":      "#8E6C8A",
    "Single":        "#64748B",
    "Single_LT":     "#CBD5E1",
    "Community":     "#0D7A78",
    "COMMIT_Safe":   "#D97706",
    "COMMIT_Act":    "#C83E5B",
    "INK":           "#0F172A",
    "SPINE":         "#1E293B",
    "GRID":          "#CBD5E1",
}


def style_ax(ax, grid_axis="y"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(PAL["SPINE"])
    ax.spines["bottom"].set_color(PAL["SPINE"])
    ax.spines["left"].set_linewidth(0.9)
    ax.spines["bottom"].set_linewidth(0.9)
    if grid_axis:
        ax.grid(axis=grid_axis, linestyle="--", linewidth=0.55, color=PAL["GRID"], alpha=0.55, zorder=0)
    ax.set_axisbelow(True)


def add_bracket(ax, x1, x2, y, h, label="*", lw=0.9, star_fs=10.5, ns_fs=8.0):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y],
            color=PAL["SPINE"], lw=lw, solid_joinstyle="miter", solid_capstyle="butt", clip_on=False, zorder=6)
    is_star = (label == "*")
    fs = star_fs if is_star else ns_fs
    fw = "bold" if is_star else "semibold"
    dy = h + (0.04 * h if is_star else 0.18 * h)
    ax.text(0.5 * (x1 + x2), y + dy, label, ha="center", va="bottom",
            fontsize=fs, fontweight=fw, color=PAL["INK"], zorder=7)


def holm_adjust(pvals):
    """Holm-Bonferroni step-down FWER adjustment."""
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


def bh_adjust(pvals):
    """Benjamini-Hochberg step-up FDR adjustment."""
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m, dtype=float)
    running_min = 1.0
    for rev_i in range(m - 1, -1, -1):
        idx = order[rev_i]
        val = min(1.0, p[idx] * m / (rev_i + 1))
        running_min = min(running_min, val)
        adj[idx] = running_min
    return adj


def fmt_p(p):
    if np.isnan(p):
        return "NaN"
    if p == 0.0 or p < 1e-300:
        return "<1e-300"
    return f"{p:.3e}"


def paired_and_unpaired(a, b, direction="greater"):
    """Compute Paired Wilcoxon and Unpaired MWU (1-sided and 2-sided) for H1: a > b or a < b."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    mask = ~(np.isnan(a) | np.isnan(b))
    ac, bc = a[mask], b[mask]
    diff = ac - bc
    nz = diff[diff != 0]
    if len(nz) == 0:
        w1, w2 = 1.0, 1.0
    else:
        w1 = float(wilcoxon(ac, bc, alternative=direction).pvalue)
        w2 = float(wilcoxon(ac, bc, alternative="two-sided").pvalue)
    au = a[~np.isnan(a)]
    bu = b[~np.isnan(b)]
    m1 = float(mannwhitneyu(au, bu, alternative=direction).pvalue)
    m2 = float(mannwhitneyu(au, bu, alternative="two-sided").pvalue)
    return w1, w2, m1, m2, len(ac)


# =============================================================================
# 1. FINALIZE MAIN FIG. 3a (Candidate 3a-D Raincloud with Strict Non-Touching Brackets)
# =============================================================================
print("=== 1. Rendering Main Fig. 3a (3a-D Raincloud, Non-Touching Brackets) ===")
R30 = "/scratch/pavan/q_4_2/results_30del"
fgf_w = pd.read_csv(f"{R30}/summary_fastGapFill_weighted_30.csv").sort_values("model").reset_index(drop=True)
lp_w  = pd.read_csv(f"{R30}/summary_minNetLP_weighted_30.csv").sort_values("model").reset_index(drop=True)
mi_w  = pd.read_csv(f"{R30}/summary_minNetMILP_weighted_30.csv").sort_values("model").reset_index(drop=True)

fgf_u = pd.read_csv(f"{R30}/summary_fastGapFill_unweighted_30.csv").sort_values("model").reset_index(drop=True)
lp_u  = pd.read_csv(f"{R30}/summary_minNetLP_unweighted_30.csv").sort_values("model").reset_index(drop=True)
mi_u  = pd.read_csv(f"{R30}/summary_minNetMILP_unweighted_30.csv").sort_values("model").reset_index(drop=True)

fig3a, axes3a = plt.subplots(4, 1, figsize=(3.65, 7.95), sharex=True, dpi=350)
fig3a.subplots_adjust(hspace=0.25, left=0.22, right=0.96, top=0.97, bottom=0.08)

cols_3 = [PAL["fastGapFill"], PAL["SPECTRA_LP"], PAL["SPECTRA_MILP"]]
metrics_3a = [
    ("jaccard",   "Jaccard index", [0.3, 0.5, 0.7], ["*", "*", "*"]),
    ("f1",        "F1-score",      [0.4, 0.6, 0.8], ["*", "*", "*"]),
    ("precision", "Precision",     [0.4, 0.6, 0.8], ["*", "*", "*"]),
    ("recall",    "Recall",        [0.4, 0.6, 0.8], ["*", "*", "n.s."]),
]

for ax, (col, ylab, yticks, sigs) in zip(axes3a, metrics_3a):
    peak_y = -np.inf
    low_y  = np.inf
    for xi, (df_m, c_hex) in enumerate(zip([fgf_w, lp_w, mi_w], cols_3), start=1):
        v = df_m[col].dropna().values
        v_kde = v[(v >= np.percentile(v, 0.4)) & (v <= np.percentile(v, 99.6))]
        kde = gaussian_kde(v_kde, bw_method=0.28)
        yg = np.linspace(v_kde.min(), v_kde.max(), 200)
        dens = kde(yg)
        dens = dens / dens.max() * 0.38
        ax.fill_betweenx(yg, xi + 0.04, xi + 0.04 + dens, facecolor=c_hex, edgecolor=PAL["SPINE"], lw=0.85, alpha=0.88, zorder=3)
        q05, q25, q50, q75, q95 = np.percentile(v, [5, 25, 50, 75, 95])
        bx0 = xi - 0.09
        ax.plot([bx0, bx0], [q05, q95], color=PAL["INK"], lw=1.0, zorder=4)
        ax.plot([bx0, bx0], [q25, q75], color=PAL["INK"], lw=5.4, solid_capstyle="butt", zorder=4)
        ax.plot([bx0, bx0], [q25, q75], color=c_hex, lw=4.2, solid_capstyle="butt", zorder=5)
        ax.scatter([bx0], [q50], color="white", edgecolor=PAL["INK"], s=20, lw=0.9, zorder=6)
        peak_y = max(peak_y, float(yg.max()), float(q95))
        low_y  = min(low_y,  float(yg.min()), float(q05))

    # Strict dynamic non-touching bracket placement well above highest data point!
    raw_span = max(0.28, peak_y - low_y)
    b1_y = peak_y + 0.115 * raw_span
    h_b  = 0.042 * raw_span
    b2_y = b1_y + 0.185 * raw_span
    add_bracket(ax, 1.00, 1.95, b1_y, h_b, sigs[0], star_fs=10.0, ns_fs=7.8)
    add_bracket(ax, 2.05, 3.00, b1_y, h_b, sigs[1], star_fs=10.0, ns_fs=7.8)
    add_bracket(ax, 1.00, 3.00, b2_y, h_b, sigs[2], star_fs=10.0, ns_fs=7.8)

    style_ax(ax)
    ax.set_ylim(max(0.0, low_y - 0.06 * raw_span), b2_y + 0.175 * raw_span)
    ax.set_yticks(yticks)
    ax.set_ylabel(ylab)
    ax.set_xlim(0.55, 3.60)

axes3a[-1].set_xticks([1, 2, 3])
axes3a[-1].set_xticklabels(["fastGapFill", "minNetLP", "minNetMILP"], fontweight="bold", rotation=12)
axes3a[-1].set_xlabel("Algorithm")
fig3a.savefig(f"{FIG_DIR}/pre_rec_f1_jac_ran_rem.pdf", bbox_inches="tight")
fig3a.savefig(f"{FIG_DIR}/pre_rec_f1_jac_ran_rem.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig3a)


# =============================================================================
# 2. FINALIZE MAIN FIG. 4 (Layout 4-A: 4a Bars, 4b COMMIT, 4d Non-Touching Split Violins)
# =============================================================================
print("=== 2. Rendering Main Fig. 4 Panels (Layout 4-A) ===")
Q43_ROOT = "/scratch/pavan/q_4_3/results_v2"
scal_df = pd.read_csv(f"{Q43_ROOT}/pkg1_hcom_scaling/scaling_summary_by_k.csv")
ag93_df = pd.read_csv(f"{MS_DIR}/job1_agora_per_species.csv")

# 4a: Paired Horizontal Bar Summary
fig4a, ax4a = plt.subplots(figsize=(3.8, 3.1), dpi=350)
y_pos = np.array([1.0, 0.0])
h_bar = 0.30
ax4a.barh(y_pos + h_bar/2, [649, 640], height=h_bar, color=PAL["Single"], edgecolor=PAL["SPINE"], lw=0.8, label="Single-model")
ax4a.barh(y_pos - h_bar/2, [284, 284], height=h_bar, color=PAL["Community"], edgecolor=PAL["SPINE"], lw=0.8, label="Community")
for yi, s_v, c_v, pct in zip(y_pos, [649, 640], [284, 284], ["−56.2% (*)", "−55.6% (*)"]):
    ax4a.text(s_v + 14, yi + h_bar/2, f"{s_v}", va="center", ha="left", fontsize=8.8, fontweight="bold", color=PAL["Single"])
    ax4a.text(c_v + 14, yi - h_bar/2, f"{c_v}  ({pct})", va="center", ha="left", fontsize=8.8, fontweight="bold", color=PAL["Community"])
style_ax(ax4a, grid_axis="x")
ax4a.set_yticks(y_pos)
ax4a.set_yticklabels(["minNetLP", "minNetMILP"], fontweight="bold")
ax4a.set_xlim(0, 825)
ax4a.set_xlabel("Total added non-EX reactions\n(104 CarveMe hCom species)")
ax4a.legend(loc="upper center", bbox_to_anchor=(0.48, 1.18), ncol=2, frameon=False, fontsize=8.6)
fig4a.savefig(f"{FIG_DIR}/hcom_carveme_rxns_added.pdf", bbox_inches="tight")
fig4a.savefig(f"{FIG_DIR}/hcom_carveme_rxns_added.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig4a)

# 4b: Multi-Scale COMMIT Scaling (No inner "a"/"b" labels!)
fig4b, axes4b = plt.subplots(1, 2, figsize=(8.6, 3.15), dpi=350)
series_4b = [
    ("SPECTRA_Comm_minNetLP",   0,   "SPECTRA Comm (minNetLP)",    PAL["SPECTRA_LP"],   "-",  "o"),
    ("SPECTRA_Comm_minNetMILP", 0,   "SPECTRA Comm (minNetMILP)",  PAL["SPECTRA_MILP"], "-",  "s"),
    ("COMMIT_Safeguarded",      100, "COMMIT Safeguarded (P=100)", PAL["COMMIT_Safe"],  "-.", "D"),
    ("COMMIT_Actual",           100, "COMMIT Unmodified (P=100)",  PAL["COMMIT_Act"],   "--", "^"),
]
k104_v = {}
for m_key, pv, lbl, col, ls, mk in series_4b:
    sub = scal_df[(scal_df["Method"] == m_key) & (scal_df["Permutations_P"] == pv)].sort_values("k")
    ks = sub["k"].values
    per_sp = sub["AddedNonEX_med"].values / ks
    if 104 in ks:
        k104_v[m_key] = float(per_sp[list(ks).index(104)])
    lw = 2.1 if "SPECTRA" in m_key else 1.75
    axes4b[0].plot(ks, per_sp, ls=ls, marker=mk, color=col, lw=lw, ms=5.5, label=lbl)
    axes4b[1].plot(ks, sub["SimGrowPct01_mean"].values, ls=ls, marker=mk, color=col, lw=lw, ms=5.5, label=lbl)

for ax in axes4b:
    style_ax(ax)
    ax.set_xticks([5, 10, 20, 50, 104])
    ax.set_xlabel("Community size k (species)")
axes4b[0].set_ylim(-0.4, 9.8)
axes4b[0].set_ylabel("Mean added non-EX rxns / species")
axes4b[0].set_title("Parsimony across community scale", pad=6)
axes4b[0].annotate(
    f"k = 104:\nSPECTRA: {k104_v['SPECTRA_Comm_minNetLP']:.2f} rxns/sp\nSafeguarded COMMIT: {k104_v['COMMIT_Safeguarded']:.2f}",
    xy=(104, k104_v["SPECTRA_Comm_minNetLP"]), xytext=(42, 6.4),
    fontsize=7.8, fontweight="bold", color=PAL["SPECTRA"],
    bbox=dict(boxstyle="round,pad=0.22", fc="#F0FDFA", ec="#99F6E4", lw=0.7),
    arrowprops=dict(arrowstyle="->", color=PAL["SPECTRA"], lw=1.0),
)
axes4b[1].set_ylim(-4, 109)
axes4b[1].set_ylabel("Simultaneously viable species (%)")
axes4b[1].set_title("Coupled SAAC mass-balance viability", pad=6)
h4b, l4b = axes4b[0].get_legend_handles_labels()
fig4b.legend(h4b, l4b, loc="upper center", bbox_to_anchor=(0.5, 1.12), ncol=2, frameon=False, fontsize=8.4)
fig4b.tight_layout()
fig4b.savefig(f"{FIG_DIR}/fig_q43_commit_scaling.pdf", bbox_inches="tight")
fig4b.savefig(f"{FIG_DIR}/fig_q43_commit_scaling.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig4b)

# 4d: Compact Split-Violins with Dynamic Non-Touching Bracket Clearance
s_lp = ag93_df[ag93_df["Condition"] == "Single_SAAC_FullCore_LP"].sort_values("Strain").reset_index(drop=True)
c_lp = ag93_df[ag93_df["Condition"] == "Community_SAAC_FullCore_LP"].sort_values("Strain").reset_index(drop=True)
s_mi = ag93_df[ag93_df["Condition"] == "Single_SAAC_FullCore_MILP"].sort_values("Strain").reset_index(drop=True)
c_mi = ag93_df[ag93_df["Condition"] == "Community_SAAC_FullCore_MILP"].sort_values("Strain").reset_index(drop=True)

fig4d, axes4d = plt.subplots(1, 3, figsize=(7.4, 3.25), dpi=350)
fig4d.subplots_adjust(wspace=0.28, bottom=0.22, top=0.86)
for ax, (col, title) in zip(axes4d, [("F1", "F1-score"), ("Precision", "Precision"), ("Recall", "Recall")]):
    panel_peak, panel_low = -np.inf, np.inf
    pair_tops = []
    for x0, vl, vr in [(1.0, s_lp[col].values, c_lp[col].values), (2.0, s_mi[col].values, c_mi[col].values)]:
        this_top = -np.inf
        for side, vals, fc in [(-1, vl, PAL["Single"]), (+1, vr, PAL["Community"])]:
            lo, hi = vals.min(), vals.max()
            ys = np.linspace(max(0.0, lo - 0.015), min(1.0, hi + 0.015), 180)
            kde = gaussian_kde(vals, bw_method=0.32)
            dens = kde(ys) / kde(ys).max() * 0.34
            off = side * 0.035
            x_out = x0 + off + side * dens
            x_in  = np.full_like(ys, x0 + off)
            if side < 0:
                ax.fill_betweenx(ys, x_out, x_in, facecolor=fc, edgecolor=PAL["SPINE"], lw=0.8, alpha=0.88, zorder=3)
            else:
                ax.fill_betweenx(ys, x_in, x_out, facecolor=fc, edgecolor=PAL["SPINE"], lw=0.8, alpha=0.92, zorder=3)
            for q, lw_q, ls_q in [(25, 0.85, "--"), (50, 1.4, "-"), (75, 0.85, "--")]:
                qv = np.percentile(vals, q)
                qd = float(kde([qv])[0]) / kde(ys).max() * 0.34
                xa, xb = (x0 + off - qd, x0 + off) if side < 0 else (x0 + off, x0 + off + qd)
                ax.plot([xa, xb], [qv, qv], color="white" if side > 0 else PAL["INK"], lw=lw_q, ls=ls_q, zorder=4)
            this_top = max(this_top, float(ys.max()))
            panel_peak = max(panel_peak, float(ys.max()))
            panel_low  = min(panel_low,  float(ys.min()))
        for v1, v2 in zip(vl, vr):
            ax.plot([x0 - 0.032, x0 + 0.032], [v1, v2], color="#64748B", lw=0.45, alpha=0.28, zorder=2)
        p_v = wilcoxon(vr, vl, alternative="greater").pvalue
        pair_tops.append((x0, this_top, "*" if p_v < 0.05 else "n.s."))

    r_span = max(0.35, panel_peak - panel_low)
    for x0, t_top, lbl_s in pair_tops:
        add_bracket(ax, x0 - 0.21, x0 + 0.21, t_top + 0.085 * r_span, 0.038 * r_span, lbl_s, star_fs=10.5)
    style_ax(ax)
    ax.set_title(title, pad=6)
    ax.set_xticks([1.0, 2.0])
    ax.set_xticklabels(["minNetLP", "minNetMILP"], fontweight="bold")
    ax.set_xlim(0.45, 2.55)
    ax.set_ylim(max(0.05, panel_low - 0.05 * r_span), panel_peak + 0.24 * r_span)
    ax.set_yticks([0.2, 0.4, 0.6])

handles_4d = [
    Patch(facecolor=PAL["Single"], edgecolor=PAL["SPINE"], label="Single-model"),
    Patch(facecolor=PAL["Community"], edgecolor=PAL["SPINE"], label="Community"),
]
fig4d.legend(handles=handles_4d, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig4d.savefig(f"{FIG_DIR}/hcom_gapfill_performance.pdf", bbox_inches="tight")
fig4d.savefig(f"{FIG_DIR}/hcom_gapfill_performance.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig4d)


# =============================================================================
# 3. FINALIZE MAIN FIG. 5 (Candidate 5-A: Vector 5b + Zoomed Bars 5c with Non-Touching Brackets)
# =============================================================================
print("=== 3. Rendering Main Fig. 5 Panels (Candidate 5-A) ===")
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

fig5b, ax5b = plt.subplots(figsize=(5.6, 4.45), dpi=350)
short_names = [
    s.replace("Transport, endoplasmic reticular", "Transport, ER")
     .replace("Transport endoplasmic reticular", "Transport, ER")
     .replace("Exchange/demand reaction", "Exchange / demand")
     .replace("Phosphatidylinositol phosphate metabolism", "Phosphatidylinositol phosphate")
    for s in vc.index
]
y5b = np.arange(len(vc))
ax5b.barh(y5b, vc.values, height=0.72, color=PAL["SPECTRA"], edgecolor=PAL["SPINE"], lw=0.45, zorder=3)
for yi, val in zip(y5b, vc.values):
    ax5b.text(val + 1.8, yi, f"{int(val)}", va="center", ha="left", fontsize=7.6, fontweight="semibold", color=PAL["INK"])
style_ax(ax5b, grid_axis="x")
ax5b.set_yticks(y5b)
ax5b.set_yticklabels(short_names, fontsize=8.0)
ax5b.set_xlim(0, max(vc.values) * 1.14)
ax5b.set_xlabel("Newly curated reactions in Recon3D+")
ax5b.set_title("Top 20 curated subsystems in Recon3D+", pad=6)
fig5b.tight_layout()
fig5b.savefig(f"{FIG_DIR}/Top_20_recon3d_pathways.pdf", bbox_inches="tight")
fig5b.savefig(f"{FIG_DIR}/Top_20_recon3d_pathways.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig5b)

df5c = pd.read_csv("/scratch/pavan/q_4_4/rerun_69d2281/results/ccle_1479_new_spectra_metrics.csv")
sp_c = df5c["SPECTRA_hall_cov"].values * 100.0
fc_c = df5c["Fastcore_W_hall_cov"].values * 100.0
sw_c = df5c["Swiftcore_hall_cov"].values * 100.0
sp_n = df5c["SPECTRA_N"].values / 1000.0
fc_n = df5c["Fastcore_W_N"].values / 1000.0
sw_n = df5c["Swiftcore_N"].values / 1000.0
sp_t = df5c["SPECTRA_time_4cpu_s"].values
fc_t = df5c["fcw_time_4cpu_s"].values
sw_t = df5c["Swiftcore_time_4cpu_s"].values

fig5ca, axes5ca = plt.subplots(1, 3, figsize=(6.2, 2.78), dpi=350)
cols_5c = [PAL["SPECTRA"], PAL["Fastcore"], PAL["Swiftcore"]]
lbls_5c = ["SPECTRA", "Fastcore", "Swiftcore"]
panels_5ca = [
    ([sp_c, fc_c, sw_c], "Hallmark recovery", "% of 135 hallmarks", 62.0,
     [f"{np.median(sp_c):.1f}%", f"{np.median(fc_c):.1f}%", f"{np.median(sw_c):.1f}%"]),
    ([sp_n, fc_n, sw_n], "Extracted size", "Reactions (×10³)", 5.8,
     [f"{np.median(sp_n)*1000:,.0f}", f"{np.median(fc_n)*1000:,.0f}", f"{np.median(sw_n)*1000:,.0f}"]),
    ([sp_t, fc_t, sw_t], "Runtime", "Time per CSM (s)", 0.0,
     [f"{np.median(sp_t):.1f} s\n({sp_t.sum()/3600.0:.1f} h)",
      f"{np.median(fc_t):.1f} s\n({fc_t.sum()/3600.0:.1f} h)",
      f"{np.median(sw_t):.1f} s\n({sw_t.sum()/3600.0:.1f} h)"]),
]
for ax, (arrs, tit, ylab, y_lo, v_txts) in zip(axes5ca, panels_5ca):
    meds = [np.median(a) for a in arrs]
    q25s = [np.percentile(a, 25) for a in arrs]
    q75s = [np.percentile(a, 75) for a in arrs]
    yerr = [[m - l for m, l in zip(meds, q25s)], [u - m for m, u in zip(meds, q75s)]]
    ax.bar([0, 1, 2], meds, width=0.62, color=cols_5c, edgecolor=PAL["SPINE"], lw=0.75, zorder=3)
    ax.errorbar([0, 1, 2], meds, yerr=yerr, fmt="none", ecolor=PAL["INK"], elinewidth=1.0, capsize=2.5, zorder=4)
    peak_err = max(q75s)
    r_sp = peak_err - y_lo
    b1 = peak_err + 0.12 * r_sp
    hb = 0.045 * r_sp
    b2 = b1 + 0.19 * r_sp
    y_hi = b2 + 0.19 * r_sp
    for xi, (m, q75_i, txt) in enumerate(zip(meds, q75s, v_txts)):
        if tit != "Runtime":
            y_lbl = y_lo + 0.17 * (peak_err - y_lo)
            c_txt = "white"
        else:
            if (m - y_lo) >= 0.45 * r_sp:
                y_lbl = m * 0.42
                c_txt = "white"
            else:
                y_lbl = q75_i + 0.16 * r_sp
                c_txt = PAL["INK"]
        ax.text(xi, y_lbl, txt, ha="center", va="center", fontsize=6.7, fontweight="bold", color=c_txt, zorder=5)
    add_bracket(ax, 0.02, 0.98, b1, hb, "*", star_fs=9.5)
    add_bracket(ax, 0.02, 1.98, b2, hb, "*", star_fs=9.5)
    style_ax(ax)
    ax.set_ylim(y_lo, y_hi)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(lbls_5c, fontsize=7.8, fontweight="bold", rotation=12)
    ax.set_ylabel(ylab, fontsize=8.6)
    ax.set_title(tit, fontsize=9.2, pad=5)
fig5ca.tight_layout(w_pad=0.6)
fig5ca.savefig(f"{FIG_DIR}/cancer_pareto_speed_coverage.pdf", bbox_inches="tight")
fig5ca.savefig(f"{FIG_DIR}/cancer_pareto_speed_coverage.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig5ca)


# =============================================================================
# 4. HARMONIZE SUPPLEMENTARY DATA PLOTS (Unified Palette + Non-Touching Brackets)
# =============================================================================
print("=== 4. Harmonizing Supplementary Figures ===")
# 4a. SPECTRA_extracted_model_sizes.{pdf,png}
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

fig_ex = plt.figure(figsize=(12.2, 7.4), dpi=300)
gs_ex = fig_ex.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.44, wspace=0.24)
ax_ea = fig_ex.add_subplot(gs_ex[0, :])
ax_eb = fig_ex.add_subplot(gs_ex[1, 0])
ax_ec = fig_ex.add_subplot(gs_ex[1, 1])

sizes_ea = sorted(piv_me["n_rxns"].unique())
x_ea = np.arange(len(sizes_ea))
w_ea = 0.19
ax_ea.axhline(0.0, color=PAL["SPECTRA"], ls="--", lw=1.5, zorder=2,
              label=f"SPECTRA_ME baseline (0 excess; mean {piv_me['SPECTRA_ME'].mean():,.1f} rxns)")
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
style_ax(ax_ea)
ax_ea.set_xticks(x_ea)
ax_ea.set_xticklabels([f"{int(s):,}" for s in sizes_ea])
ax_ea.set_xlabel("Core reaction set size |C| (flux-consistent Recon3D, 10,600 reactions)")
ax_ea.set_ylabel("Excess reactions over SPECTRA_ME\n(Δ|N| = |N_method| − |N_SPECTRA_ME|)")
ax_ea.set_title("Consistent Recon3D extraction: extra non-core reactions retained relative to SPECTRA_ME", loc="left", pad=8)
ax_ea.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.2)

by_u_draw = piv_cc.groupby(["InconsModelSize", "Draw"], as_index=False)[["diff_FC", "diff_SW", "diff_SPcc_SPc"]].mean()
by_c_draw = piv_cc.groupby(["NoOfCoreRxns", "Draw"], as_index=False)[["diff_FC", "diff_SW", "diff_SPcc_SPc"]].mean()
pal_bc = [
    ("diff_FC",       PAL["Fastcore"],     f"FastCC+Fastcore (mean {piv_cc['diff_FC'].mean():+.1f} rxns, *)"),
    ("diff_SW",       PAL["Swiftcore"],    f"SwiftCC+Swiftcore (mean {piv_cc['diff_SW'].mean():+.1f} rxns, *)"),
    ("diff_SPcc_SPc", PAL["SPECTRA_MILP"], f"SPECTRA_CC+SPECTRA_ME (mean {piv_cc['diff_SPcc_SPc'].mean():+.1f} rxns, n.s.)"),
]
for ax_sub, df_g, g_col, xlab, tit in [
    (ax_eb, by_u_draw, "InconsModelSize", "Inconsistent universal subnetwork size |U|", "Inconsistent subnetworks (by universal size |U|)"),
    (ax_ec, by_c_draw, "NoOfCoreRxns",    "Requested core set size |C|",                "Inconsistent subnetworks (by requested core size |C|)"),
]:
    g_vals = sorted(df_g[g_col].unique())
    xg = np.arange(len(g_vals))
    ax_sub.axhline(0.0, color=PAL["SPECTRA"], ls="--", lw=1.5, zorder=2,
                   label=f"SPECTRA_CC_ME baseline (mean {piv_cc['SP'].mean():,.1f} rxns)")
    for idx, (ck, ch, lb) in enumerate(pal_bc):
        mv = [df_g.loc[df_g[g_col] == u, ck].mean() for u in g_vals]
        sv = [df_g.loc[df_g[g_col] == u, ck].std(ddof=1) for u in g_vals]
        ax_sub.bar(xg + (idx - 1) * 0.26, mv, width=0.26, yerr=sv, capsize=2.0,
                   color=ch, edgecolor=PAL["SPINE"], lw=0.5, error_kw=dict(lw=0.8, ecolor="#334155"), label=lb, zorder=3)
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

# 4b. Harmonize Case Study 1 SI Figures (fig_30del_6way_split_6488, cm_random_rxn_rem, fig_q424_taxonomic_clustering)
with open("/scratch/pavan/q_4_2/scripts/render_fig3ac_and_si_fir.py") as f_s1:
    s1_code = f_s1.read()
s1_main_idx = s1_code.index("def render_tsne_2x2(")
s1_base = (
    s1_code[:s1_main_idx]
    .replace("import seaborn as sns", "")
    .replace("from sklearn.manifold import TSNE", "")
)
ns_s1 = {}
s1_patched = (
    s1_base
    .replace("\u2014", ":")
    .replace("max(tu, tw) + 0.03", "max(tu, tw) + 0.055")
    .replace("max(tops) + 0.175", "max(tops) + 0.215")
    .replace("ax.set_ylim(0.0, 1.38)", "ax.set_ylim(0.0, 1.44)")
    .replace("yb = ymax_data * 1.04", "yb = ymax_data * 1.075")
    .replace("ax.set_ylim(0.0, ymax_data * 1.28)", "ax.set_ylim(0.0, ymax_data * 1.34)")
)
exec(compile(s1_patched, "s1_helpers_patched.py", "exec"), ns_s1)
ns_s1["INK"] = PAL["SPINE"]
ns_s1["C_FGF"] = PAL["fastGapFill"]
ns_s1["C_FGF_LT"] = PAL["FGF_LT"]
ns_s1["C_LP"] = PAL["SPECTRA_LP"]
ns_s1["C_LP_LT"] = PAL["SPECTRA_LP_LT"]
ns_s1["C_MILP"] = PAL["SPECTRA_MILP"]
ns_s1["C_MILP_LT"] = PAL["SPECTRA_MI_LT"]

ns_s1["render_6way_split_supply"](fgf_u, fgf_w, lp_u, lp_w, mi_u, mi_w, FIG_DIR)
ns_s1["render_cm_and_runtime"](fgf_w, lp_w, mi_w, FIG_DIR)
RDB = "/scratch/pavan/q_4_2/results_agora_db"
ns_s1["render_q424_clustering"](f"{RDB}/q424_taxonomic_clustering_summary.csv", f"{RDB}/q424_null_distributions_B100.csv", FIG_DIR)


# =============================================================================
# 5. COMPREHENSIVE STATISTICAL AUDIT ACROSS ALL MANUSCRIPT & SI BENCHMARKS
# =============================================================================
print("=== 5. Running Comprehensive Statistical Audit Across All Benchmarks ===")
audit_rows = []


def add_family(section, family_name, items):
    """items: list of dicts with metric, comp, a, b, dir, summary_a, summary_b, natural_paired."""
    w1_list, w2_list, m1_list, m2_list, n_list = [], [], [], [], []
    for it in items:
        w1, w2, m1, m2, n = paired_and_unpaired(it["a"], it["b"], it["dir"])
        w1_list.append(w1)
        w2_list.append(w2)
        m1_list.append(m1)
        m2_list.append(m2)
        n_list.append(n)
    holm_w1 = holm_adjust(w1_list)
    holm_w2 = holm_adjust(w2_list)
    bh_w1   = bh_adjust(w1_list)
    holm_m1 = holm_adjust(m1_list)
    for it, n, w1, w2, m1, m2, hw1, hw2, bw1, hm1 in zip(
        items, n_list, w1_list, w2_list, m1_list, m2_list, holm_w1, holm_w2, bh_w1, holm_m1
    ):
        audit_rows.append({
            "Section": section,
            "Family": family_name,
            "Metric": it["metric"],
            "Comparison": it["comp"],
            "Alt_Dir": it["dir"],
            "N": n,
            "Natural_Paired": it.get("paired", "Yes (matched models)"),
            "Summary_A": it["sum_a"],
            "Summary_B": it["sum_b"],
            "Paired_Wilcoxon_1sided": fmt_p(w1),
            "Paired_Wilcoxon_2sided": fmt_p(w2),
            "Holm_Paired_1sided": fmt_p(hw1),
            "Holm_Paired_2sided": fmt_p(hw2),
            "BH_FDR_Paired_1sided": fmt_p(bw1),
            "Unpaired_MWU_1sided": fmt_p(m1),
            "Unpaired_MWU_2sided": fmt_p(m2),
            "Holm_Unpaired_1sided": fmt_p(hm1),
        })


# --- Family 1A: Sec 2.2 / SI Fig S11a Consistent Recon3D Extracted Size (n = 30 draws) ---
sp_me_sz = piv_me["SPECTRA_ME"].values
fam_1a = []
for alg in ["Fastcore", "Swiftcore-WR", "Swiftcore-R", "SPECTRA_ME2"]:
    oth = piv_me[alg].values
    fam_1a.append({
        "metric": "Extracted |N|",
        "comp": f"SPECTRA_ME vs {alg}",
        "a": sp_me_sz, "b": oth, "dir": "less",
        "sum_a": f"{sp_me_sz.mean():.1f}±{sp_me_sz.std(ddof=1):.1f}",
        "sum_b": f"{oth.mean():.1f}±{oth.std(ddof=1):.1f}",
    })
add_family("Sec 2.2 / SI Fig S11a", "Consistent Recon3D Extracted Size (by size×draw)", fam_1a)

# --- Family 1B: Sec 2.2 / SI Fig S11b,c Inconsistent Recon3D Extracted Size (n = 360 instances) ---
sp_ccme_sz = piv_cc["SP"].values
fam_1b = []
for alg, lbl in [("FC", "FastCC+Fastcore"), ("SW", "SwiftCC+Swiftcore"), ("SPcc_SPc", "SPECTRA_CC+SPECTRA_ME")]:
    oth = piv_cc[alg].values
    fam_1b.append({
        "metric": "Extracted |N|",
        "comp": f"SPECTRA_CC_ME vs {lbl}",
        "a": sp_ccme_sz, "b": oth, "dir": "less",
        "sum_a": f"{sp_ccme_sz.mean():.1f}",
        "sum_b": f"{oth.mean():.1f}",
    })
add_family("Sec 2.2 / SI Fig S11b-c", "Inconsistent Recon3D Extracted Size (360 instances)", fam_1b)

# --- Family 2A: Sec 2.4 / SI Fig S12 CLEAN Weighting Gain within Each Algorithm (N = 6,488) ---
models_6488 = lp_w["model"]
fgf_u6 = fgf_u.set_index("model").loc[models_6488].reset_index()
lp_u6  = lp_u.set_index("model").loc[models_6488].reset_index()
mi_u6  = mi_u.set_index("model").loc[models_6488].reset_index()
fam_2a = []
for m_lbl, dw, du in [("fastGapFill", fgf_w, fgf_u6), ("minNetLP", lp_w, lp_u6), ("minNetMILP", mi_w, mi_u6)]:
    for col in ["jaccard", "f1", "precision", "recall"]:
        fam_2a.append({
            "metric": col,
            "comp": f"{m_lbl} CLEAN vs Unweighted",
            "a": dw[col].values, "b": du[col].values, "dir": "greater",
            "sum_a": f"med {dw[col].median():.3f} (mean {dw[col].mean():.3f})",
            "sum_b": f"med {du[col].median():.3f} (mean {du[col].mean():.3f})",
        })
add_family("Sec 2.4 / SI Fig S12", "AGORA2 30%-Del CLEAN vs Unweighted (N=6,488)", fam_2a)

# --- Family 2B: Sec 2.4 / Fig 3a & SI Fig S13 Algorithm Comparison under CLEAN Weights (N = 6,488) ---
for col, d_hint in [("jaccard", "greater"), ("f1", "greater"), ("precision", "greater"), ("recall", "greater"),
                    ("fp", "less"), ("runtime_sec", "less")]:
    fam_2b = []
    for lbl_a, da, lbl_b, db in [
        ("minNetMILP", mi_w, "minNetLP",    lp_w),
        ("minNetMILP", mi_w, "fastGapFill", fgf_w),
        ("minNetLP",   lp_w, "fastGapFill", fgf_w),
    ]:
        # For runtime, LP < FGF and LP < MILP
        use_dir = d_hint
        if col == "runtime_sec" and lbl_a == "minNetMILP":
            use_dir = "greater"
        fam_2b.append({
            "metric": col,
            "comp": f"{lbl_a} vs {lbl_b} (CLEAN)",
            "a": da[col].values, "b": db[col].values, "dir": use_dir,
            "sum_a": f"{da[col].mean():.3f}±{da[col].std(ddof=1):.3f} (med {da[col].median():.3f})",
            "sum_b": f"{db[col].mean():.3f}±{db[col].std(ddof=1):.3f} (med {db[col].median():.3f})",
        })
    add_family("Sec 2.4 / Fig 3a & SI S13", f"AGORA2 CLEAN 3-Algo Pairwise ({col})", fam_2b)

# --- Family 2C: Sec 2.4 Unweighted 3-Algo Comparison (N = 7,302) ---
for col in ["jaccard", "f1", "precision", "recall"]:
    fam_2c = []
    for lbl_a, da, lbl_b, db in [
        ("minNetMILP", mi_u, "minNetLP",    lp_u),
        ("minNetMILP", mi_u, "fastGapFill", fgf_u),
        ("minNetLP",   lp_u, "fastGapFill", fgf_u),
    ]:
        fam_2c.append({
            "metric": col,
            "comp": f"{lbl_a} vs {lbl_b} (Unweighted N=7,302)",
            "a": da[col].values, "b": db[col].values, "dir": "greater",
            "sum_a": f"{da[col].mean():.3f}±{da[col].std(ddof=1):.3f}",
            "sum_b": f"{db[col].mean():.3f}±{db[col].std(ddof=1):.3f}",
        })
    add_family("Sec 2.4 / SI Unweighted", f"AGORA2 Unweighted 3-Algo Pairwise ({col})", fam_2c)

# --- Family 3A: Sec 2.5 / Fig 4a & SI Table S22 CarveMe hCom (n = 104) Single vs Community ---
cv_df = pd.read_csv(f"{Q43_ROOT}/pkg1b_carveme_fullcore/carveme_all8_spectra_per_species.csv")
fam_3a = []
for mode_lbl, s_key, c_key in [
    ("BioOnly LP",   "SPECTRA_Single_BioOnly_LP",    "SPECTRA_Comm_BioOnly_LP"),
    ("BioOnly MILP", "SPECTRA_Single_BioOnly_MILP",  "SPECTRA_Comm_BioOnly_MILP"),
    ("FullCore LP",  "SPECTRA_Single_FullCore_LP",   "SPECTRA_Comm_FullCore_LP"),
    ("FullCore MILP","SPECTRA_Single_FullCore_MILP", "SPECTRA_Comm_FullCore_MILP"),
]:
    va = cv_df[cv_df["Method"] == c_key].sort_values("Strain")["AddedNonEX"].values
    vb = cv_df[cv_df["Method"] == s_key].sort_values("Strain")["AddedNonEX"].values
    fam_3a.append({
        "metric": "AddedNonEX",
        "comp": f"Community vs Single ({mode_lbl}, n=104)",
        "a": va, "b": vb, "dir": "less",
        "sum_a": f"tot {va.sum():.0f}, med {np.median(va):.1f} [IQR {np.subtract(*np.percentile(va,[75,25])):.1f}]",
        "sum_b": f"tot {vb.sum():.0f}, med {np.median(vb):.1f} [IQR {np.subtract(*np.percentile(vb,[75,25])):.1f}]",
    })
add_family("Sec 2.5 / Fig 4a & SI S22", "CarveMe hCom 104-sp Single vs Community", fam_3a)

# --- Family 3B: Sec 2.5 / Fig 4d & SI Table S23 AGORA2 93-sp 30%-Deletion ---
for solver in ["LP", "MILP"]:
    dc = ag93_df[ag93_df["Condition"] == f"Community_SAAC_FullCore_{solver}"].sort_values("Strain")
    ds = ag93_df[ag93_df["Condition"] == f"Single_SAAC_FullCore_{solver}"].sort_values("Strain")
    dp = ag93_df[ag93_df["Condition"] == f"Single_DraftPool_FullCore_{solver}"].sort_values("Strain")
    fam_3b = []
    for col in ["F1", "Precision", "Recall", "Jaccard"]:
        fam_3b.append({
            "metric": col,
            "comp": f"Comm SAAC vs Single SAAC ({solver}, n=93)",
            "a": dc[col].values, "b": ds[col].values, "dir": "greater",
            "sum_a": f"med {dc[col].median():.3f} [IQR {np.subtract(*np.percentile(dc[col],[75,25])):.3f}]",
            "sum_b": f"med {ds[col].median():.3f} [IQR {np.subtract(*np.percentile(ds[col],[75,25])):.3f}]",
        })
        fam_3b.append({
            "metric": col,
            "comp": f"Comm SAAC vs Single DraftPool ({solver}, n=93)",
            "a": dc[col].values, "b": dp[col].values, "dir": "greater",
            "sum_a": f"med {dc[col].median():.3f}",
            "sum_b": f"med {dp[col].median():.3f}",
        })
    add_family(f"Sec 2.5 / Fig 4d & SI S23 ({solver})", f"AGORA2 93-sp Community vs Single Controls ({solver})", fam_3b)

# --- Family 4: Sec 2.6 / Fig 5c CCLE Cancer CSM Benchmark (N = 1,479 MATCHED Cell Lines!) ---
for metric_lbl, ca, c_fc, c_sw, d_dir in [
    ("Hallmark recovery (/135)", df5c["SPECTRA_hall_tot"].values, df5c["Fastcore_W_hall_tot"].values, df5c["Swiftcore_hall_tot"].values, "greater"),
    ("Extracted size |N|",       df5c["SPECTRA_N"].values,        df5c["Fastcore_W_N"].values,        df5c["Swiftcore_N"].values,        "less"),
    ("Runtime (s)",              df5c["SPECTRA_time_4cpu_s"].values, df5c["fcw_time_4cpu_s"].values,   df5c["Swiftcore_time_4cpu_s"].values, "less"),
    ("Non-core Hallmark FE",     df5c["SPECTRA_fe_nc"].values,    df5c["Fastcore_W_fe_nc"].values,    df5c["Swiftcore_fe_nc"].values,    "greater"),
    ("Non-core mean weight w",   df5c["SPECTRA_mean_penalty_w"].values, df5c["Fastcore_W_mean_penalty_w"].values, df5c["Swiftcore_mean_penalty_w"].values, "less"),
]:
    fam_4 = [
        {
            "metric": metric_lbl,
            "comp": "SPECTRA_ME vs Fastcore (N=1,479 CCLE)",
            "a": ca, "b": c_fc, "dir": d_dir,
            "sum_a": f"med {np.median(ca):.3f} (mean {np.mean(ca):.3f})",
            "sum_b": f"med {np.median(c_fc):.3f} (mean {np.mean(c_fc):.3f})",
        },
        {
            "metric": metric_lbl,
            "comp": "SPECTRA_ME vs Swiftcore (N=1,479 CCLE)",
            "a": ca, "b": c_sw, "dir": d_dir,
            "sum_a": f"med {np.median(ca):.3f} (mean {np.mean(ca):.3f})",
            "sum_b": f"med {np.median(c_sw):.3f} (mean {np.mean(c_sw):.3f})",
        },
    ]
    add_family("Sec 2.6 / Fig 5c", f"CCLE 1,479 CSMs ({metric_lbl})", fam_4)

# --- Family 5: SI Minimal Microbiome Scaling (N = 16 communities) ---
mm_csv = "/scratch/pavan/q_4_1/results/exp1_scale_merged.csv"
if os.path.exists(mm_csv):
    mmdf = pd.read_csv(mm_csv)
    solved_m = mmdf[mmdf["mm_ok"] == 1]
    fam_5 = [
        {
            "metric": "Runtime (s, solved n=12)",
            "comp": "SPECTRA MILP vs minMicrobiome (n=12 solved)",
            "a": solved_m["spectraMILP_time_s"].values, "b": solved_m["mm_core_time_s"].values, "dir": "less",
            "sum_a": f"med {solved_m['spectraMILP_time_s'].median():.1f}s",
            "sum_b": f"med {solved_m['mm_core_time_s'].median():.1f}s",
        },
        {
            "metric": "Runtime (s, all N=16)",
            "comp": "SPECTRA MILP vs minMicrobiome (N=16, timeouts=1800s)",
            "a": mmdf["spectraMILP_time_s"].values, "b": mmdf["mm_core_time_s"].fillna(1800.0).values, "dir": "less",
            "sum_a": f"med {mmdf['spectraMILP_time_s'].median():.1f}s",
            "sum_b": f"med {mmdf['mm_core_time_s'].fillna(1800.0).median():.1f}s",
        },
        {
            "metric": "Consortium size K (solved n=12)",
            "comp": "SPECTRA MILP vs minMicrobiome (n=12 solved)",
            "a": solved_m["spectraVerified_minK"].values, "b": solved_m["mm_minK"].values, "dir": "less",
            "sum_a": f"{solved_m['spectraVerified_minK'].mean():.2f}±{solved_m['spectraVerified_minK'].std(ddof=1):.2f}",
            "sum_b": f"{solved_m['mm_minK'].mean():.2f}±{solved_m['mm_minK'].std(ddof=1):.2f}",
        },
        {
            "metric": "Consortium size K (N=16)",
            "comp": "minNetLP (IRLS) vs single-pass L1 (N=16)",
            "a": mmdf["spectraIRLS_K"].values, "b": mmdf["spectraL1_K"].values, "dir": "less",
            "sum_a": f"{mmdf['spectraIRLS_K'].mean():.2f}±{mmdf['spectraIRLS_K'].std(ddof=1):.2f}",
            "sum_b": f"{mmdf['spectraL1_K'].mean():.2f}±{mmdf['spectraL1_K'].std(ddof=1):.2f}",
        },
    ]
    add_family("SI Text S1.10 / SI Fig S21", "Minimal Microbiome Scaling (N=16)", fam_5)

audit_df = pd.DataFrame(audit_rows)
audit_df.to_csv(AUDIT_OUT, index=False)
print(f"Saved {len(audit_df)} rows to {AUDIT_OUT}")
