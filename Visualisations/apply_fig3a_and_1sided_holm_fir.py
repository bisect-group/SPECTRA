#!/usr/bin/env python3
"""
apply_fig3a_and_1sided_holm_fir.py
Runs exclusively on `fir` via SLURM (ZERO local compute on Mac).
1. Renders updated Main Fig. 3a (`pre_rec_f1_jac_ran_rem.{pdf,png}`):
   - Full symmetric violins styled like Fig. 4d (solid median + dashed IQR lines inside)
   - 100 randomly sampled paired per-model lines with subtle transparency (alpha=0.24)
     bridging adjacent violin contours cleanly
   - Uniform 1-sided right-tailed (`greater`) Holm-Bonferroni-corrected (m=3) paired
     Wilcoxon signed-rank brackets across ALL 4 subplots (including Recall!)
   - Strict dynamic non-touching bracket clearance above the data
2. Updates SI Figs. S12, S13, S18, S19, S20 so every subplot uses uniform 1-sided
   Holm-Bonferroni-adjusted paired Wilcoxon brackets in the unified palette.
3. Prints exact Holm-Bonferroni-adjusted 1-sided p-values for every prose/caption/table
   statement in main.tex and Supplementary.tex.
"""
import os
import json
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
os.makedirs(FIG_DIR, exist_ok=True)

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
    "Single_Pool":   "#D97706",
    "Single_Open":   "#CBD5E1",
    "Community":     "#0D7A78",
    "Comm_Open":     "#14B8A6",
    "Bio_Single":    "#94A3B8",
    "Bio_Comm":      "#4E79A7",
    "COMMIT_Safe":   "#D97706",
    "COMMIT_Act":    "#C83E5B",
    "INK":           "#0F172A",
    "SPINE":         "#1E293B",
    "GRID":          "#CBD5E1",
}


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


def fmt_p(p):
    if p == 0.0 or p < 1e-300:
        return "<1e-300"
    return f"{p:.3e}"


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


def add_bracket(ax, x1, x2, y, h, pval, lw=0.9, star_fs=10.2, ns_fs=7.8):
    label = "*" if pval < 0.05 else "n.s."
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y],
            color=PAL["SPINE"], lw=lw, solid_joinstyle="miter", solid_capstyle="butt", clip_on=False, zorder=6)
    is_star = (label == "*")
    fs = star_fs if is_star else ns_fs
    fw = "bold" if is_star else "semibold"
    dy = h + (0.04 * h if is_star else 0.18 * h)
    ax.text(0.5 * (x1 + x2), y + dy, label, ha="center", va="bottom",
            fontsize=fs, fontweight=fw, color=PAL["INK"], zorder=7)


# =============================================================================
# 1. RENDER NEW MAIN FIG. 3a (Full Violins Like 4d + 100 Translucent Paired Lines + Uniform 1-Sided Holm)
# =============================================================================
print("=== 1. Rendering Main Fig. 3a (Full Violins + 100 Translucent Paired Lines + Uniform 1-Sided Holm) ===")
R30 = "/scratch/pavan/q_4_2/results_30del"
fgf_w = pd.read_csv(f"{R30}/summary_fastGapFill_weighted_30.csv").sort_values("model").reset_index(drop=True)
lp_w  = pd.read_csv(f"{R30}/summary_minNetLP_weighted_30.csv").sort_values("model").reset_index(drop=True)
mi_w  = pd.read_csv(f"{R30}/summary_minNetMILP_weighted_30.csv").sort_values("model").reset_index(drop=True)

fgf_u = pd.read_csv(f"{R30}/summary_fastGapFill_unweighted_30.csv").sort_values("model").reset_index(drop=True)
lp_u  = pd.read_csv(f"{R30}/summary_minNetLP_unweighted_30.csv").sort_values("model").reset_index(drop=True)
mi_u  = pd.read_csv(f"{R30}/summary_minNetMILP_unweighted_30.csv").sort_values("model").reset_index(drop=True)

valid_mask = (~fgf_w["jaccard"].isna()) & (~lp_w["jaccard"].isna()) & (~mi_w["jaccard"].isna())
valid_indices = np.where(valid_mask.values)[0]
rng = np.random.default_rng(42)
idx100 = np.sort(rng.choice(valid_indices, size=100, replace=False))

fig3a, axes3a = plt.subplots(4, 1, figsize=(3.68, 7.95), sharex=True, dpi=350)
fig3a.subplots_adjust(hspace=0.25, left=0.22, right=0.96, top=0.97, bottom=0.08)

cols_3 = [PAL["fastGapFill"], PAL["SPECTRA_LP"], PAL["SPECTRA_MILP"]]
metrics_3a = [
    ("jaccard",   "Jaccard index", [0.3, 0.5, 0.7]),
    ("f1",        "F1-score",      [0.4, 0.6, 0.8]),
    ("precision", "Precision",     [0.4, 0.6, 0.8]),
    ("recall",    "Recall",        [0.4, 0.6, 0.8]),
]

half_width_max = 0.26  # total full-violin width = 0.52

for ax, (col, ylab, yticks) in zip(axes3a, metrics_3a):
    v0 = fgf_w[col].to_numpy(float)
    v1 = lp_w[col].to_numpy(float)
    v2 = mi_w[col].to_numpy(float)

    peak_y, low_y = -np.inf, np.inf
    kdes = []

    for xc, vals, fc, is_dark in [(0.0, v0, cols_3[0], False), (1.0, v1, cols_3[1], True), (2.0, v2, cols_3[2], True)]:
        vals_clean = vals[~np.isnan(vals)]
        v_kde = vals_clean[(vals_clean >= np.percentile(vals_clean, 0.9)) & (vals_clean <= np.percentile(vals_clean, 99.65))]
        kde = gaussian_kde(v_kde, bw_method=0.28)
        yg = np.linspace(v_kde.min(), v_kde.max(), 220)
        dens = kde(yg)
        dmax = dens.max()
        hw = half_width_max * (dens / dmax)
        ax.fill_betweenx(yg, xc - hw, xc + hw, facecolor=fc, edgecolor=PAL["SPINE"], lw=0.85, alpha=0.90, zorder=3)

        # Internal horizontal median (solid) + 25th/75th IQR (dashed) lines exactly like Fig. 4d!
        q_col = "white" if is_dark else PAL["INK"]
        for q, lw_q, ls_q in [(25, 0.90, "--"), (50, 1.45, "-"), (75, 0.90, "--")]:
            qv = np.percentile(vals_clean, q)
            if yg.min() <= qv <= yg.max():
                q_hw = half_width_max * float(kde([qv])[0]) / dmax
                ax.plot([xc - q_hw, xc + q_hw], [qv, qv], color=q_col, lw=lw_q, ls=ls_q, zorder=4)

        peak_y = max(peak_y, float(yg.max()))
        low_y  = min(low_y,  float(yg.min()))
        kdes.append((kde, dmax, yg.min(), yg.max()))

    # 100 randomly sampled paired per-model lines with subtle alpha, cleanly bridging adjacent violin contours!
    for (xa, va_all, ka), (xb, vb_all, kb) in [
        ((0.0, v0, kdes[0]), (1.0, v1, kdes[1])),
        ((1.0, v1, kdes[1]), (2.0, v2, kdes[2])),
    ]:
        va100 = va_all[idx100]
        vb100 = vb_all[idx100]
        # Start just at the outer edge of left violin and end at outer edge of right violin (like 4d!)
        hwa = np.array([
            half_width_max * float(ka[0]([vy])[0]) / ka[1] if ka[2] <= vy <= ka[3] else 0.02
            for vy in va100
        ])
        hwb = np.array([
            half_width_max * float(kb[0]([vy])[0]) / kb[1] if kb[2] <= vy <= kb[3] else 0.02
            for vy in vb100
        ])
        segs = np.column_stack([xa + hwa + 0.012, va100, xb - hwb - 0.012, vb100]).reshape(-1, 2, 2)
        ax.add_collection(LineCollection(segs, colors="#475569", linewidths=0.58, alpha=0.25, zorder=2))

    # Uniform 1-sided right-tailed (`greater`: LP > FGF, MILP > LP, MILP > FGF) + Holm-Bonferroni (m=3)!
    p_raw = [
        w_1sided(v1, v0, "greater"),  # minNetLP > fastGapFill
        w_1sided(v2, v1, "greater"),  # minNetMILP > minNetLP
        w_1sided(v2, v0, "greater"),  # minNetMILP > fastGapFill
    ]
    p_holm = holm_adjust(p_raw)
    print(f"  [Fig 3a {col}] 1-sided Holm (LP>FGF, MILP>LP, MILP>FGF): {[fmt_p(x) for x in p_holm]}")

    raw_span = max(0.28, peak_y - low_y)
    b1_y = peak_y + 0.115 * raw_span
    h_b  = 0.042 * raw_span
    b2_y = b1_y + 0.185 * raw_span
    add_bracket(ax, 0.02, 0.96, b1_y, h_b, p_holm[0])
    add_bracket(ax, 1.04, 1.98, b1_y, h_b, p_holm[1])
    add_bracket(ax, 0.02, 1.98, b2_y, h_b, p_holm[2])

    style_ax(ax)
    ax.set_ylim(max(0.0, low_y - 0.06 * raw_span), b2_y + 0.175 * raw_span)
    ax.set_yticks(yticks)
    ax.set_ylabel(ylab)
    ax.set_xlim(-0.46, 2.46)

axes3a[-1].set_xticks([0.0, 1.0, 2.0])
axes3a[-1].set_xticklabels(["fastGapFill", "minNetLP", "minNetMILP"], fontweight="bold", rotation=12)
axes3a[-1].set_xlabel("Algorithm")
fig3a.savefig(f"{FIG_DIR}/pre_rec_f1_jac_ran_rem.pdf", bbox_inches="tight")
fig3a.savefig(f"{FIG_DIR}/pre_rec_f1_jac_ran_rem.png", dpi=350, bbox_inches="tight", facecolor="white")
plt.close(fig3a)


# =============================================================================
# 2. UPDATE SI FIGS. S12 & S13 (Uniform 1-Sided + Holm-Bonferroni!)
# =============================================================================
print("=== 2. Updating SI Figs. S12 (6-way) & S13 (TP/FN/FP/Runtime) with Uniform 1-Sided Holm ===")
with open("/scratch/pavan/q_4_2/scripts/render_fig3ac_and_si_fir.py") as f_s1:
    s1_code = f_s1.read()
s1_main_idx = s1_code.index("def render_tsne_2x2(")
s1_base = (
    s1_code[:s1_main_idx]
    .replace("import seaborn as sns", "")
    .replace("from sklearn.manifold import TSNE", "")
    .replace("\u2014", ":")
    .replace("max(tu, tw) + 0.03", "max(tu, tw) + 0.055")
    .replace("max(tops) + 0.175", "max(tops) + 0.215")
    .replace("ax.set_ylim(0.0, 1.38)", "ax.set_ylim(0.0, 1.44)")
    # In render_6way_split_supply: make upper inter-algorithm brackets uniform 1-sided ('greater')!
    .replace('p_fgf_lp = wilcoxon(lp_w[col].to_numpy(float),   fgf_w[col].to_numpy(float), alternative="two-sided").pvalue',
             'p_fgf_lp = wilcoxon(lp_w[col].to_numpy(float),   fgf_w[col].to_numpy(float), alternative="greater").pvalue')
    .replace('p_lp_milp = wilcoxon(milp_w[col].to_numpy(float), lp_w[col].to_numpy(float),  alternative="two-sided").pvalue',
             'p_lp_milp = wilcoxon(milp_w[col].to_numpy(float), lp_w[col].to_numpy(float),  alternative="greater").pvalue')
    .replace('p_fgf_milp = wilcoxon(milp_w[col].to_numpy(float), fgf_w[col].to_numpy(float), alternative="two-sided").pvalue',
             'p_fgf_milp = wilcoxon(milp_w[col].to_numpy(float), fgf_w[col].to_numpy(float), alternative="greater").pvalue\n'
             '        _ph = [min(1.0, p_fgf_lp*3), min(1.0, p_lp_milp*3), min(1.0, p_fgf_milp*3)]\n'
             '        p_fgf_lp, p_lp_milp, p_fgf_milp = _ph')
)
ns_s1 = {}
exec(compile(s1_base, "s1_6way_1sided.py", "exec"), ns_s1)
ns_s1["INK"] = PAL["SPINE"]
ns_s1["C_FGF"] = PAL["fastGapFill"]
ns_s1["C_FGF_LT"] = PAL["FGF_LT"]
ns_s1["C_LP"] = PAL["SPECTRA_LP"]
ns_s1["C_LP_LT"] = PAL["SPECTRA_LP_LT"]
ns_s1["C_MILP"] = PAL["SPECTRA_MILP"]
ns_s1["C_MILP_LT"] = PAL["SPECTRA_MI_LT"]
ns_s1["render_6way_split_supply"](fgf_u, fgf_w, lp_u, lp_w, mi_u, mi_w, FIG_DIR)

# Re-render cm_random_rxn_rem (SI Fig. S13) cleanly with uniform 1-sided Holm per panel:
# TP: right-tailed ('greater'), FN: left-tailed ('less'), FP: left-tailed ('less'), Runtime: left-tailed ('less')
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
    p_raw_cm = [w_1sided(v1, v0, alt_dir), w_1sided(v2, v1, alt_dir), w_1sided(v2, v0, alt_dir)]
    p_holm_cm = holm_adjust(p_raw_cm)
    print(f"  [SI S13 {col} ({alt_dir})] Holm (LP vs FGF, MILP vs LP, MILP vs FGF): {[fmt_p(x) for x in p_holm_cm]}")

    if not is_log:
        t0 = ns_s1["draw_full_violin"](ax, v0, 0.0, PAL["fastGapFill"], width=0.52, clip_min=0.0, clip_max=clip_hi)
        t1 = ns_s1["draw_full_violin"](ax, v1, 1.0, PAL["SPECTRA_LP"],  width=0.52, clip_min=0.0, clip_max=clip_hi)
        t2 = ns_s1["draw_full_violin"](ax, v2, 2.0, PAL["SPECTRA_MILP"],width=0.52, clip_min=0.0, clip_max=clip_hi)
        for xa, xb, va, vb in [(0.0, 1.0, v0[idx100], v1[idx100]), (1.0, 2.0, v1[idx100], v2[idx100])]:
            if clip_hi is not None:
                mk = (va <= clip_hi) & (vb <= clip_hi)
                va, vb = va[mk], vb[mk]
            segs = np.column_stack([np.full(len(va), xa + 0.27), va, np.full(len(vb), xb - 0.27), vb]).reshape(-1, 2, 2)
            ax.add_collection(LineCollection(segs, colors="#475569", linewidths=0.55, alpha=0.24, zorder=2))
        ymax_d = max(t0, t1, t2)
        yb1 = ymax_d * 1.08
        hb  = ymax_d * 0.042
        yb2 = yb1 + ymax_d * 0.145
        add_bracket(ax, 0.02, 0.96, yb1, hb, p_holm_cm[0], star_fs=12.0, ns_fs=9.5)
        add_bracket(ax, 1.04, 1.98, yb1, hb, p_holm_cm[1], star_fs=12.0, ns_fs=9.5)
        add_bracket(ax, 0.02, 1.98, yb2, hb, p_holm_cm[2], star_fs=12.0, ns_fs=9.5)
        ax.set_ylim(0.0, yb2 + ymax_d * 0.15)
    else:
        lv0, lv1, lv2 = np.log10(np.maximum(v0, 1e-2)), np.log10(np.maximum(v1, 1e-2)), np.log10(np.maximum(v2, 1e-2))
        ns_s1["draw_full_violin"](ax, lv0, 0.0, PAL["fastGapFill"], width=0.52, clip_min=-0.5, clip_max=3.0)
        ns_s1["draw_full_violin"](ax, lv1, 1.0, PAL["SPECTRA_LP"],  width=0.52, clip_min=-0.5, clip_max=3.0)
        ns_s1["draw_full_violin"](ax, lv2, 2.0, PAL["SPECTRA_MILP"],width=0.52, clip_min=-0.5, clip_max=3.0)
        for xa, xb, va, vb in [(0.0, 1.0, lv0[idx100], lv1[idx100]), (1.0, 2.0, lv1[idx100], lv2[idx100])]:
            segs = np.column_stack([np.full(len(va), xa + 0.27), va, np.full(len(vb), xb - 0.27), vb]).reshape(-1, 2, 2)
            ax.add_collection(LineCollection(segs, colors="#475569", linewidths=0.55, alpha=0.24, zorder=2))
        add_bracket(ax, 0.02, 0.96, 3.12, 0.12, p_holm_cm[0], star_fs=12.0, ns_fs=9.5)
        add_bracket(ax, 1.04, 1.98, 3.12, 0.12, p_holm_cm[1], star_fs=12.0, ns_fs=9.5)
        add_bracket(ax, 0.02, 1.98, 3.55, 0.12, p_holm_cm[2], star_fs=12.0, ns_fs=9.5)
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


# =============================================================================
# 3. HARMONIZE CASE STUDY 2 SI FIGURES (S18, S19, S20) WITH UNIFORM 1-SIDED HOLM
# =============================================================================
print("=== 3. Harmonizing Case Study 2 SI Figs (S18, S19, S20) ===")
Q43_ROOT = "/scratch/pavan/q_4_3/results_v2"
cvdf = pd.read_csv(f"{Q43_ROOT}/pkg1b_carveme_fullcore/carveme_all8_spectra_per_species.csv")

# S18: fig_q43_carveme_fullcore
fig_s18, axes_s18 = plt.subplots(1, 2, figsize=(13.6, 4.9), dpi=300)
spec_order = [
    ("SPECTRA_Single_BioOnly_LP",    "Single LP\n(Bio-Only)",    PAL["Single"],       0.0),
    ("SPECTRA_Comm_BioOnly_LP",      "Comm LP\n(Bio-Only)",      PAL["SPECTRA_LP"],   1.0),
    ("SPECTRA_Single_BioOnly_MILP",  "Single MILP\n(Bio-Only)",  PAL["Single_Open"],  2.2),
    ("SPECTRA_Comm_BioOnly_MILP",    "Comm MILP\n(Bio-Only)",    PAL["SPECTRA_MILP"], 3.2),
    ("SPECTRA_Single_FullCore_LP",   "Single LP\n(Full-Core)",   PAL["Single"],       4.8),
    ("SPECTRA_Comm_FullCore_LP",     "Comm LP\n(Full-Core)",     PAL["SPECTRA_LP"],   5.8),
    ("SPECTRA_Single_FullCore_MILP", "Single MILP\n(Full-Core)", PAL["Single_Open"],  7.0),
    ("SPECTRA_Comm_FullCore_MILP",   "Comm MILP\n(Full-Core)",   PAL["SPECTRA_MILP"], 8.0),
]
pmap, umap, x_ticks_s18, x_lbls_s18 = {}, {}, [], []
max_wh_a = 10.0
for m_key, m_lbl, col, xpos in spec_order:
    sub = cvdf[cvdf["Method"] == m_key].sort_values("Strain")
    x_ticks_s18.append(xpos)
    x_lbls_s18.append(m_lbl)
    v = sub["AddedNonEX"].values
    u = sub["PctDraftUnblockedCoupledSAAC"].values
    pmap[m_key] = (xpos, v)
    umap[m_key] = (xpos, u)
    for ax_t, arr in [(axes_s18[0], v), (axes_s18[1], u)]:
        bp = ax_t.boxplot([arr], positions=[xpos], widths=0.56, patch_artist=True, showfliers=False,
                          medianprops=dict(color=PAL["INK"] if col == PAL["Single_Open"] else "white", lw=1.6))
        bp["boxes"][0].set_facecolor(col)
        bp["boxes"][0].set_edgecolor(PAL["SPINE"])
        bp["boxes"][0].set_alpha(0.90)
    q25, q75 = np.percentile(v, [25, 75])
    max_wh_a = max(max_wh_a, float(np.max(v[v <= q75 + 1.5 * (q75 - q25)])))

axes_s18[0].axvline(4.0, color="#CBD5E1", ls="--", lw=1.1, zorder=1)
axes_s18[1].axvline(4.0, color="#CBD5E1", ls="--", lw=1.1, zorder=1)

pairs_s18a = [
    ("SPECTRA_Comm_BioOnly_LP",    "SPECTRA_Single_BioOnly_LP"),
    ("SPECTRA_Comm_BioOnly_MILP",  "SPECTRA_Single_BioOnly_MILP"),
    ("SPECTRA_Comm_FullCore_LP",   "SPECTRA_Single_FullCore_LP"),
    ("SPECTRA_Comm_FullCore_MILP", "SPECTRA_Single_FullCore_MILP"),
]
p_s18a_holm = holm_adjust([w_1sided(pmap[c][1], pmap[s][1], "less") for c, s in pairs_s18a])
leg_ha = max(1.0, 0.045 * max_wh_a)
top_a = max_wh_a
for (cm_k, sm_k), ph in zip(pairs_s18a, p_s18a_holm):
    xc, vc = pmap[cm_k]
    xs, vs = pmap[sm_k]
    q25_s, q75_s = np.percentile(vs, [25, 75])
    q25_c, q75_c = np.percentile(vc, [25, 75])
    wh = max(float(np.max(vs[vs <= q75_s + 1.5 * (q75_s - q25_s)])),
             float(np.max(vc[vc <= q75_c + 1.5 * (q75_c - q25_c)])))
    yb = wh + 1.4 * leg_ha
    add_bracket(axes_s18[0], xs, xc, yb, leg_ha, ph, star_fs=11.0)
    top_a = max(top_a, yb + 2.6 * leg_ha)
style_ax(axes_s18[0])
axes_s18[0].set_xticks(x_ticks_s18)
axes_s18[0].set_xticklabels(x_lbls_s18, fontsize=8.2, rotation=22, ha="right")
axes_s18[0].set_ylabel("Added non-EX reactions / species")
axes_s18[0].set_ylim(-2.0, top_a + leg_ha)
axes_s18[0].set_title("Added reactions: Biomass-Only vs. Full-Core", loc="left", pad=6)

p_s18b_holm = holm_adjust([
    w_1sided(umap["SPECTRA_Comm_FullCore_LP"][1],   umap["SPECTRA_Comm_BioOnly_LP"][1],   "greater"),
    w_1sided(umap["SPECTRA_Comm_FullCore_MILP"][1], umap["SPECTRA_Comm_BioOnly_MILP"][1], "greater"),
])
add_bracket(axes_s18[1], umap["SPECTRA_Comm_BioOnly_LP"][0],   umap["SPECTRA_Comm_FullCore_LP"][0],   103.5, 2.5, p_s18b_holm[0], star_fs=11.0)
add_bracket(axes_s18[1], umap["SPECTRA_Comm_BioOnly_MILP"][0], umap["SPECTRA_Comm_FullCore_MILP"][0], 112.0, 2.5, p_s18b_holm[1], star_fs=11.0)
style_ax(axes_s18[1])
axes_s18[1].set_xticks(x_ticks_s18)
axes_s18[1].set_xticklabels(x_lbls_s18, fontsize=8.2, rotation=22, ha="right")
axes_s18[1].set_ylabel("Draft non-EX reactions unblocked on SAAC (%)")
axes_s18[1].set_ylim(35.0, 122.5)
axes_s18[1].set_yticks([40, 60, 80, 100])
axes_s18[1].set_title("Functional draft network consistency on SAAC", loc="left", pad=6)
fig_s18.tight_layout()
fig_s18.savefig(f"{FIG_DIR}/fig_q43_carveme_fullcore.pdf", bbox_inches="tight")
fig_s18.savefig(f"{FIG_DIR}/fig_q43_carveme_fullcore.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig_s18)

# S19: fig_q43_agora_bias_controls (Uniform right-tailed Holm!)
df1 = pd.read_csv(f"{MS_DIR}/job1_agora_per_species.csv")
j4_sp = f"{Q43_ROOT}/pkg1_agora_commit/job4_commit_agora93_per_species.csv"
df4 = pd.read_csv(j4_sp)
fig_s19, axes_s19 = plt.subplots(1, 3, figsize=(15.4, 4.8), dpi=300)

for ax_idx, (title_str, c_list) in enumerate([
    ("AGORA2 media & pool controls (minNetLP)", [
        ("Single_SAAC_FullCore_LP",      "Single\n(Pure SAAC)",      PAL["Single"]),
        ("Single_DraftPool_FullCore_LP", "Single\n(SAAC+DraftPool)", PAL["Single_Pool"]),
        ("Single_Open_FullCore_LP",      "Single\n(Open Medium)",    PAL["Single_Open"]),
        ("Community_SAAC_FullCore_LP",   "Community\n(SAAC)",        PAL["Community"]),
    ]),
    ("AGORA2 media & pool controls (minNetMILP)", [
        ("Single_SAAC_FullCore_MILP",      "Single\n(Pure SAAC)",      PAL["Single"]),
        ("Single_DraftPool_FullCore_MILP", "Single\n(SAAC+DraftPool)", PAL["Single_Pool"]),
        ("Single_Open_FullCore_MILP",      "Single\n(Open Medium)",    PAL["Single_Open"]),
        ("Community_SAAC_FullCore_MILP",   "Community\n(SAAC)",        PAL["SPECTRA_MILP"]),
    ]),
]):
    ax = axes_s19[ax_idx]
    vals_by_c = []
    for idx_c, (ckey, clbl, col) in enumerate(c_list):
        v = df1[df1["Condition"] == ckey].sort_values("Strain")["F1"].values
        vals_by_c.append(v)
        parts = ax.violinplot([v], positions=[idx_c], widths=0.56, showmeans=False, showextrema=False)
        for pc in parts["bodies"]:
            pc.set_facecolor(col)
            pc.set_edgecolor(PAL["SPINE"])
            pc.set_alpha(0.88)
        q25, med, q75 = np.percentile(v, [25, 50, 75])
        ax.plot([idx_c, idx_c], [q25, q75], color=PAL["INK"], lw=3.0, zorder=4)
        ax.scatter([idx_c], [med], color="white", edgecolors=PAL["INK"], s=28, zorder=5)
    comm_v = vals_by_c[3]
    p_holm_s19 = holm_adjust([w_1sided(comm_v, vals_by_c[i], "greater") for i in [2, 1, 0]])
    top_y = max(float(np.max(v)) for v in vals_by_c) + 0.045
    for cmp_i, ph in zip([2, 1, 0], p_holm_s19):
        add_bracket(ax, cmp_i, 3, top_y, 0.020, ph, star_fs=10.5, ns_fs=8.0)
        top_y += 0.072
    style_ax(ax)
    ax.set_xticks(range(4))
    ax.set_xticklabels([c[1] for c in c_list], fontsize=8.4)
    ax.set_ylabel("F1-score")
    ax.set_ylim(0.0, top_y + 0.03)
    ax.set_title(title_str, loc="left", pad=6)

ax3 = axes_s19[2]
bio_items = [
    ("SPECTRA Comm\nFull-Core (MILP)", df1[df1["Condition"] == "Community_SAAC_FullCore_MILP"].sort_values("Strain")["F1"].values, PAL["SPECTRA_MILP"]),
    ("SPECTRA Comm\nFull-Core (LP)",   df1[df1["Condition"] == "Community_SAAC_FullCore_LP"].sort_values("Strain")["F1"].values,   PAL["SPECTRA_LP"]),
    ("SPECTRA Single\nBio-Only (LP)",  df1[df1["Condition"] == "Single_SAAC_BioOnly_LP"].sort_values("Strain")["F1"].values,       PAL["Bio_Single"]),
    ("SPECTRA Comm\nBio-Only (MILP)",  df1[df1["Condition"] == "Community_SAAC_BioOnly_MILP"].sort_values("Strain")["F1"].values,  PAL["Bio_Comm"]),
    ("COMMIT\nSafeguard (P=100)",      df4[df4["Condition"] == "COMMIT_Safeguarded_P100"].sort_values("Strain")["F1_All"].values,  PAL["COMMIT_Safe"]),
    ("COMMIT\nActual (P=100)",         df4[df4["Condition"] == "COMMIT_Actual_P100"].sort_values("Strain")["F1_All"].values,       PAL["COMMIT_Act"]),
]
for idx_b, (blbl, bvals, bcol) in enumerate(bio_items):
    bp = ax3.boxplot([bvals], positions=[idx_b], widths=0.48, patch_artist=True, showfliers=False,
                     medianprops=dict(color="white", lw=1.6))
    bp["boxes"][0].set_facecolor(bcol)
    bp["boxes"][0].set_edgecolor(PAL["SPINE"])
    bp["boxes"][0].set_alpha(0.90)
p_s19c_holm = holm_adjust([
    w_1sided(bio_items[0][1], bio_items[3][1], "greater"),
    w_1sided(bio_items[0][1], bio_items[4][1], "greater"),
    w_1sided(bio_items[4][1], bio_items[5][1], "greater"),
])
top_b = max(float(np.percentile(x[1], 75) + 1.5*(np.percentile(x[1],75)-np.percentile(x[1],25))) for x in bio_items) + 0.045
add_bracket(ax3, 0, 3, top_b, 0.020, p_s19c_holm[0], star_fs=10.5)
add_bracket(ax3, 0, 4, top_b + 0.072, 0.020, p_s19c_holm[1], star_fs=10.5)
y_sa = float(np.percentile(bio_items[4][1], 75) + 1.5*(np.percentile(bio_items[4][1],75)-np.percentile(bio_items[4][1],25))) + 0.035
add_bracket(ax3, 4, 5, y_sa, 0.020, p_s19c_holm[2], star_fs=10.5)
style_ax(ax3)
ax3.set_xticks(range(len(bio_items)))
ax3.set_xticklabels([x[0] for x in bio_items], fontsize=7.8, rotation=20, ha="right")
ax3.set_ylabel("F1-score on 30%-deleted AGORA2")
ax3.set_ylim(-0.02, top_b + 0.16)
ax3.set_title("Full-core vs. biomass-only & COMMIT", loc="left", pad=6)
fig_s19.tight_layout()
fig_s19.savefig(f"{FIG_DIR}/fig_q43_agora_bias_controls.pdf", bbox_inches="tight")
fig_s19.savefig(f"{FIG_DIR}/fig_q43_agora_bias_controls.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig_s19)

# S20: fig_q43_consmodel_unbiased (Uniform 1-sided Single > Community on monoculture ground truth + Holm!)
cm_df = pd.read_csv(f"{Q43_ROOT}/pkg2_agora/job2_consmodel_control_per_species.csv")
fig_s20, axes_s20 = plt.subplots(1, 2, figsize=(11.4, 4.5), dpi=300)
for ax_i, (fam_lbl, c_cfg) in enumerate([
    ("Monoculture ConsModel deletion (minNetLP)", [
        ("ConsModel_Single_SAAC_LP",     "Single\n(SAAC)",       PAL["Single"]),
        ("ConsModel_Single_Open_LP",     "Single\n(Open)",       PAL["Single_Open"]),
        ("ConsModel_Comm_SAAC_LP",       "Community\n(SAAC)",    PAL["Community"]),
        ("ConsModel_Comm_OpenPool_LP",   "Community\n(OpenPool)",PAL["Comm_Open"]),
    ]),
    ("Monoculture ConsModel deletion (3-h minNetMILP)", [
        ("ConsModel_Single_SAAC_MILP",   "Single\n(SAAC)",       PAL["Single"]),
        ("ConsModel_Single_Open_MILP",   "Single\n(Open)",       PAL["Single_Open"]),
        ("ConsModel_Comm_SAAC_MILP",     "Community\n(SAAC)",    PAL["SPECTRA_MILP"]),
        ("ConsModel_Comm_OpenPool_MILP", "Community\n(OpenPool)",PAL["Comm_Open"]),
    ]),
]):
    ax = axes_s20[ax_i]
    vlist = []
    for idx_c, (ckey, clbl, col) in enumerate(c_cfg):
        v = cm_df[cm_df["Condition"] == ckey].sort_values("Strain")["F1_NonEX"].values
        vlist.append(v)
        bp = ax.boxplot([v], positions=[idx_c], widths=0.46, patch_artist=True, showfliers=False,
                        medianprops=dict(color=PAL["INK"] if col == PAL["Single_Open"] else "white", lw=1.6))
        bp["boxes"][0].set_facecolor(col)
        bp["boxes"][0].set_edgecolor(PAL["SPINE"])
        bp["boxes"][0].set_alpha(0.90)
    p_s20_holm = holm_adjust([w_1sided(vlist[0], vlist[2], "greater"), w_1sided(vlist[1], vlist[3], "greater")])
    print(f"  [SI S20 {fam_lbl}] Holm 1-sided (Single>Comm SAAC, Open): {[fmt_p(x) for x in p_s20_holm]}")
    top_cm = max(float(np.percentile(v, 75) + 1.5*(np.percentile(v,75)-np.percentile(v,25))) for v in vlist) + 0.038
    add_bracket(ax, 0, 2, top_cm, 0.020, p_s20_holm[0], star_fs=10.5)
    add_bracket(ax, 1, 3, top_cm + 0.070, 0.020, p_s20_holm[1], star_fs=10.5)
    style_ax(ax)
    ax.set_xticks(range(4))
    ax.set_xticklabels([c[1] for c in c_cfg], fontsize=8.8)
    ax.set_ylabel("F1-score (non-EX)")
    ax.set_ylim(0.0, top_cm + 0.16)
    ax.set_title(fam_lbl, loc="left", pad=6)
fig_s20.tight_layout()
fig_s20.savefig(f"{FIG_DIR}/fig_q43_consmodel_unbiased.pdf", bbox_inches="tight")
fig_s20.savefig(f"{FIG_DIR}/fig_q43_consmodel_unbiased.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig_s20)


# =============================================================================
# 4. PRINT ALL EXACT HOLM-ADJUSTED 1-SIDED P-VALUES FOR PROSE & TABLES
# =============================================================================
print("\n=== EXACT HOLM-BONFERRONI 1-SIDED SUMMARY FOR TEX UPDATES ===")
# CarveMe k=104 vs COMMIT (left-tailed: SPECTRA < COMMIT)
v_sp_lp = cvdf[cvdf["Method"] == "SPECTRA_Comm_BioOnly_LP"].sort_values("Strain")["AddedNonEX"].values
v_sp_mi = cvdf[cvdf["Method"] == "SPECTRA_Comm_BioOnly_MILP"].sort_values("Strain")["AddedNonEX"].values
md_safe = sio.loadmat(f"{Q43_ROOT}/pkg1_hcom_scaling/scaling_task_13_safeguarded.mat", simplify_cells=True)
md_act  = sio.loadmat(f"{Q43_ROOT}/pkg1_hcom_scaling/scaling_task_13_actual.mat", simplify_cells=True)
v_cm_safe = np.asarray(md_safe["cRes"]["sub"]["P100"]["addedNonExPerSpecies"], dtype=float)
v_cm_act  = np.asarray(md_act["cRes"]["sub"]["P100"]["addedNonExPerSpecies"], dtype=float)
p_c9 = holm_adjust([w_1sided(v_sp_lp, v_cm_safe, "less"), w_1sided(v_sp_lp, v_cm_act, "less")])
print("C9 CarveMe k=104 SPECTRA < COMMIT (Safeguarded, Actual) raw 1-sided:",
      w_1sided(v_sp_lp, v_cm_safe, "less"), w_1sided(v_sp_lp, v_cm_act, "less"), "Holm:", p_c9.tolist())

# ConsModel Table S24 exact Holm-adjusted 1-sided numbers
for solver, s_saac, c_saac, s_open, c_open in [
    ("LP",   "ConsModel_Single_SAAC_LP",   "ConsModel_Comm_SAAC_LP",   "ConsModel_Single_Open_LP",   "ConsModel_Comm_OpenPool_LP"),
    ("MILP", "ConsModel_Single_SAAC_MILP", "ConsModel_Comm_SAAC_MILP", "ConsModel_Single_Open_MILP", "ConsModel_Comm_OpenPool_MILP"),
]:
    ds_s = cm_df[cm_df["Condition"] == s_saac].sort_values("Strain")
    dc_s = cm_df[cm_df["Condition"] == c_saac].sort_values("Strain")
    ds_o = cm_df[cm_df["Condition"] == s_open].sort_values("Strain")
    dc_o = cm_df[cm_df["Condition"] == c_open].sort_values("Strain")
    p_add_h = holm_adjust([w_1sided(dc_s["AddedNonEX"], ds_s["AddedNonEX"], "less"),
                           w_1sided(dc_o["AddedNonEX"], ds_o["AddedNonEX"], "less")])
    p_f1_h  = holm_adjust([w_1sided(ds_s["F1_NonEX"], dc_s["F1_NonEX"], "greater"),
                           w_1sided(ds_o["F1_NonEX"], dc_o["F1_NonEX"], "greater")])
    print(f"ConsModel {solver}: Added(Comm<Single) Holm [SAAC, Open]={[fmt_p(x) for x in p_add_h]} | F1(Single>Comm) Holm={[fmt_p(x) for x in p_f1_h]}")

# Minimal Microbiome 9-species (n=8) & scaling (N=16) Holm-adjusted 1-sided
b9_csv = "/scratch/pavan/q_4_1/results/exp1_bench9_summary.csv"
if os.path.exists(b9_csv):
    b9 = pd.read_csv(b9_csv)
    print("Bench9 cols:", list(b9.columns))
    print(b9.to_string(index=False))
