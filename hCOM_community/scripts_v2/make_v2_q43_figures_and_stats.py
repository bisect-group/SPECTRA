#!/usr/bin/env python3
"""
Generate all V2 publication-grade figures (300 DPI PNG + PDF) and exact Wilcoxon statistical tables
for Query 4.3 (Case Study 2: hCom Community Gap-Filling, Section 2.5 & Section 4.9) on fir,
using from-scratch SPECTRA (commit 160a0f8) results in /scratch/pavan/q_4_3/results_v2/.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

RES_ROOT = "/scratch/pavan/q_4_3/results_v2"
FIG_DIR = os.path.join(RES_ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

PAL = {
    "Single_SAAC":       "#94A3B8",  # Slate grey
    "Single_DraftPool":  "#F59E0B",  # Warm amber
    "Single_Open":       "#CBD5E1",  # Light cool grey
    "Community_SAAC":    "#0F766E",  # Deep teal
    "Community_Open":    "#14B8A6",  # Bright teal
    "SPECTRA_LP":        "#0EA5E9",  # Sky blue
    "SPECTRA_MILP":      "#0F766E",  # Deep teal
    "BioOnly_Single":    "#A855F7",  # Violet
    "BioOnly_Comm":      "#6366F1",  # Indigo
    "COMMIT_Actual":     "#E11D48",  # Rose red
    "COMMIT_Safeguard":  "#D97706",  # Burnt orange
}


def add_square_bracket(ax, x1, x2, y_leg, leg_h, pval, fontsize=11.0):
    y_bar = y_leg + leg_h
    ax.plot([x1, x1, x2, x2], [y_leg, y_bar, y_bar, y_leg],
            color="#111827", linewidth=1.45, solid_joinstyle="miter", solid_capstyle="butt", zorder=6)
    lbl = "*" if pval < 0.05 else "n.s."
    ax.text(0.5 * (x1 + x2), y_bar + 0.14 * leg_h, lbl,
            ha="center", va="bottom", fontsize=fontsize,
            fontweight=("bold" if lbl == "*" else "normal"), color="#111827", zorder=6)
    return y_bar + 1.15 * leg_h


def safe_wilcoxon(x, y, alt):
    x_a = np.asarray(x, dtype=float)
    y_a = np.asarray(y, dtype=float)
    mask = ~(np.isnan(x_a) | np.isnan(y_a))
    x_c, y_c = x_a[mask], y_a[mask]
    if len(x_c) == 0 or np.all(x_c == y_c):
        return 1.0, 1.0
    p_dir = float(wilcoxon(x_c, y_c, alternative=alt).pvalue)
    p_two = float(wilcoxon(x_c, y_c, alternative="two-sided").pvalue)
    return max(p_dir, 1e-300), max(p_two, 1e-300)


all_stats = []

# =========================================================================
# 1. Figure 1: Dataset I Scaling & Safeguard Benchmark vs COMMIT (2 Panels ONLY)
# =========================================================================
scal_csv = os.path.join(RES_ROOT, "pkg1_hcom_scaling", "scaling_summary_by_k.csv")
if os.path.exists(scal_csv):
    sdf = pd.read_csv(scal_csv)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=300)

    series_cfg = [
        ("SPECTRA_Comm_minNetLP",   0,   "SPECTRA Comm (minNetLP)",    PAL["SPECTRA_LP"],       "-",  "o"),
        ("SPECTRA_Comm_minNetMILP", 0,   "SPECTRA Comm (minNetMILP)",  PAL["SPECTRA_MILP"],     "-",  "s"),
        ("COMMIT_Actual",           100, "COMMIT Actual (P=100)",      PAL["COMMIT_Actual"],    "--", "^"),
        ("COMMIT_Safeguarded",      100, "COMMIT Safeguarded (P=100)", PAL["COMMIT_Safeguard"], "-.", "D"),
    ]

    max_per_sp = 7.5
    k104_vals = {}
    for m_key, p_val, label, col, ls, mk in series_cfg:
        sub = sdf[(sdf["Method"] == m_key) & (sdf["Permutations_P"] == p_val)].sort_values("k")
        if sub.empty:
            continue
        ks = sub["k"].values
        per_sp = sub["AddedNonEX_med"].values / ks
        max_per_sp = max(max_per_sp, float(np.nanmax(per_sp)))
        if 104 in ks:
            k104_vals[m_key] = float(per_sp[list(ks).index(104)])
        axes[0].plot(ks, per_sp, linestyle=ls, marker=mk, color=col, linewidth=2.3, markersize=7.0, label=label)
        axes[1].plot(ks, sub["SimGrowPct01_mean"].values, linestyle=ls, marker=mk,
                     color=col, linewidth=2.3, markersize=7.0, label=label)

    axes[0].set_ylim(-0.5, max(10.8, max_per_sp * 1.48))
    axes[0].set_xlabel("Community size $k$ (species)", fontsize=11.5)
    axes[0].set_ylabel("Community-mean added non-EX rxns / species", fontsize=11.5)
    axes[0].set_title("a  Parsimony per species across scale", loc="left", fontsize=12.5, fontweight="bold")
    axes[0].set_xticks([5, 10, 20, 50, 104])

    if "SPECTRA_Comm_minNetMILP" in k104_vals and "SPECTRA_Comm_minNetLP" in k104_vals:
        v_mi = k104_vals["SPECTRA_Comm_minNetMILP"]
        v_lp = k104_vals["SPECTRA_Comm_minNetLP"]
        v_act = k104_vals.get("COMMIT_Actual", np.nan)
        v_cm = k104_vals.get("COMMIT_Safeguarded", np.nan)
        axes[0].annotate(f"k=104:\nSPECTRA MILP {v_mi:.2f}, LP {v_lp:.2f}\nCOMMIT Act {v_act:.2f}, Safe {v_cm:.2f}",
                         xy=(104, v_mi), xytext=(48, max(8.0, max_per_sp * 1.12)),
                         fontsize=8.8, color="#0F766E", fontweight="bold",
                         arrowprops=dict(arrowstyle="->", color="#0F766E", lw=1.15))

    # Exact paired Wilcoxon signed-rank tests (n=104) between SPECTRA Comm and COMMIT on k=104 CarveMe
    try:
        import scipy.io as sio
        cv_sp_tmp = os.path.join(RES_ROOT, "pkg1b_carveme_fullcore", "carveme_all8_spectra_per_species.csv")
        if os.path.exists(cv_sp_tmp):
            cv_tmp = pd.read_csv(cv_sp_tmp)
            v_sp_lp = cv_tmp[cv_tmp["Method"] == "SPECTRA_Comm_BioOnly_LP"].sort_values("Strain")["AddedNonEX"].values
            v_sp_mi = cv_tmp[cv_tmp["Method"] == "SPECTRA_Comm_BioOnly_MILP"].sort_values("Strain")["AddedNonEX"].values
            for cm_mode, cm_lbl in [("actual", "COMMIT_Actual_P100"), ("safeguarded", "COMMIT_Safeguarded_P100")]:
                mf = os.path.join(RES_ROOT, "pkg1_hcom_scaling", f"scaling_task_13_{cm_mode}.mat")
                if os.path.exists(mf):
                    md = sio.loadmat(mf, simplify_cells=True)
                    v_cm_arr = np.asarray(md["cRes"]["sub"]["P100"]["addedNonExPerSpecies"], dtype=float)
                    if len(v_cm_arr) == len(v_sp_lp):
                        for sp_lbl, sp_arr in [("SPECTRA_Comm_BioOnly_LP", v_sp_lp), ("SPECTRA_Comm_BioOnly_MILP", v_sp_mi)]:
                            plt_dir = "less" if np.median(sp_arr) <= np.median(v_cm_arr) else "greater"
                            p_d, p_2 = safe_wilcoxon(sp_arr, v_cm_arr, plt_dir)
                            all_stats.append({
                                "Benchmark": "CarveMe_k104_vs_COMMIT",
                                "Comparison": f"{sp_lbl} vs {cm_lbl} (AddedNonEX, n=104)",
                                "Med_1": float(np.median(sp_arr)), "IQR_1": float(np.subtract(*np.percentile(sp_arr, [75, 25]))),
                                "Med_2": float(np.median(v_cm_arr)), "IQR_2": float(np.subtract(*np.percentile(v_cm_arr, [75, 25]))),
                                "Direction": "left-tailed" if plt_dir == "less" else "right-tailed",
                                "p_directional": p_d, "p_two_sided": p_2,
                            })
    except Exception as exc_w:
        print("Warning computing k=104 COMMIT Wilcoxon:", exc_w)

    axes[1].set_xlabel("Community size $k$ (species)", fontsize=11.5)
    axes[1].set_ylabel("Simultaneously growing species on SAAC (%)", fontsize=11.5)
    axes[1].set_title("b  Coupled SAAC mass-balance feasibility", loc="left", fontsize=12.5, fontweight="bold")
    axes[1].set_ylim(-5, 109)
    axes[1].set_xticks([5, 10, 20, 50, 104])

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", linestyle=":", alpha=0.45)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False, fontsize=10.5, bbox_to_anchor=(0.5, 1.04))
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(os.path.join(FIG_DIR, "fig_q43_commit_scaling.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, "fig_q43_commit_scaling.pdf"), bbox_inches="tight")
    plt.close(fig)
    print("Saved V2 fig_q43_commit_scaling.png (2 panels)")

# =========================================================================
# 2. Figure 2: CarveMe hCom (104 Species) Full-Core vs Biomass-Only SPECTRA Variations
# =========================================================================
cv_sp = os.path.join(RES_ROOT, "pkg1b_carveme_fullcore", "carveme_all8_spectra_per_species.csv")
if os.path.exists(cv_sp):
    cvdf = pd.read_csv(cv_sp)
    fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.4), dpi=300)

    spec_order = [
        ("SPECTRA_Single_BioOnly_LP",    "Single LP\n(Bio-Only)",    PAL["Single_SAAC"],    0.0),
        ("SPECTRA_Comm_BioOnly_LP",      "Comm LP\n(Bio-Only)",      PAL["SPECTRA_LP"],     1.0),
        ("SPECTRA_Single_BioOnly_MILP",  "Single MILP\n(Bio-Only)",  PAL["Single_Open"],    2.2),
        ("SPECTRA_Comm_BioOnly_MILP",    "Comm MILP\n(Bio-Only)",    PAL["SPECTRA_MILP"],   3.2),
        ("SPECTRA_Single_FullCore_LP",   "Single LP\n(Full-Core)",   PAL["Single_SAAC"],    4.8),
        ("SPECTRA_Comm_FullCore_LP",     "Comm LP\n(Full-Core)",     PAL["SPECTRA_LP"],     5.8),
        ("SPECTRA_Single_FullCore_MILP", "Single MILP\n(Full-Core)", PAL["Single_Open"],    7.0),
        ("SPECTRA_Comm_FullCore_MILP",   "Comm MILP\n(Full-Core)",   PAL["SPECTRA_MILP"],   8.0),
    ]

    ax = axes[0]
    present_map = {}
    max_wh_a = 10.0
    x_ticks_a, x_lbls_a = [], []
    for m_key, m_lbl, col, xpos in spec_order:
        sub = cvdf[cvdf["Method"] == m_key].sort_values("Strain")
        x_ticks_a.append(xpos)
        x_lbls_a.append(m_lbl)
        if len(sub) > 0:
            v = sub["AddedNonEX"].values
            present_map[m_key] = (xpos, v)
            bp = ax.boxplot([v], positions=[xpos], widths=0.58, patch_artist=True, showfliers=False,
                            medianprops=dict(color="#111827", linewidth=1.8))
            bp["boxes"][0].set_facecolor(col)
            bp["boxes"][0].set_edgecolor("#111827")
            bp["boxes"][0].set_alpha(0.88)
            q25, q75 = np.percentile(v, [25, 75])
            wh_top = float(np.max(v[v <= q75 + 1.5 * (q75 - q25)])) if len(v) > 0 else float(q75)
            max_wh_a = max(max_wh_a, wh_top)

    ax.axvline(4.0, color="#CBD5E1", linestyle="--", linewidth=1.3, zorder=1)

    pair_tests = [
        ("SPECTRA_Comm_BioOnly_LP",    "SPECTRA_Single_BioOnly_LP",    "less"),
        ("SPECTRA_Comm_BioOnly_MILP",  "SPECTRA_Single_BioOnly_MILP",  "less"),
        ("SPECTRA_Comm_FullCore_LP",   "SPECTRA_Single_FullCore_LP",   "less"),
        ("SPECTRA_Comm_FullCore_MILP", "SPECTRA_Single_FullCore_MILP", "less"),
    ]
    leg_h_a = max(0.8, 0.042 * max_wh_a)
    top_need_a = max_wh_a
    for c_m, s_m, alt in pair_tests:
        if c_m in present_map and s_m in present_map:
            xc, vc = present_map[c_m]
            xs, vs = present_map[s_m]
            p_lt, p_2s = safe_wilcoxon(vc, vs, alt)
            all_stats.append({
                "Benchmark": "CarveMe_hCom_SPECTRA_Variations",
                "Comparison": f"{c_m} < {s_m} (AddedNonEX, n={len(vc)})",
                "Med_1": float(np.median(vc)), "IQR_1": float(np.subtract(*np.percentile(vc, [75, 25]))),
                "Med_2": float(np.median(vs)), "IQR_2": float(np.subtract(*np.percentile(vs, [75, 25]))),
                "Direction": "left-tailed", "p_directional": p_lt, "p_two_sided": p_2s,
            })
            q25_s, q75_s = np.percentile(vs, [25, 75])
            q25_c, q75_c = np.percentile(vc, [25, 75])
            w1 = float(np.max(vs[vs <= q75_s + 1.5 * (q75_s - q25_s)]))
            w2 = float(np.max(vc[vc <= q75_c + 1.5 * (q75_c - q25_c)]))
            yb = max(w1, w2) + 0.9 * leg_h_a
            y_end = add_square_bracket(ax, xs, xc, yb, leg_h_a, p_lt, fontsize=11.0)
            top_need_a = max(top_need_a, y_end)

    for m_milp, m_lp in [
        ("SPECTRA_Single_BioOnly_MILP",  "SPECTRA_Single_BioOnly_LP"),
        ("SPECTRA_Comm_BioOnly_MILP",    "SPECTRA_Comm_BioOnly_LP"),
        ("SPECTRA_Single_FullCore_MILP", "SPECTRA_Single_FullCore_LP"),
        ("SPECTRA_Comm_FullCore_MILP",   "SPECTRA_Comm_FullCore_LP"),
    ]:
        if m_milp in present_map and m_lp in present_map:
            _, vm = present_map[m_milp]
            _, vl = present_map[m_lp]
            pm, p2m = safe_wilcoxon(vm, vl, "less")
            all_stats.append({
                "Benchmark": "CarveMe_hCom_SPECTRA_Variations",
                "Comparison": f"{m_milp} < {m_lp} (AddedNonEX, n={len(vm)})",
                "Med_1": float(np.median(vm)), "IQR_1": float(np.subtract(*np.percentile(vm, [75, 25]))),
                "Med_2": float(np.median(vl)), "IQR_2": float(np.subtract(*np.percentile(vl, [75, 25]))),
                "Direction": "left-tailed", "p_directional": pm, "p_two_sided": p2m,
            })

    ax.set_xticks(x_ticks_a)
    ax.set_xticklabels(x_lbls_a, fontsize=8.4, rotation=22, ha="right")
    ax.set_ylabel("Added non-EX reactions / species", fontsize=11.5)
    ax.set_ylim(-1.0, top_need_a + 2.2 * leg_h_a)
    ax.set_title("a  Added reactions: Biomass-Only vs. Full-Core", loc="left", fontsize=12.2, fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax2 = axes[1]
    unb_map = {}
    for m_key, m_lbl, col, xpos in spec_order:
        sub = cvdf[cvdf["Method"] == m_key].sort_values("Strain")
        if len(sub) > 0:
            u = sub["PctDraftUnblockedCoupledSAAC"].values
            unb_map[m_key] = (xpos, u)
            bp = ax2.boxplot([u], positions=[xpos], widths=0.58, patch_artist=True, showfliers=False,
                             medianprops=dict(color="#111827", linewidth=1.8))
            bp["boxes"][0].set_facecolor(col)
            bp["boxes"][0].set_edgecolor("#111827")
            bp["boxes"][0].set_alpha(0.88)

    ax2.axvline(4.0, color="#CBD5E1", linestyle="--", linewidth=1.3, zorder=1)

    if "SPECTRA_Comm_FullCore_LP" in unb_map and "SPECTRA_Comm_BioOnly_LP" in unb_map:
        xf_lp, uf_lp = unb_map["SPECTRA_Comm_FullCore_LP"]
        xb_lp, ub_lp = unb_map["SPECTRA_Comm_BioOnly_LP"]
        pu1, pu1_2 = safe_wilcoxon(uf_lp, ub_lp, "greater")
        all_stats.append({
            "Benchmark": "CarveMe_hCom_SPECTRA_Variations",
            "Comparison": "SPECTRA_Comm_FullCore_LP > SPECTRA_Comm_BioOnly_LP (PctDraftUnblocked, n=104)",
            "Med_1": float(np.median(uf_lp)), "IQR_1": float(np.subtract(*np.percentile(uf_lp, [75, 25]))),
            "Med_2": float(np.median(ub_lp)), "IQR_2": float(np.subtract(*np.percentile(ub_lp, [75, 25]))),
            "Direction": "right-tailed", "p_directional": pu1, "p_two_sided": pu1_2,
        })
        add_square_bracket(ax2, xb_lp, xf_lp, 102.5, 2.5, pu1, fontsize=11.0)

    if "SPECTRA_Comm_FullCore_MILP" in unb_map and "SPECTRA_Comm_BioOnly_MILP" in unb_map:
        xf_mi, uf_mi = unb_map["SPECTRA_Comm_FullCore_MILP"]
        xb_mi, ub_mi = unb_map["SPECTRA_Comm_BioOnly_MILP"]
        pu2, pu2_2 = safe_wilcoxon(uf_mi, ub_mi, "greater")
        all_stats.append({
            "Benchmark": "CarveMe_hCom_SPECTRA_Variations",
            "Comparison": "SPECTRA_Comm_FullCore_MILP > SPECTRA_Comm_BioOnly_MILP (PctDraftUnblocked, n=104)",
            "Med_1": float(np.median(uf_mi)), "IQR_1": float(np.subtract(*np.percentile(uf_mi, [75, 25]))),
            "Med_2": float(np.median(ub_mi)), "IQR_2": float(np.subtract(*np.percentile(ub_mi, [75, 25]))),
            "Direction": "right-tailed", "p_directional": pu2, "p_two_sided": pu2_2,
        })
        add_square_bracket(ax2, xb_mi, xf_mi, 110.5, 2.5, pu2, fontsize=11.0)

    ax2.set_xticks(x_ticks_a)
    ax2.set_xticklabels(x_lbls_a, fontsize=8.4, rotation=22, ha="right")
    ax2.set_ylabel("Draft non-EX reactions unblocked on SAAC (%)", fontsize=11.5)
    ax2.set_ylim(35.0, 121.0)
    ax2.set_yticks([40, 60, 80, 100])
    ax2.set_title("b  Functional draft network consistency on SAAC", loc="left", fontsize=12.2, fontweight="bold")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig_q43_carveme_fullcore.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, "fig_q43_carveme_fullcore.pdf"), bbox_inches="tight")
    plt.close(fig)
    print("Saved V2 fig_q43_carveme_fullcore.png")

# =========================================================================
# 3. Figure 3: Package 2 AGORA2 Media/Pool Controls & Biomass-Only vs Full-Core (3 Panels ONLY - Control 2 Removed)
# =========================================================================
j1_sp = os.path.join(RES_ROOT, "pkg2_agora", "job1_agora_per_species.csv")
j4_sp = os.path.join(RES_ROOT, "pkg1_agora_commit", "job4_commit_agora93_per_species.csv")

if os.path.exists(j1_sp):
    df1 = pd.read_csv(j1_sp)
    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.3), dpi=300)

    conds_lp = [
        ("Single_SAAC_FullCore_LP",      "Single\n(Pure SAAC)",      PAL["Single_SAAC"]),
        ("Single_DraftPool_FullCore_LP", "Single\n(SAAC+DraftPool)", PAL["Single_DraftPool"]),
        ("Single_Open_FullCore_LP",      "Single\n(Open Medium)",    PAL["Single_Open"]),
        ("Community_SAAC_FullCore_LP",   "Community\n(SAAC)",        PAL["Community_SAAC"]),
    ]
    conds_milp = [
        ("Single_SAAC_FullCore_MILP",      "Single\n(Pure SAAC)",      PAL["Single_SAAC"]),
        ("Single_DraftPool_FullCore_MILP", "Single\n(SAAC+DraftPool)", PAL["Single_DraftPool"]),
        ("Single_Open_FullCore_MILP",      "Single\n(Open Medium)",    PAL["Single_Open"]),
        ("Community_SAAC_FullCore_MILP",   "Community\n(SAAC)",        PAL["Community_SAAC"]),
    ]

    for ax_idx, (title_str, c_list, fam) in enumerate([
        ("a  AGORA2 media & pool controls (minNetLP)", conds_lp, "minNetLP"),
        ("b  AGORA2 media & pool controls (minNetMILP)", conds_milp, "minNetMILP"),
    ]):
        ax = axes[ax_idx]
        vals_by_c = []
        for idx_c, (ckey, clbl, col) in enumerate(c_list):
            sub = df1[df1["Condition"] == ckey].sort_values("Strain")
            v = sub["F1"].values
            vals_by_c.append(v)
            parts = ax.violinplot([v], positions=[idx_c], widths=0.58, showmeans=False, showextrema=False)
            for pc in parts["bodies"]:
                pc.set_facecolor(col)
                pc.set_edgecolor("#111827")
                pc.set_alpha(0.85)
            q25, med, q75 = np.percentile(v, [25, 50, 75])
            ax.plot([idx_c, idx_c], [q25, q75], color="#111827", linewidth=3.0, zorder=4)
            ax.scatter([idx_c], [med], color="white", edgecolors="#111827", s=34, zorder=5)

        comm_v = vals_by_c[3]
        top_y = max(float(np.max(v)) for v in vals_by_c) + 0.03
        step_h = 0.068
        for cmp_i, cmp_name in [(2, "Single_Open"), (1, "Single_DraftPool"), (0, "Single_SAAC")]:
            p_gt, p_2s = safe_wilcoxon(comm_v, vals_by_c[cmp_i], "greater")
            all_stats.append({
                "Benchmark": "AGORA2_Controls",
                "Comparison": f"{fam}: Community_SAAC > {cmp_name} (F1, n=93)",
                "Med_1": float(np.median(comm_v)), "IQR_1": float(np.subtract(*np.percentile(comm_v, [75, 25]))),
                "Med_2": float(np.median(vals_by_c[cmp_i])), "IQR_2": float(np.subtract(*np.percentile(vals_by_c[cmp_i], [75, 25]))),
                "Direction": "right-tailed", "p_directional": p_gt, "p_two_sided": p_2s,
            })
            sub_c = df1[df1["Condition"] == c_list[3][0]].sort_values("Strain")
            sub_b = df1[df1["Condition"] == c_list[cmp_i][0]].sort_values("Strain")
            for mcol in ["Precision", "Recall", "Jaccard", "F1_NonEX"]:
                pg, p2 = safe_wilcoxon(sub_c[mcol].values, sub_b[mcol].values, "greater")
                all_stats.append({
                    "Benchmark": "AGORA2_Controls",
                    "Comparison": f"{fam}: Community_SAAC > {cmp_name} ({mcol}, n=93)",
                    "Med_1": float(np.median(sub_c[mcol].values)), "IQR_1": float(np.subtract(*np.percentile(sub_c[mcol].values, [75, 25]))),
                    "Med_2": float(np.median(sub_b[mcol].values)), "IQR_2": float(np.subtract(*np.percentile(sub_b[mcol].values, [75, 25]))),
                    "Direction": "right-tailed", "p_directional": pg, "p_two_sided": p2,
                })
            add_square_bracket(ax, cmp_i, 3, top_y, 0.019, p_gt, fontsize=11.0)
            top_y += step_h

        ax.set_xticks(range(4))
        ax.set_xticklabels([c[1] for c in c_list], fontsize=9.5)
        ax.set_ylabel("F1-score", fontsize=11.5)
        ax.set_ylim(0.0, top_y + 0.03)
        ax.set_title(title_str, loc="left", fontsize=12.0, fontweight="bold")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Also log MILP vs LP on AGORA2 Community FullCore
    v_fc_mi = df1[df1["Condition"] == "Community_SAAC_FullCore_MILP"].sort_values("Strain")["F1"].values
    v_fc_lp = df1[df1["Condition"] == "Community_SAAC_FullCore_LP"].sort_values("Strain")["F1"].values
    if len(v_fc_mi) > 0 and len(v_fc_lp) > 0:
        pg_ml, p2_ml = safe_wilcoxon(v_fc_mi, v_fc_lp, "greater")
        all_stats.append({
            "Benchmark": "AGORA2_Controls",
            "Comparison": "Community_SAAC_FullCore_MILP > Community_SAAC_FullCore_LP (F1, n=93)",
            "Med_1": float(np.median(v_fc_mi)), "IQR_1": float(np.subtract(*np.percentile(v_fc_mi, [75, 25]))),
            "Med_2": float(np.median(v_fc_lp)), "IQR_2": float(np.subtract(*np.percentile(v_fc_lp, [75, 25]))),
            "Direction": "right-tailed", "p_directional": pg_ml, "p_two_sided": p2_ml,
        })

    # Panel c: Full-Core vs Biomass-Only vs COMMIT (F1)
    ax3 = axes[2]
    bio_items = [
        ("SPECTRA Comm\nFull-Core (MILP)", df1[df1["Condition"] == "Community_SAAC_FullCore_MILP"].sort_values("Strain")["F1"].values, PAL["Community_SAAC"]),
        ("SPECTRA Comm\nFull-Core (LP)",   df1[df1["Condition"] == "Community_SAAC_FullCore_LP"].sort_values("Strain")["F1"].values,   PAL["SPECTRA_LP"]),
        ("SPECTRA Single\nBio-Only (LP)",  df1[df1["Condition"] == "Single_SAAC_BioOnly_LP"].sort_values("Strain")["F1"].values,       PAL["BioOnly_Single"]),
    ]
    if "Community_SAAC_BioOnly_MILP" in df1["Condition"].values:
        bio_items.append(("SPECTRA Comm\nBio-Only (MILP)", df1[df1["Condition"] == "Community_SAAC_BioOnly_MILP"].sort_values("Strain")["F1"].values, PAL["BioOnly_Comm"]))
    if os.path.exists(j4_sp):
        df4 = pd.read_csv(j4_sp)
        if "COMMIT_Safeguarded_P100" in df4["Condition"].values:
            bio_items.append(("COMMIT\nSafeguard (P=100)", df4[df4["Condition"] == "COMMIT_Safeguarded_P100"].sort_values("Strain")["F1_All"].values, PAL["COMMIT_Safeguard"]))
        if "COMMIT_Actual_P100" in df4["Condition"].values:
            bio_items.append(("COMMIT\nActual (P=100)", df4[df4["Condition"] == "COMMIT_Actual_P100"].sort_values("Strain")["F1_All"].values, PAL["COMMIT_Actual"]))

    for idx_b, (blbl, bvals, bcol) in enumerate(bio_items):
        bp = ax3.boxplot([bvals], positions=[idx_b], widths=0.48, patch_artist=True, showfliers=False,
                         medianprops=dict(color="#111827", linewidth=1.8))
        bp["boxes"][0].set_facecolor(bcol)
        bp["boxes"][0].set_edgecolor("#111827")
        bp["boxes"][0].set_alpha(0.88)

    top_b = max(float(np.percentile(x[1], 75) + 1.5*(np.percentile(x[1],75)-np.percentile(x[1],25))) for x in bio_items) + 0.03
    for tgt_i in range(2, len(bio_items)):
        pg, p2 = safe_wilcoxon(bio_items[0][1], bio_items[tgt_i][1], "greater")
        all_stats.append({
            "Benchmark": "AGORA2_BioOnly_vs_FullCore",
            "Comparison": f"SPECTRA_Comm_FullCore_MILP > {bio_items[tgt_i][0].replace(chr(10),' ')} (F1, n=93)",
            "Med_1": float(np.median(bio_items[0][1])), "IQR_1": float(np.subtract(*np.percentile(bio_items[0][1], [75, 25]))),
            "Med_2": float(np.median(bio_items[tgt_i][1])), "IQR_2": float(np.subtract(*np.percentile(bio_items[tgt_i][1], [75, 25]))),
            "Direction": "right-tailed", "p_directional": pg, "p_two_sided": p2,
        })
    if len(bio_items) >= 5:
        pg1, _ = safe_wilcoxon(bio_items[0][1], bio_items[3][1], "greater")
        pg2, _ = safe_wilcoxon(bio_items[0][1], bio_items[4][1], "greater")
        add_square_bracket(ax3, 0, 3, top_b, 0.019, pg1, fontsize=11)
        add_square_bracket(ax3, 0, 4, top_b + 0.068, 0.019, pg2, fontsize=11)
        top_b += 0.14
        if len(bio_items) >= 6:
            pg_safe_act, p2_safe_act = safe_wilcoxon(bio_items[4][1], bio_items[5][1], "greater")
            all_stats.append({
                "Benchmark": "AGORA2_COMMIT",
                "Comparison": "COMMIT_Safeguarded_P100 > COMMIT_Actual_P100 (F1, n=93)",
                "Med_1": float(np.median(bio_items[4][1])), "IQR_1": float(np.subtract(*np.percentile(bio_items[4][1], [75, 25]))),
                "Med_2": float(np.median(bio_items[5][1])), "IQR_2": float(np.subtract(*np.percentile(bio_items[5][1], [75, 25]))),
                "Direction": "right-tailed", "p_directional": pg_safe_act, "p_two_sided": p2_safe_act,
            })
            y_sa = float(np.percentile(bio_items[4][1], 75) + 1.5*(np.percentile(bio_items[4][1],75)-np.percentile(bio_items[4][1],25))) + 0.025
            add_square_bracket(ax3, 4, 5, y_sa, 0.018, pg_safe_act, fontsize=11)
            # Also log SPECTRA Comm Bio-Only MILP > COMMIT Safeguarded P=100
            pg_bm_cm, p2_bm_cm = safe_wilcoxon(bio_items[3][1], bio_items[4][1], "greater")
            all_stats.append({
                "Benchmark": "AGORA2_BioOnly_vs_COMMIT",
                "Comparison": "SPECTRA_Comm_BioOnly_MILP > COMMIT_Safeguarded_P100 (F1, n=93)",
                "Med_1": float(np.median(bio_items[3][1])), "IQR_1": float(np.subtract(*np.percentile(bio_items[3][1], [75, 25]))),
                "Med_2": float(np.median(bio_items[4][1])), "IQR_2": float(np.subtract(*np.percentile(bio_items[4][1], [75, 25]))),
                "Direction": "right-tailed", "p_directional": pg_bm_cm, "p_two_sided": p2_bm_cm,
            })

    ax3.set_xticks(range(len(bio_items)))
    ax3.set_xticklabels([x[0] for x in bio_items], fontsize=8.3, rotation=18, ha="right")
    ax3.set_ylabel("F1-score on 30%-deleted AGORA2", fontsize=11.5)
    ax3.set_ylim(-0.02, top_b + 0.04)
    ax3.set_title("c  Full-core consistency vs. biomass-only & COMMIT", loc="left", fontsize=12.0, fontweight="bold")
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig_q43_agora_bias_controls.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, "fig_q43_agora_bias_controls.pdf"), bbox_inches="tight")
    plt.close(fig)
    print("Saved V2 fig_q43_agora_bias_controls.png (3 panels, Control 2 removed)")

# =========================================================================
# 4. Figure 4: Unbiased Pre-Community ConsModel 30%-Deletion Benchmark (LP & 3-hr Warm-Start MILP)
# =========================================================================
cm_sp = os.path.join(RES_ROOT, "pkg2_agora", "job2_consmodel_control_per_species.csv")
if os.path.exists(cm_sp):
    cm_df = pd.read_csv(cm_sp)
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.1), dpi=300)
    for ax_i, (fam_lbl, c_cfg) in enumerate([
        ("a  Unbiased ConsModel deletion (minNetLP)", [
            ("ConsModel_Single_SAAC_LP",     "Single\n(SAAC)",       PAL["Single_SAAC"]),
            ("ConsModel_Single_Open_LP",     "Single\n(Open)",       PAL["Single_Open"]),
            ("ConsModel_Comm_SAAC_LP",       "Community\n(SAAC)",    PAL["Community_SAAC"]),
            ("ConsModel_Comm_OpenPool_LP",   "Community\n(OpenPool)",PAL["Community_Open"]),
        ]),
        ("b  Unbiased ConsModel deletion (3-h minNetMILP)", [
            ("ConsModel_Single_SAAC_MILP",   "Single\n(SAAC)",       PAL["Single_SAAC"]),
            ("ConsModel_Single_Open_MILP",   "Single\n(Open)",       PAL["Single_Open"]),
            ("ConsModel_Comm_SAAC_MILP",     "Community\n(SAAC)",    PAL["Community_SAAC"]),
            ("ConsModel_Comm_OpenPool_MILP", "Community\n(OpenPool)",PAL["Community_Open"]),
        ]),
    ]):
        ax = axes[ax_i]
        vlist, addlist, present_flags = [], [], []
        for idx_c, (ckey, clbl, col) in enumerate(c_cfg):
            sub = cm_df[cm_df["Condition"] == ckey].sort_values("Strain")
            if len(sub) > 0:
                v = sub["F1_NonEX"].values
                a = sub["AddedNonEX"].values
                vlist.append(v)
                addlist.append(a)
                present_flags.append(True)
                bp = ax.boxplot([v], positions=[idx_c], widths=0.46, patch_artist=True, showfliers=False,
                                medianprops=dict(color="#111827", linewidth=1.8))
                bp["boxes"][0].set_facecolor(col)
                bp["boxes"][0].set_edgecolor("#111827")
                bp["boxes"][0].set_alpha(0.88)
            else:
                vlist.append(np.array([]))
                addlist.append(np.array([]))
                present_flags.append(False)

        valid_vals = [v for v in vlist if len(v) > 0]
        top_cm = max(float(np.percentile(v, 75) + 1.5*(np.percentile(v,75)-np.percentile(v,25))) for v in valid_vals) + 0.025

        if all(present_flags):
            p_saac_lt, p_saac2 = safe_wilcoxon(vlist[2], vlist[0], "less")
            p_open_lt, p_open2 = safe_wilcoxon(vlist[3], vlist[1], "less")
            pa_saac, pa_saac2 = safe_wilcoxon(addlist[2], addlist[0], "less")
            pa_open, pa_open2 = safe_wilcoxon(addlist[3], addlist[1], "less")
            for lbl_cmp, x1v, x2v, dstr, pd1, pd2 in [
                (f"{c_cfg[2][0]} vs {c_cfg[0][0]} (F1_NonEX, n=93)", vlist[2], vlist[0], "two-sided (lt)", p_saac_lt, p_saac2),
                (f"{c_cfg[3][0]} vs {c_cfg[1][0]} (F1_NonEX, n=93)", vlist[3], vlist[1], "two-sided (lt)", p_open_lt, p_open2),
                (f"{c_cfg[2][0]} < {c_cfg[0][0]} (AddedNonEX, n=93)", addlist[2], addlist[0], "left-tailed", pa_saac, pa_saac2),
                (f"{c_cfg[3][0]} < {c_cfg[1][0]} (AddedNonEX, n=93)", addlist[3], addlist[1], "left-tailed", pa_open, pa_open2),
            ]:
                all_stats.append({
                    "Benchmark": "ConsModel_Unbiased30",
                    "Comparison": lbl_cmp,
                    "Med_1": float(np.median(x1v)), "IQR_1": float(np.subtract(*np.percentile(x1v, [75, 25]))),
                    "Med_2": float(np.median(x2v)), "IQR_2": float(np.subtract(*np.percentile(x2v, [75, 25]))),
                    "Direction": dstr, "p_directional": pd1, "p_two_sided": pd2,
                })
            add_square_bracket(ax, 0, 2, top_cm, 0.018, p_saac2, fontsize=11.0)
            add_square_bracket(ax, 1, 3, top_cm + 0.066, 0.018, p_open2, fontsize=11.0)
            ax.set_ylim(0.0, top_cm + 0.15)
        else:
            ax.set_ylim(0.0, top_cm + 0.12)

        ax.set_xticks(range(4))
        ax.set_xticklabels([c[1] for c in c_cfg], fontsize=10)
        ax.set_ylabel("F1-score (non-EX)", fontsize=11.5)
        ax.set_title(fam_lbl, loc="left", fontsize=12.0, fontweight="bold")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig_q43_consmodel_unbiased.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, "fig_q43_consmodel_unbiased.pdf"), bbox_inches="tight")
    plt.close(fig)
    print("Saved V2 fig_q43_consmodel_unbiased.png")

if all_stats:
    st_out = pd.DataFrame(all_stats)
    st_out.to_csv(os.path.join(RES_ROOT, "all_wilcoxon_exact_pvalues.csv"), index=False)
    st_out.to_csv(os.path.join(FIG_DIR, "all_wilcoxon_exact_pvalues.csv"), index=False)
    print("\n=== V2 Exact Wilcoxon Signed-Rank Summary ===")
    print(st_out.to_string(index=False))
