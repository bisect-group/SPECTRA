#!/usr/bin/env python3
"""Generate publication-ready performance plots & exact Wilcoxon statistics on fir
for all 6 AGORA2 30% random reaction removal runs:
  - fastGapFill (unweighted N=7,302 & CLEAN-weighted N=6,488)
  - minNetLP    (unweighted N=7,302 & CLEAN-weighted N=6,488)
  - minNetMILP  (unweighted N=7,302 & CLEAN-weighted N=6,488)
"""
import math
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

BASE_DIR = os.path.expanduser("~/scratch/q_4_2")
RES_DIR = os.path.join(BASE_DIR, "results_30del")
PLOT_DIR = os.path.join(RES_DIR, "plots")
os.makedirs(PLOT_DIR, exist_ok=True)


def exact_wilcoxon(x, y, alternative="two-sided"):
    """Compute Wilcoxon signed-rank test and avoid float64 p=0 underflow via normal tail."""
    d = np.asarray(x, dtype=np.float64) - np.asarray(y, dtype=np.float64)
    mask = np.isfinite(d) & (d != 0.0)
    d_nz = d[mask]
    if d_nz.size == 0:
        return 1.0, "1.0", 0.0, 0.0
    res = stats.wilcoxon(d_nz, alternative=alternative, method="approx")
    p = float(res.pvalue)
    z = float(getattr(res, "zstatistic", np.nan))
    med_diff = float(np.nanmedian(d))
    iqr_diff = float(np.nanpercentile(d, 75) - np.nanpercentile(d, 25))

    if p > 0.0 and math.isfinite(p):
        if p < 1e-4:
            exp10 = math.floor(math.log10(p))
            mant = p / (10.0 ** exp10)
            p_str = f"{mant:.2f}e{exp10}"
        else:
            p_str = f"{p:.4g}"
        return p, p_str, med_diff, iqr_diff

    if math.isfinite(z):
        abs_z = abs(z)
        ln_p_one = -0.5 * abs_z * abs_z - 0.5 * math.log(2.0 * math.pi) - math.log(abs_z)
        ln_p = ln_p_one + (math.log(2.0) if alternative == "two-sided" else 0.0)
        log10_p = ln_p / math.log(10.0)
        exp10 = int(math.floor(log10_p))
        mant = 10.0 ** (log10_p - exp10)
        p_str = f"{mant:.2f}e{exp10} (< 1e-300)"
    else:
        p_str = "< 1e-300"
    return 0.0, p_str, med_diff, iqr_diff


def sig_symbol(p_val, p_str):
    return "*" if (p_val < 0.05 or "e-" in p_str or "<" in p_str) else "n.s."


def draw_bracket(ax, x1, x2, y, h, label, lw=1.7, fontsize=13.5, color="#1a1f2b"):
    """Draw publication square bracket ┌───┐ with '*' or 'n.s.'."""
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color=color, lw=lw, clip_on=False)
    txt_y = y + h + (0.08 * h if label == "*" else 0.28 * h)
    fs = fontsize + 3.5 if label == "*" else fontsize - 2.0
    ax.text(
        0.5 * (x1 + x2),
        txt_y,
        label,
        ha="center",
        va="bottom",
        fontsize=fs,
        fontweight="bold",
        color=color,
        clip_on=False,
    )


def draw_half_violin(ax, vals, center_x, side, width, facecolor, linecolor, edgecolor="#1a1f2b"):
    vals = np.asarray(vals, dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    if vals.size < 2:
        return
    kde = stats.gaussian_kde(vals)
    vmin, vmax = np.min(vals), np.max(vals)
    pad = 0.015 * (vmax - vmin) if vmax > vmin else 0.01
    grid = np.linspace(max(0.0, vmin - pad), vmax + pad, 250)
    dens = kde(grid)
    max_d = np.max(dens)
    dens_s = (dens / max_d * width) if max_d > 0 else dens

    if side == "left":
        ax.fill_betweenx(grid, center_x - dens_s, center_x, facecolor=facecolor, edgecolor=edgecolor, lw=1.35, alpha=0.95)
    else:
        ax.fill_betweenx(grid, center_x, center_x + dens_s, facecolor=facecolor, edgecolor=edgecolor, lw=1.35, alpha=0.95)

    q25, q50, q75 = np.percentile(vals, [25, 50, 75])
    for q, lw in [(q25, 1.15), (q50, 2.0), (q75, 1.15)]:
        d_q = (float(kde([q])[0]) / max_d * width * 0.92) if max_d > 0 else width * 0.5
        if side == "left":
            ax.plot([center_x - d_q, center_x], [q, q], ls="--", lw=lw, color=linecolor)
        else:
            ax.plot([center_x, center_x + d_q], [q, q], ls="--", lw=lw, color=linecolor)


def draw_full_violin(ax, vals, center_x, width, facecolor, linecolor, edgecolor="#1a1f2b", clip_zero=True):
    vals = np.asarray(vals, dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    if vals.size < 2:
        return
    kde = stats.gaussian_kde(vals)
    vmin, vmax = np.min(vals), np.max(vals)
    pad = 0.015 * (vmax - vmin) if vmax > vmin else 0.01
    lo = max(0.0, vmin - pad) if clip_zero else (vmin - pad)
    grid = np.linspace(lo, vmax + pad, 250)
    dens = kde(grid)
    max_d = np.max(dens)
    dens_s = (dens / max_d * (width * 0.5)) if max_d > 0 else dens
    ax.fill_betweenx(
        grid,
        center_x - dens_s,
        center_x + dens_s,
        facecolor=facecolor,
        edgecolor=edgecolor,
        lw=1.35,
        alpha=0.95,
    )
    q25, q50, q75 = np.percentile(vals, [25, 50, 75])
    for q, lw in [(q25, 1.15), (q50, 2.0), (q75, 1.15)]:
        dq = (float(kde([q])[0]) / max_d * (width * 0.5) * 0.92) if max_d > 0 else width * 0.25
        ax.plot([center_x - dq, center_x + dq], [q, q], ls="--", lw=lw, color=linecolor)


def style_axes(ax, ylabel, ylim=None):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(2.0)
    ax.spines["bottom"].set_linewidth(2.0)
    ax.tick_params(axis="both", width=2.0, length=5, labelsize=12)
    ax.set_ylabel(ylabel, fontsize=14, fontweight="bold")
    if ylim is not None:
        ax.set_ylim(ylim)


def load_summaries():
    keys = [
        "fastGapFill_unweighted",
        "fastGapFill_weighted",
        "minNetLP_unweighted",
        "minNetLP_weighted",
        "minNetMILP_unweighted",
        "minNetMILP_weighted",
    ]
    dfs = {}
    for k in keys:
        p = os.path.join(RES_DIR, f"summary_{k}_30.csv")
        df = pd.read_csv(p).set_index("model").sort_index()
        dfs[k] = df
    return dfs


def plot_3way_regime(dfs, mode_suffix, title_tag, out_stem):
    f_df = dfs[f"fastGapFill_{mode_suffix}"]
    l_df = dfs[f"minNetLP_{mode_suffix}"]
    m_df = dfs[f"minNetMILP_{mode_suffix}"]

    common = f_df.index.intersection(l_df.index).intersection(m_df.index)
    f_df, l_df, m_df = f_df.loc[common], l_df.loc[common], m_df.loc[common]
    n = len(common)

    rng = np.random.default_rng(42)
    samp_idx = rng.choice(n, size=min(100, n), replace=False)

    metrics = [
        ("jaccard", "Jaccard index"),
        ("f1", "F1-score"),
        ("precision", "Precision"),
        ("recall", "Recall"),
    ]
    colors = ["#9aa5b1", "#1d9a8f", "#1b5692"]
    qcolors = ["#1a1f2b", "#1a1f2b", "#ffffff"]
    xs = [1.0, 2.0, 3.0]

    fig, axes = plt.subplots(4, 1, figsize=(6.3, 13.8), sharex=True)
    stats_rows = []

    for ax, (col, ylabel) in zip(axes, metrics):
        v_f = f_df[col].to_numpy()
        v_l = l_df[col].to_numpy()
        v_m = m_df[col].to_numpy()

        for s in samp_idx:
            ax.plot([1.0, 2.0], [v_f[s], v_l[s]], color="#4a5568", alpha=0.22, lw=0.7, zorder=1)
            ax.plot([2.0, 3.0], [v_l[s], v_m[s]], color="#4a5568", alpha=0.22, lw=0.7, zorder=1)

        draw_full_violin(ax, v_f, xs[0], 0.58, colors[0], qcolors[0])
        draw_full_violin(ax, v_l, xs[1], 0.58, colors[1], qcolors[1])
        draw_full_violin(ax, v_m, xs[2], 0.58, colors[2], qcolors[2])

        p_lf_2s, pstr_lf_2s, md_lf, iqr_lf = exact_wilcoxon(v_l, v_f, "two-sided")
        p_mf_2s, pstr_mf_2s, md_mf, iqr_mf = exact_wilcoxon(v_m, v_f, "two-sided")
        p_ml_2s, pstr_ml_2s, md_ml, iqr_ml = exact_wilcoxon(v_m, v_l, "two-sided")

        _, pstr_lf_gt, _, _ = exact_wilcoxon(v_l, v_f, "greater")
        _, pstr_mf_gt, _, _ = exact_wilcoxon(v_m, v_f, "greater")
        _, pstr_ml_gt, _, _ = exact_wilcoxon(v_m, v_l, "greater")

        for cname, va, vb, ps2, psgt, md, iqr in [
            ("minNetLP vs fastGapFill", v_l, v_f, pstr_lf_2s, pstr_lf_gt, md_lf, iqr_lf),
            ("minNetMILP vs fastGapFill", v_m, v_f, pstr_mf_2s, pstr_mf_gt, md_mf, iqr_mf),
            ("minNetMILP vs minNetLP", v_m, v_l, pstr_ml_2s, pstr_ml_gt, md_ml, iqr_ml),
        ]:
            stats_rows.append({
                "regime": mode_suffix,
                "n_models": n,
                "metric": col,
                "comparison": cname,
                "mean_A": float(np.nanmean(va)),
                "sd_A": float(np.nanstd(va)),
                "mean_B": float(np.nanmean(vb)),
                "sd_B": float(np.nanstd(vb)),
                "median_paired_diff": md,
                "iqr_paired_diff": iqr,
                "p_two_sided": ps2,
                "p_right_tailed": psgt,
            })

        ymax_data = float(np.nanmax([np.nanmax(v_f), np.nanmax(v_l), np.nanmax(v_m)]))
        y_base = max(0.88, ymax_data + 0.06)
        draw_bracket(ax, 1.0, 1.96, y_base, 0.035, sig_symbol(p_lf_2s, pstr_lf_2s))
        draw_bracket(ax, 2.04, 3.0, y_base, 0.035, sig_symbol(p_ml_2s, pstr_ml_2s))
        draw_bracket(ax, 1.0, 3.0, y_base + 0.13, 0.035, sig_symbol(p_mf_2s, pstr_mf_2s))

        style_axes(ax, ylabel, ylim=(0.0, y_base + 0.27))
        ax.set_yticks([0.0, 0.5, 1.0])
        ax.set_xlim(0.45, 3.55)

    axes[-1].set_xticks(xs)
    axes[-1].set_xticklabels(["fastGapFill", "minNetLP", "minNetMILP"], fontsize=13, fontweight="bold")
    axes[-1].set_xlabel(f"Algorithm ({title_tag}, $N = {n:,}$)", fontsize=13.5, fontweight="bold")
    fig.tight_layout(h_pad=1.2)
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(PLOT_DIR, f"{out_stem}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    return stats_rows


def plot_6way_split_clean_vs_unweighted(dfs, out_stem):
    keys = [
        "fastGapFill_unweighted", "fastGapFill_weighted",
        "minNetLP_unweighted", "minNetLP_weighted",
        "minNetMILP_unweighted", "minNetMILP_weighted",
    ]
    common = dfs[keys[0]].index
    for k in keys[1:]:
        common = common.intersection(dfs[k].index)
    n = len(common)

    rng = np.random.default_rng(42)
    samp_idx = rng.choice(n, size=min(100, n), replace=False)

    metrics = [
        ("jaccard", "Jaccard index"),
        ("f1", "F1-score"),
        ("precision", "Precision"),
        ("recall", "Recall"),
    ]
    algos = [
        ("fastGapFill", 1.0, "#b0bac5", "#64748b"),
        ("minNetLP",    2.3, "#5ec2b7", "#0f766e"),
        ("minNetMILP",  3.6, "#5b8fd1", "#1d4ed8"),
    ]

    fig, axes = plt.subplots(4, 1, figsize=(8.4, 14.8), sharex=True)
    stats_rows = []

    for ax, (col, ylabel) in zip(axes, metrics):
        ymax_all = 0.0
        for name, cx, col_unw, col_w in algos:
            v_u = dfs[f"{name}_unweighted"].loc[common, col].to_numpy()
            v_w = dfs[f"{name}_weighted"].loc[common, col].to_numpy()
            ymax_pair = max(float(np.nanmax(v_u)), float(np.nanmax(v_w)))
            ymax_all = max(ymax_all, ymax_pair)

            gap = 0.05
            for s in samp_idx:
                ax.plot([cx - gap, cx + gap], [v_u[s], v_w[s]], color="#334155", alpha=0.25, lw=0.7, zorder=2)

            draw_half_violin(ax, v_u, cx - gap, "left", 0.42, col_unw, "#1a1f2b")
            draw_half_violin(ax, v_w, cx + gap, "right", 0.42, col_w, "#ffffff")

            p2, ps2, md, iqr = exact_wilcoxon(v_w, v_u, "two-sided")
            _, psgt, _, _ = exact_wilcoxon(v_w, v_u, "greater")
            stats_rows.append({
                "regime": "CLEAN_vs_Unweighted_within_algo",
                "n_models": n,
                "metric": col,
                "comparison": f"{name}: CLEAN vs Unweighted",
                "mean_A": float(np.nanmean(v_w)),
                "sd_A": float(np.nanstd(v_w)),
                "mean_B": float(np.nanmean(v_u)),
                "sd_B": float(np.nanstd(v_u)),
                "median_paired_diff": md,
                "iqr_paired_diff": iqr,
                "p_two_sided": ps2,
                "p_right_tailed": psgt,
            })
            y_in = max(0.82, ymax_pair + 0.055)
            draw_bracket(ax, cx - 0.30, cx + 0.30, y_in, 0.032, sig_symbol(p2, ps2), lw=1.6, fontsize=13)

        vw_fgf = dfs["fastGapFill_weighted"].loc[common, col].to_numpy()
        vw_lp  = dfs["minNetLP_weighted"].loc[common, col].to_numpy()
        vw_mp  = dfs["minNetMILP_weighted"].loc[common, col].to_numpy()
        p_lp_fgf, ps_lp_fgf, _, _ = exact_wilcoxon(vw_lp, vw_fgf, "two-sided")
        p_mp_lp,  ps_mp_lp,  _, _ = exact_wilcoxon(vw_mp, vw_lp,  "two-sided")
        p_mp_fgf, ps_mp_fgf, _, _ = exact_wilcoxon(vw_mp, vw_fgf, "two-sided")

        y_top = max(0.96, ymax_all + 0.19)
        draw_bracket(ax, 1.05, 2.26, y_top, 0.032, sig_symbol(p_lp_fgf, ps_lp_fgf), lw=1.7, fontsize=13)
        draw_bracket(ax, 2.34, 3.65, y_top, 0.032, sig_symbol(p_mp_lp,  ps_mp_lp),  lw=1.7, fontsize=13)
        draw_bracket(ax, 1.05, 3.65, y_top + 0.125, 0.032, sig_symbol(p_mp_fgf, ps_mp_fgf), lw=1.7, fontsize=13)

        style_axes(ax, ylabel, ylim=(0.0, y_top + 0.27))
        ax.set_yticks([0.0, 0.5, 1.0])
        ax.set_xlim(0.35, 4.25)

    legend_handles = [
        Patch(facecolor="#cbd5e1", edgecolor="#1a1f2b", label="Left half: Unweighted ($w_i = 1$)"),
        Patch(facecolor="#1e293b", edgecolor="#1a1f2b", label="Right half: CLEAN-weighted ($w_i \\in [0.1, 1.0]$)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.53, 1.015),
        ncol=2,
        frameon=False,
        fontsize=11.5,
    )

    axes[-1].set_xticks([1.0, 2.3, 3.6])
    axes[-1].set_xticklabels(["fastGapFill", "minNetLP", "minNetMILP"], fontsize=13, fontweight="bold")
    axes[-1].set_xlabel(f"Algorithm - Unweighted vs. CLEAN-Weighted ($N = {n:,}$)", fontsize=13.5, fontweight="bold")
    fig.tight_layout(h_pad=1.25)
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(PLOT_DIR, f"{out_stem}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    return stats_rows


def plot_cm_and_runtime(dfs, out_stem):
    keys = [
        ("fastGapFill\n(Unw)", "fastGapFill_unweighted", "#b0bac5"),
        ("fastGapFill\n(CLEAN)", "fastGapFill_weighted", "#64748b"),
        ("minNetLP\n(Unw)", "minNetLP_unweighted", "#5ec2b7"),
        ("minNetLP\n(CLEAN)", "minNetLP_weighted", "#0f766e"),
        ("minNetMILP\n(Unw)", "minNetMILP_unweighted", "#5b8fd1"),
        ("minNetMILP\n(CLEAN)", "minNetMILP_weighted", "#1d4ed8"),
    ]
    common = dfs[keys[0][1]].index
    for _, k, _ in keys[1:]:
        common = common.intersection(dfs[k].index)
    n = len(common)

    panels = [
        ("tp", "True Positives (TP)", False, None),
        ("fn", "False Negatives (FN)", False, None),
        ("fp", "False Positives (FP, ≤99.8th pct KDE)", False, 420.0),
        ("runtime_sec", "Runtime per model (s, log10)", True, None),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 10.8))
    axes = axes.flatten()

    for ax, (col, ylabel, is_log, disp_cap) in zip(axes, panels):
        xs = np.arange(1, len(keys) + 1, dtype=float)
        raw_vals = {}
        plot_vals = {}
        for idx, (lbl, k, c) in enumerate(keys):
            v_raw = dfs[k].loc[common, col].to_numpy(dtype=np.float64)
            raw_vals[k] = v_raw
            v = np.log10(np.maximum(v_raw, 1e-2)) if is_log else v_raw
            v_disp = v[v <= disp_cap] if disp_cap is not None else v
            plot_vals[k] = v_disp
            qcol = "#ffffff" if ("CLEAN" in lbl and "fastGapFill" not in lbl) else "#1a1f2b"
            draw_full_violin(ax, v_disp, xs[idx], 0.66, c, qcol, clip_zero=not is_log)

        vmin_all = min(float(np.nanmin(v)) for v in plot_vals.values())
        vmax_all = max(float(np.nanmax(v)) for v in plot_vals.values())
        span = max(1e-6, vmax_all - (0.0 if not is_log else vmin_all))
        h = 0.032 * span

        # Within-algorithm Unw vs CLEAN brackets (1-2, 3-4, 5-6)
        for x1, x2, ku, kw in [
            (1.0, 2.0, "fastGapFill_unweighted", "fastGapFill_weighted"),
            (3.0, 4.0, "minNetLP_unweighted", "minNetLP_weighted"),
            (5.0, 6.0, "minNetMILP_unweighted", "minNetMILP_weighted"),
        ]:
            p_v, ps_v, _, _ = exact_wilcoxon(raw_vals[kw], raw_vals[ku], "two-sided")
            y_pair = max(float(np.nanmax(plot_vals[ku])), float(np.nanmax(plot_vals[kw]))) + 0.045 * span
            draw_bracket(ax, x1, x2, y_pair, h, sig_symbol(p_v, ps_v), lw=1.5, fontsize=12)

        # Cross-algorithm CLEAN brackets: fastGapFill(CLEAN)=2 vs minNetLP(CLEAN)=4, minNetLP(CLEAN)=4 vs minNetMILP(CLEAN)=6, and 2 vs 6
        p_lp, ps_lp, _, _ = exact_wilcoxon(raw_vals["minNetLP_weighted"], raw_vals["fastGapFill_weighted"], "two-sided")
        p_ml, ps_ml, _, _ = exact_wilcoxon(raw_vals["minNetMILP_weighted"], raw_vals["minNetLP_weighted"], "two-sided")
        p_mp, ps_mp, _, _ = exact_wilcoxon(raw_vals["minNetMILP_weighted"], raw_vals["fastGapFill_weighted"], "two-sided")
        y_top1 = vmax_all + 0.16 * span
        y_top2 = vmax_all + 0.28 * span
        draw_bracket(ax, 2.0, 3.94, y_top1, h, sig_symbol(p_lp, ps_lp), lw=1.6, fontsize=12.5)
        draw_bracket(ax, 4.06, 6.0, y_top1, h, sig_symbol(p_ml, ps_ml), lw=1.6, fontsize=12.5)
        draw_bracket(ax, 2.0, 6.0, y_top2, h, sig_symbol(p_mp, ps_mp), lw=1.6, fontsize=12.5)

        lo_lim = -0.35 if is_log else 0.0
        style_axes(ax, ylabel, ylim=(lo_lim, vmax_all + 0.43 * span))
        ax.set_xticks(xs)
        ax.set_xticklabels([k[0] for k in keys], fontsize=10.5, fontweight="bold")
        if is_log:
            ax.set_yticks([0, 1, 2, 3])
            ax.set_yticklabels(["1", "10", "100", "1000"])

    fig.suptitle(
        f"Reaction-Recovery Counts & Wall-Clock Runtime ($N = {n:,}$ AGORA2 Models)",
        fontsize=14.5,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(PLOT_DIR, f"{out_stem}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_overview_table(dfs):
    overview_rows = []
    order = [
        ("fastGapFill", "Unweighted", "fastGapFill_unweighted"),
        ("minNetLP", "Unweighted", "minNetLP_unweighted"),
        ("minNetMILP", "Unweighted", "minNetMILP_unweighted"),
        ("fastGapFill", "CLEAN 2-tier", "fastGapFill_weighted"),
        ("minNetLP", "CLEAN 2-tier", "minNetLP_weighted"),
        ("minNetMILP", "CLEAN 2-tier", "minNetMILP_weighted"),
    ]
    for algo, reg, k in order:
        df = dfs[k]
        overview_rows.append({
            "algorithm": algo,
            "weighting": reg,
            "n_models": len(df),
            "jaccard_mean": float(df["jaccard"].mean()),
            "jaccard_sd": float(df["jaccard"].std()),
            "jaccard_median": float(df["jaccard"].median()),
            "f1_mean": float(df["f1"].mean()),
            "f1_sd": float(df["f1"].std()),
            "f1_median": float(df["f1"].median()),
            "precision_mean": float(df["precision"].mean()),
            "precision_sd": float(df["precision"].std()),
            "recall_mean": float(df["recall"].mean()),
            "recall_sd": float(df["recall"].std()),
            "tp_mean": float(df["tp"].mean()),
            "fp_mean": float(df["fp"].mean()),
            "fn_mean": float(df["fn"].mean()),
            "added_mean": float(df["n_added"].mean()),
            "runtime_mean_s": float(df["runtime_sec"].mean()),
            "runtime_median_s": float(df["runtime_sec"].median()),
            "non_ok_count": int((df["status"] != "ok").sum()),
        })
    pd.DataFrame(overview_rows).to_csv(os.path.join(RES_DIR, "table_6runs_overview.csv"), index=False)


def main():
    dfs = load_summaries()
    write_overview_table(dfs)
    rows = []
    rows.extend(plot_3way_regime(dfs, "unweighted", "Unweighted $w_i = 1$", "fig_30del_unweighted_7302"))
    rows.extend(plot_3way_regime(dfs, "weighted", "CLEAN 2-Tier Weighted", "fig_30del_clean_weighted_6488"))
    rows.extend(plot_6way_split_clean_vs_unweighted(dfs, "fig_30del_6way_split_6488"))
    plot_cm_and_runtime(dfs, "fig_30del_cm_and_runtime_6488")

    # Also add paired CM & runtime comparisons (including left-tailed for FP, FN, runtime)
    common = dfs["fastGapFill_weighted"].index
    for k in dfs:
        common = common.intersection(dfs[k].index)
    for reg_lbl, sfx in [("unweighted_paired6488", "unweighted"), ("weighted", "weighted")]:
        for col, tail in [("tp", "greater"), ("fp", "less"), ("fn", "less"), ("runtime_sec", "less")]:
            for cname, ka, kb in [
                ("minNetLP vs fastGapFill", f"minNetLP_{sfx}", f"fastGapFill_{sfx}"),
                ("minNetMILP vs fastGapFill", f"minNetMILP_{sfx}", f"fastGapFill_{sfx}"),
                ("minNetMILP vs minNetLP", f"minNetMILP_{sfx}", f"minNetLP_{sfx}"),
            ]:
                va = dfs[ka].loc[common, col].to_numpy()
                vb = dfs[kb].loc[common, col].to_numpy()
                _, ps2, md, iqr = exact_wilcoxon(va, vb, "two-sided")
                _, ps1, _, _ = exact_wilcoxon(va, vb, tail)
                rows.append({
                    "regime": reg_lbl,
                    "n_models": len(common),
                    "metric": col,
                    "comparison": f"{cname} ({tail})",
                    "mean_A": float(np.nanmean(va)),
                    "sd_A": float(np.nanstd(va)),
                    "mean_B": float(np.nanmean(vb)),
                    "sd_B": float(np.nanstd(vb)),
                    "median_paired_diff": md,
                    "iqr_paired_diff": iqr,
                    "p_two_sided": ps2,
                    "p_right_tailed": ps1,
                })

    stats_df = pd.DataFrame(rows)
    stats_df.to_csv(os.path.join(RES_DIR, "stats_audit_30del.csv"), index=False)

    # Check internal status breakdown too
    for k, df in dfs.items():
        vc = df["status"].value_counts().to_dict()
        n_zero = int((df["tp"] == 0).sum())
        print(f"{k}: status={vc}, zero_TP_models={n_zero}")


if __name__ == "__main__":
    main()
