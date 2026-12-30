#!/usr/bin/env python3
"""analyze_ccle_1479_and_fig5c.py
Renders 3-panel Figure 5c (cancer_pareto_speed_coverage.{pdf,png}) across all
N = 1,479 CCLE CSMs from ccle_1479_new_spectra_metrics.csv:
  Panel 1: Hallmark recovery (% of 135 reactions, median +/- IQR)
  Panel 2: Extracted size (Reactions per CSM x10^3, median +/- IQR)
  Panel 3: Runtime (Time per CSM in s + total cohort time, median +/- IQR,
           benchmarked on identical 4-CPU nodes without disk I/O or unused-gene pruning)
Significance brackets report Holm-Bonferroni-adjusted two-sided paired Wilcoxon
signed-rank tests (*, p < 0.05; n.s., p >= 0.05).
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CSV_DEFAULT = os.path.join(HERE, "ccle_1479_new_spectra_metrics.csv")
VIS_DIR = os.path.abspath(os.path.join(HERE, "..", "..", "Visualisations"))

PAL = {
    "SPECTRA":   "#0D7A78",
    "Fastcore":  "#D97736",
    "Swiftcore": "#4E79A7",
    "INK":       "#0F172A",
    "SPINE":     "#1E293B",
    "GRID":      "#CBD5E1",
}


def holm_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m, dtype=float)
    running = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, p[idx] * (m - rank))
        running = max(running, val)
        adj[idx] = running
    return adj


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(PAL["SPINE"])
    ax.spines["bottom"].set_color(PAL["SPINE"])
    ax.spines["left"].set_linewidth(0.9)
    ax.spines["bottom"].set_linewidth(0.9)
    ax.grid(axis="y", linestyle="--", linewidth=0.55, color=PAL["GRID"], alpha=0.55, zorder=0)
    ax.set_axisbelow(True)


def add_bracket(ax, x1, x2, y, h, label="*", lw=0.9, star_fs=9.5, ns_fs=7.8):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y],
            color=PAL["SPINE"], lw=lw, solid_joinstyle="miter", solid_capstyle="butt", clip_on=False, zorder=6)
    is_star = (label == "*")
    fs = star_fs if is_star else ns_fs
    fw = "bold" if is_star else "semibold"
    dy = h + (0.04 * h if is_star else 0.18 * h)
    ax.text(0.5 * (x1 + x2), y + dy, label, ha="center", va="bottom",
            fontsize=fs, fontweight=fw, color=PAL["INK"], zorder=7)


def main():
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
    })

    df5c = pd.read_csv(CSV_DEFAULT)
    sp_c = df5c["SPECTRA_hall_cov"].to_numpy(float) * 100.0
    fc_c = df5c["Fastcore_W_hall_cov"].to_numpy(float) * 100.0
    sw_c = df5c["Swiftcore_hall_cov"].to_numpy(float) * 100.0
    sp_n = df5c["SPECTRA_N"].to_numpy(float) / 1000.0
    fc_n = df5c["Fastcore_W_N"].to_numpy(float) / 1000.0
    sw_n = df5c["Swiftcore_N"].to_numpy(float) / 1000.0
    sp_t = df5c["SPECTRA_time_4cpu_s"].to_numpy(float)
    fc_t = df5c["fcw_time_4cpu_s"].to_numpy(float)
    sw_t = df5c["Swiftcore_time_4cpu_s"].to_numpy(float)

    p_cov = holm_adjust([wilcoxon(sp_c, fc_c).pvalue, wilcoxon(sp_c, sw_c).pvalue])
    p_sz  = holm_adjust([wilcoxon(sp_n, fc_n).pvalue, wilcoxon(sp_n, sw_n).pvalue])
    p_rt  = holm_adjust([wilcoxon(sp_t, fc_t).pvalue, wilcoxon(sp_t, sw_t).pvalue])

    fig5ca, axes5ca = plt.subplots(1, 3, figsize=(6.2, 2.78), dpi=350)
    cols_5c = [PAL["SPECTRA"], PAL["Fastcore"], PAL["Swiftcore"]]
    lbls_5c = ["SPECTRA", "Fastcore", "Swiftcore"]
    panels_5ca = [
        ([sp_c, fc_c, sw_c], "Hallmark recovery", "% of 135 hallmarks", 62.0,
         [f"{np.median(sp_c):.1f}%", f"{np.median(fc_c):.1f}%", f"{np.median(sw_c):.1f}%"], p_cov),
        ([sp_n, fc_n, sw_n], "Extracted size", "Reactions (×10³)", 5.8,
         [f"{np.median(sp_n)*1000:,.0f}", f"{np.median(fc_n)*1000:,.0f}", f"{np.median(sw_n)*1000:,.0f}"], p_sz),
        ([sp_t, fc_t, sw_t], "Runtime", "Time per CSM (s)", 0.0,
         [f"{np.median(sp_t):.1f} s\n({sp_t.sum()/3600.0:.1f} h)",
          f"{np.median(fc_t):.1f} s\n({fc_t.sum()/3600.0:.1f} h)",
          f"{np.median(sw_t):.1f} s\n({sw_t.sum()/3600.0:.1f} h)"], p_rt),
    ]

    for ax, (arrs, tit, ylab, y_lo, v_txts, p_pair) in zip(axes5ca, panels_5ca):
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
        add_bracket(ax, 0.02, 0.98, b1, hb, "*" if p_pair[0] < 0.05 else "n.s.", star_fs=9.5)
        add_bracket(ax, 0.02, 1.98, b2, hb, "*" if p_pair[1] < 0.05 else "n.s.", star_fs=9.5)
        style_ax(ax)
        ax.set_ylim(y_lo, y_hi)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(lbls_5c, fontsize=7.8, fontweight="bold", rotation=12)
        ax.set_ylabel(ylab, fontsize=8.6)
        ax.set_title(tit, fontsize=9.2, pad=5)

    fig5ca.tight_layout(w_pad=0.6)
    os.makedirs(VIS_DIR, exist_ok=True)
    fig5ca.savefig(os.path.join(VIS_DIR, "cancer_pareto_speed_coverage.pdf"), bbox_inches="tight")
    fig5ca.savefig(os.path.join(VIS_DIR, "cancer_pareto_speed_coverage.png"), dpi=350, bbox_inches="tight", facecolor="white")
    plt.close(fig5ca)
    print(f"Saved cancer_pareto_speed_coverage.pdf/.png to {VIS_DIR}")


if __name__ == "__main__":
    main()
