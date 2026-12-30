#!/usr/bin/env python3
"""update_fig5c_from_timing3.py
Aggregates all 74 apples-to-apples timing chunks (4 CPUs, maxNumCompThreads(4),
identical fir nodes, zero disk I/O and zero unused-gene pruning inside tic/toc)
for SPECTRA_ME, fastCoreWeighted, and Swiftcore (swiftcore_noremgene) across
all 1,479 CCLE CSMs, updates ccle_1479_new_spectra_metrics.csv and
ccle_1479_new_stats.csv, and re-renders Fig. 5c.
"""
import glob
import math
import os
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.stats import mannwhitneyu, wilcoxon

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

RERUN_ROOT = '/scratch/pavan/q_4_4/rerun_69d2281'
OUT_DIR = os.path.join(RERUN_ROOT, 'results')
FIG_DIR = os.path.join(RERUN_ROOT, 'figures')


def fmt_pval_wilcoxon(x, y, alternative='two-sided'):
    d = np.asarray(x, dtype=float) - np.asarray(y, dtype=float)
    d_nz = d[d != 0]
    n = len(d_nz)
    if n == 0:
        return 1.0, "1.0"
    p = float(wilcoxon(x, y, alternative=alternative, method='approx').pvalue)
    if p > 1e-300:
        return p, f"{p:.3e}"
    abs_d = np.abs(d_nz)
    ranks = pd.Series(abs_d).rank(method='average').to_numpy()
    w_plus = ranks[d_nz > 0].sum()
    mean_w = n * (n + 1) / 4.0
    _, counts = np.unique(abs_d, return_counts=True)
    var_w = n * (n + 1) * (2 * n + 1) / 24.0 - np.sum(counts * (counts ** 2 - 1)) / 48.0
    az = abs((w_plus - mean_w) / math.sqrt(var_w))
    ln_tail = -0.5 * az * az - math.log(az * math.sqrt(2 * math.pi))
    ln_p = ln_tail + (math.log(2.0) if alternative == 'two-sided' else 0.0)
    log10_p = ln_p / math.log(10.0)
    exp = int(math.floor(log10_p))
    return 0.0, f"{10**(log10_p - exp):.2f}e{exp} (<1e-300)"


def fmt_pval_mwu(x, y, alternative='two-sided'):
    p = float(mannwhitneyu(x, y, alternative=alternative).pvalue)
    if p > 1e-300:
        return p, f"{p:.3e}"
    return 0.0, "<1e-300"


def add_bracket(ax, x1, x2, y, h, label, lw=1.5, fontsize=15):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=lw, color='#111f33', clip_on=False)
    va = 'center' if label == '*' else 'bottom'
    dy = h + (0.35 * h if label == '*' else 0.15 * h)
    fs = fontsize if label == '*' else fontsize - 3
    ax.text(0.5 * (x1 + x2), y + dy, label, ha='center', va=va,
            fontsize=fs, fontweight='bold', color='#111f33')


def main():
    tfiles = sorted(glob.glob(os.path.join(RERUN_ROOT, 'timing_chunks', 'tchunk_*.mat')))
    assert len(tfiles) == 74, f"Expected 74 timing chunks, got {len(tfiles)}"

    df = pd.read_csv(os.path.join(OUT_DIR, 'ccle_1479_new_spectra_metrics.csv'))
    n_cells = len(df)
    sp_t = np.full(n_cells, np.nan)
    fcw_t = np.full(n_cells, np.nan)
    sw_t = np.full(n_cells, np.nan)
    sp_lps = np.full(n_cells, np.nan)

    for tf in tfiles:
        c = sio.loadmat(tf, squeeze_me=False)
        idxs = c['indices'].ravel().astype(int) - 1
        sp_t[idxs] = c['spTimeSlice'].ravel()
        fcw_t[idxs] = c['fcwTimeSlice'].ravel()
        sw_t[idxs] = c['swTimeSlice'].ravel()
        sp_lps[idxs] = c['spLpsSlice'].ravel()

    assert not (np.any(np.isnan(sp_t)) or np.any(np.isnan(fcw_t)) or np.any(np.isnan(sw_t))), "NaN in timings!"

    df['SPECTRA_time_4cpu_s'] = sp_t
    df['fcw_time_4cpu_s'] = fcw_t
    df['Swiftcore_time_4cpu_s'] = sw_t
    df.to_csv(os.path.join(OUT_DIR, 'ccle_1479_new_spectra_metrics.csv'), index=False)

    print("=== APPLES-TO-APPLES EXTRACTION RUNTIMES ON FIR (4 CPUs, N=1,479 CCLE CSMs) ===")
    for nm, arr in [('SPECTRA (69d2281)', sp_t), ('Fastcore_W', fcw_t), ('Swiftcore', sw_t)]:
        q25, q50, q75 = np.percentile(arr, [25, 50, 75])
        print(f"  {nm:18s}: mean={arr.mean():.2f} +/- {arr.std():.2f} s | med={q50:.2f} s [IQR {q25:.2f}--{q75:.2f}] | "
              f"total={arr.sum()/60:.1f} min ({arr.sum()/3600:.2f} h)")
    print(f"  SPECTRA LPs       : mean={sp_lps.mean():.2f} +/- {sp_lps.std():.2f} | med={np.median(sp_lps):.1f} "
          f"[IQR {np.percentile(sp_lps,25):.1f}--{np.percentile(sp_lps,75):.1f}]")
    print(f"  Speedup (median)  : {np.median(fcw_t)/np.median(sp_t):.2f}x faster than Fastcore_W | "
          f"{np.median(sw_t)/np.median(sp_t):.2f}x faster than Swiftcore")
    print(f"  Speedup (total)   : {fcw_t.sum()/sp_t.sum():.2f}x faster than Fastcore_W | "
          f"{sw_t.sum()/sp_t.sum():.2f}x faster than Swiftcore")

    for other_nm, y in [('Fastcore_W', fcw_t), ('Swiftcore', sw_t)]:
        _, mwu_2s = fmt_pval_mwu(sp_t, y, 'two-sided')
        _, wil_2s = fmt_pval_wilcoxon(sp_t, y, 'two-sided')
        print(f"  Runtime vs {other_nm:10s}: med_diff={np.median(sp_t - y):+.3f} s | MWU_2s={mwu_2s} | Wilcoxon_2s={wil_2s}")

    # Render updated Fig. 5c using apples-to-apples 4-CPU fir runtimes
    sp_c = df['SPECTRA_hall_cov'].to_numpy(float) * 100.0
    fc_c = df['Fastcore_W_hall_cov'].to_numpy(float) * 100.0
    sw_c = df['Swiftcore_hall_cov'].to_numpy(float) * 100.0

    sig_cov_fc = '*' if mannwhitneyu(sp_c, fc_c, alternative='two-sided').pvalue < 0.05 else 'n.s.'
    sig_cov_sw = '*' if mannwhitneyu(sp_c, sw_c, alternative='two-sided').pvalue < 0.05 else 'n.s.'
    sig_rt_fc  = '*' if mannwhitneyu(sp_t, fcw_t, alternative='two-sided').pvalue < 0.05 else 'n.s.'
    sig_rt_sw  = '*' if mannwhitneyu(sp_t, sw_t, alternative='two-sided').pvalue < 0.05 else 'n.s.'

    sns.set_theme(style='ticks', context='paper')
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 5.1))
    methods_lbl = ['SPECTRA', 'Fastcore', 'Swiftcore']
    x_pos = np.array([0, 1, 2])
    cols = ['#076d6d', '#80c080', '#08306b']
    edge_cols = ['#044747', '#2e6f40', '#051f45']

    cov_list = [sp_c, fc_c, sw_c]
    med_c = [np.median(v) for v in cov_list]
    q25_c = [np.percentile(v, 25) for v in cov_list]
    q75_c = [np.percentile(v, 75) for v in cov_list]

    ax1.bar(x_pos, med_c, width=0.58, color=cols, edgecolor=edge_cols, linewidth=1.2, alpha=0.93)
    ax1.errorbar(x_pos, med_c,
                 yerr=[[m - q25 for m, q25 in zip(med_c, q25_c)],
                       [q75 - m for m, q75 in zip(med_c, q75_c)]],
                 fmt='none', ecolor='#111111', elinewidth=2.0, capsize=5, capthick=1.8, zorder=5)
    for xp, m in zip(x_pos, med_c):
        ax1.text(xp, 36.0, f"{m:.1f}%", ha='center', va='center', fontsize=12.5, fontweight='bold', color='white')
    top_c = max(q75_c)
    add_bracket(ax1, 0, 1, top_c + 3.5, 2.6, sig_cov_fc, lw=1.5, fontsize=16)
    add_bracket(ax1, 0, 2, top_c + 12.0, 2.6, sig_cov_sw, lw=1.5, fontsize=16)
    ax1.set_title('Hallmark recovery', fontsize=15, fontweight='bold', pad=10)
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(methods_lbl, fontsize=13, fontweight='bold')
    ax1.set_ylim(0, 105)
    ax1.set_yticks([0, 25, 50, 75, 100])
    ax1.set_ylabel('% of 135 reactions (median ± IQR)', fontsize=12.5, fontweight='bold')
    ax1.tick_params(axis='y', labelsize=12)
    ax1.grid(axis='y', linestyle='--', color='grey', alpha=0.22)
    sns.despine(ax=ax1)

    rt_list = [sp_t, fcw_t, sw_t]
    med_t = [np.median(v) for v in rt_list]
    q25_t = [np.percentile(v, 25) for v in rt_list]
    q75_t = [np.percentile(v, 75) for v in rt_list]

    ax2.bar(x_pos, med_t, width=0.58, color=cols, edgecolor=edge_cols, linewidth=1.2, alpha=0.93)
    ax2.errorbar(x_pos, med_t,
                 yerr=[[m - q25 for m, q25 in zip(med_t, q25_t)],
                       [q75 - m for m, q75 in zip(med_t, q75_c if False else q75_t)]],
                 fmt='none', ecolor='#111111', elinewidth=2.0, capsize=5, capthick=1.8, zorder=5)

    def fmt_tot(arr):
        tot_s = arr.sum()
        return f"{tot_s/60:.0f} min" if tot_s < 3600 else f"{tot_s/3600:.1f} h"

    top_t = max(q75_t)
    tot_labels = [f"{med_t[i]:.1f} s\n({fmt_tot(rt_list[i])})" for i in range(3)]
    inside_txt_cols = ['white', '#112b11', 'white']
    for i, (xp, m, q25, q75, lbl) in enumerate(zip(x_pos, med_t, q25_t, q75_t, tot_labels)):
        if q25 > 0.36 * top_t:
            ax2.text(xp, 0.50 * q25, lbl, ha='center', va='center',
                     fontsize=11.3, fontweight='bold', color=inside_txt_cols[i], linespacing=1.15)
        else:
            ax2.text(xp, q75 + 0.045 * top_t, lbl, ha='center', va='bottom',
                     fontsize=11.2, fontweight='bold', color='#1f1f1f', linespacing=1.12)

    h_b = 0.045 * top_t
    add_bracket(ax2, 0, 1, top_t + 0.08 * top_t, h_b, sig_rt_fc, lw=1.5, fontsize=16)
    add_bracket(ax2, 0, 2, top_t + 0.23 * top_t, h_b, sig_rt_sw, lw=1.5, fontsize=16)
    ax2.set_title('Extraction runtime', fontsize=15, fontweight='bold', pad=10)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(methods_lbl, fontsize=13, fontweight='bold')
    ax2.set_ylim(0, top_t * 1.42)
    ax2.set_ylabel('Time per CSM, s (median ± IQR)', fontsize=12.5, fontweight='bold')
    ax2.tick_params(axis='y', labelsize=12)
    ax2.grid(axis='y', linestyle='--', color='grey', alpha=0.22)
    sns.despine(ax=ax2)

    plt.tight_layout(w_pad=1.6)
    plt.savefig(os.path.join(FIG_DIR, 'cancer_5c_new_spectra_bars.pdf'), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(FIG_DIR, 'cancer_5c_new_spectra_bars.png'), dpi=300, bbox_inches='tight')
    plt.close()
    print("Saved apples-to-apples Fig. 5c cancer_5c_new_spectra_bars.pdf!", flush=True)


if __name__ == '__main__':
    main()
