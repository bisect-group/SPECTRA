#!/usr/bin/env python3
"""analyze_stage2a_1479_and_fsr_fea.py
Runs immediately after Stage 1 (1,479 new SPECTRA_ME models) and Stage 2A
(20-model FVA) complete on fir:
  1. Aggregates all 74 chunks of new SPECTRA_ME (commit 69d2281) and compares
     New SPECTRA_ME vs Old SPECTRA_ME vs fastCoreWeighted vs Swiftcore across
     all N = 1,479 CCLE CSMs (|N|, |N \ C|, runtime, LPs, 135 hallmark recall,
     win/tie/loss, non-core hallmark Fold-Enrichment & Fisher OR, negative-control
     pathway Fold-Enrichment, and both unpaired Mann-Whitney U & paired Wilcoxon tests).
  2. Renders updated Fig. 5c (cancer_5c_new_spectra_bars.pdf / .png).
  3. Computes 20-model directional FSR + upper-tail Hypergeometric FEA (BH FDR < 0.05)
     on the new FVA bounds and compares enriched pathways against the previous 64
     curated pathways (flagging any newly enriched pathways for literature check).
"""
import glob
import json
import math
import os
import re
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.stats import wilcoxon, mannwhitneyu, hypergeom

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

ROOT_Q44 = '/scratch/pavan/q_4_4'
RERUN_ROOT = '/scratch/pavan/q_4_4/rerun_69d2281'
OUT_DIR = os.path.join(RERUN_ROOT, 'results')
FIG_DIR = os.path.join(RERUN_ROOT, 'figures')
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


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


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    adj = np.minimum.accumulate((ranked * n / (np.arange(n) + 1))[::-1])[::-1]
    out = np.empty_like(adj)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def add_bracket(ax, x1, x2, y, h, label, lw=1.5, fontsize=15):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=lw, color='#111f33', clip_on=False)
    va = 'center' if label == '*' else 'bottom'
    dy = h + (0.35 * h if label == '*' else 0.15 * h)
    fs = fontsize if label == '*' else fontsize - 3
    ax.text(0.5 * (x1 + x2), y + dy, label, ha='center', va=va,
            fontsize=fs, fontweight='bold', color='#111f33')


def main():
    print("=== PART 1: 1,479 CCLE CSMs - NEW SPECTRA_ME (69d2281) vs Fastcore_W vs Swiftcore ===", flush=True)
    S = sio.loadmat(os.path.join(ROOT_Q44, 'Results_BuildDepMapModels.mat'),
                    squeeze_me=True, struct_as_record=False)
    model = S['model']
    RxnImp = S['RxnImp']
    contexts_orig = [str(x).replace('.mat', '') for x in S['context']]
    sw_times = np.asarray(S['SW_times'], dtype=float).ravel()
    old_sp_times = np.asarray(S['SP_times'], dtype=float).ravel()
    base_rxns = [str(x) for x in model.rxns]
    n_rxns, n_cells = len(base_rxns), len(contexts_orig)

    subs = []
    for s in np.atleast_1d(model.subSystems):
        subs.append(str(s.item()) if isinstance(s, np.ndarray) and s.size == 1 else str(s))
    subs = np.array(subs, dtype=object)

    # Load cached old sp, sw, fcw matrices
    z_old = np.load(os.path.join(ROOT_Q44, 'results', 'all_methods_rxn_matrices.npz'), allow_pickle=True)
    old_sp_mat = z_old['sp']
    sw_mat = z_old['sw']
    fcw_mat = z_old['fcw']
    fcw_times = z_old['fcw_times']

    # Load new SPECTRA_ME chunks
    sp_new_mat = np.zeros((n_rxns, n_cells), dtype=bool)
    sp_new_times = np.full(n_cells, np.nan)
    sp_new_lps = np.full(n_cells, np.nan)
    chunk_files = sorted(glob.glob(os.path.join(RERUN_ROOT, 'sp_chunks', 'chunk_*.mat')))
    assert len(chunk_files) == 74, f"Expected 74 sp_chunks, got {len(chunk_files)}"
    for cf in chunk_files:
        c = sio.loadmat(cf, squeeze_me=False)
        idxs = c['indices'].ravel().astype(int) - 1
        assert np.all(c['doneSlice'].ravel().astype(bool)), f"Incomplete chunk {cf}!"
        sp_new_mat[:, idxs] = c['rxnBoolSlice'].astype(bool)
        sp_new_times[idxs] = c['timesSlice'].ravel()
        sp_new_lps[idxs] = c['lpsSlice'].ravel()

    assert not np.any(np.isnan(sp_new_times)), "Missing new SPECTRA timings!"
    np.savez_compressed(os.path.join(OUT_DIR, 'all_methods_new_rxn_matrices.npz'),
                        sp=sp_new_mat, sp_old=old_sp_mat, sw=sw_mat, fcw=fcw_mat,
                        sp_times=sp_new_times, sp_lps=sp_new_lps, sw_times=sw_times, fcw_times=fcw_times)

    txt = open('/scratch/pavan/spectra/BuildCancerModels/coverage_core/cancerrxnscoverage.m').read()
    cancerrxns = set(re.findall(r"'([^']+)'", re.search(r"cancerrxns=\{([^}]+)\}", txt).group(1)))
    hallmark_mask = np.isin(base_rxns, list(cancerrxns))
    assert hallmark_mask.sum() == 135

    core_mat = RxnImp >= 1.0
    assert np.all(sp_new_mat[core_mat]), "New SPECTRA_ME missing core rxns!"

    C_size = core_mat.sum(axis=0)
    C_hall = (core_mat & hallmark_mask[:, None]).sum(axis=0)
    U_nc_size = n_rxns - C_size
    K_nc_hall = 135 - C_hall

    neg_bile_mask = (subs == 'Bile acid synthesis')
    neg_blood_mask = (subs == 'Blood group synthesis')
    neg_vitd_mask = (subs == 'Vitamin D metabolism')
    neg_combined_mask = neg_bile_mask | neg_blood_mask | neg_vitd_mask
    W_mat = np.where(RxnImp < 1.0, 1.0 - RxnImp, 0.0)

    per_cell = {
        'cell_line': contexts_orig, 'C_size': C_size, 'C_hallmarks': C_hall,
        'U_nc_size': U_nc_size, 'K_nc_hallmarks': K_nc_hall,
        'SPECTRA_time_s': sp_new_times, 'SPECTRA_lps': sp_new_lps,
        'SPECTRA_OLD_time_s': old_sp_times,
        'fcw_time_s': fcw_times, 'Swiftcore_time_s': sw_times,
    }

    methods = {
        'SPECTRA': sp_new_mat,
        'SPECTRA_OLD': old_sp_mat,
        'Fastcore_W': fcw_mat,
        'Swiftcore': sw_mat,
    }

    for name, mat in methods.items():
        N_size = mat.sum(axis=0)
        nc_mat = mat & (~core_mat)
        A_size = nc_mat.sum(axis=0)
        tot_hall = (mat & hallmark_mask[:, None]).sum(axis=0)
        nc_hall = (nc_mat & hallmark_mask[:, None]).sum(axis=0)
        prec_nc = nc_hall / np.maximum(A_size, 1)
        fe_nc = nc_hall / np.maximum(A_size * (K_nc_hall / U_nc_size), 1e-12)

        a = nc_hall.astype(float)
        b = (A_size - nc_hall).astype(float)
        c = (K_nc_hall - nc_hall).astype(float)
        d = ((U_nc_size - K_nc_hall) - (A_size - nc_hall)).astype(float)
        zero_any = (a == 0) | (b == 0) | (c == 0) | (d == 0)
        or_nc = np.where(zero_any, ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)), (a * d) / np.maximum(b * c, 1e-12))

        K_nc_comb = ((~core_mat) & neg_combined_mask[:, None]).sum(axis=0)
        nc_comb = (nc_mat & neg_combined_mask[:, None]).sum(axis=0)
        fe_nc_comb = nc_comb / np.maximum(A_size * (K_nc_comb / U_nc_size), 1e-12)
        mean_w_nc = (W_mat * nc_mat).sum(axis=0) / np.maximum(A_size, 1)

        per_cell[f'{name}_N'] = N_size
        per_cell[f'{name}_A_nc'] = A_size
        per_cell[f'{name}_hall_tot'] = tot_hall
        per_cell[f'{name}_hall_cov'] = tot_hall / 135.0
        per_cell[f'{name}_hall_nc'] = nc_hall
        per_cell[f'{name}_prec_nc'] = prec_nc
        per_cell[f'{name}_fe_nc'] = fe_nc
        per_cell[f'{name}_or_nc'] = or_nc
        per_cell[f'{name}_neg_comb_fe'] = fe_nc_comb
        per_cell[f'{name}_mean_penalty_w'] = mean_w_nc

    df = pd.DataFrame(per_cell)
    df.to_csv(os.path.join(OUT_DIR, 'ccle_1479_new_spectra_metrics.csv'), index=False)

    # Save coverage_spectra.mat in alphabetical dir() order
    alpha_order = np.argsort([c + '.mat' for c in contexts_orig])
    cov_sp_new = df['SPECTRA_hall_cov'].to_numpy(float)[alpha_order].reshape(-1, 1)
    sio.savemat(os.path.join(OUT_DIR, 'coverage_spectra.mat'),
                {'coverage_spectra': cov_sp_new, 'coverage_sprintcore': cov_sp_new})

    for m in ['SPECTRA', 'SPECTRA_OLD', 'Fastcore_W', 'Swiftcore']:
        print(f"\n--- {m} ---")
        for col, lbl in [
            (f'{m}_N', 'Total rxns |N|'),
            (f'{m}_A_nc', 'Added non-core |N\\C|'),
            (f'{m}_hall_tot', 'Total hallmarks (/135)'),
            (f'{m}_hall_cov', 'Hallmark fraction'),
            (f'{m}_fe_nc', 'Non-core Fold-Enrich'),
            (f'{m}_or_nc', 'Non-core Fisher OR'),
            (f'{m}_neg_comb_fe', 'NegCtrl Combined FE'),
            (f'{m}_mean_penalty_w', 'Mean penalty w'),
        ]:
            v = df[col].to_numpy(float)
            q25, q50, q75 = np.percentile(v, [25, 50, 75])
            print(f"  {lbl:24s}: mean={v.mean():.4f} +/- {v.std():.4f} | med={q50:.4f} [IQR {q25:.4f}--{q75:.4f}]")

    print(f"\nNew SPECTRA runtime: mean={sp_new_times.mean():.2f}s +/- {sp_new_times.std():.2f}s | "
          f"med={np.median(sp_new_times):.2f}s [IQR {np.percentile(sp_new_times,25):.2f}--{np.percentile(sp_new_times,75):.2f}] | "
          f"total={sp_new_times.sum()/60:.1f} min | LPs mean={sp_new_lps.mean():.2f} (med={np.median(sp_new_lps):.1f})")

    print("\n=== WIN / TIE / LOSS ON 135 HALLMARKS (NEW SPECTRA) ===")
    for other in ['Fastcore_W', 'Swiftcore', 'SPECTRA_OLD']:
        gt = int((df['SPECTRA_hall_tot'] > df[f'{other}_hall_tot']).sum())
        eq = int((df['SPECTRA_hall_tot'] == df[f'{other}_hall_tot']).sum())
        lt = int((df['SPECTRA_hall_tot'] < df[f'{other}_hall_tot']).sum())
        print(f"  NEW SPECTRA vs {other:12s}: > {gt:4d} ({100*gt/1479:.1f}%), = {eq:4d} ({100*eq/1479:.1f}%), < {lt:4d} ({100*lt/1479:.1f}%)")

    print("\n=== HYPOTHESIS TESTS (UNPAIRED MWU & PAIRED WILCOXON, N=1,479) ===")
    stat_rows = []
    for metric, label in [
        ('N', 'Model size |N|'),
        ('hall_tot', 'Total hallmarks'),
        ('fe_nc', 'Non-core hallmark FE'),
        ('or_nc', 'Non-core Fisher OR'),
        ('neg_comb_fe', 'NegCtrl Combined FE'),
        ('mean_penalty_w', 'Mean penalty w'),
    ]:
        for other in ['Fastcore_W', 'Swiftcore']:
            x = df[f'SPECTRA_{metric}'].to_numpy(float)
            y = df[f'{other}_{metric}'].to_numpy(float)
            _, mwu_2s = fmt_pval_mwu(x, y, 'two-sided')
            _, wil_2s = fmt_pval_wilcoxon(x, y, 'two-sided')
            med_d = float(np.median(x - y))
            print(f"  {label:22s} | vs {other:10s}: med_diff={med_d:+.4f} | MWU_2s={mwu_2s} | Wilcoxon_2s={wil_2s}")
            stat_rows.append({'metric': metric, 'comparator': other,
                              'spectra_med': float(np.median(x)), 'other_med': float(np.median(y)),
                              'paired_med_diff': med_d, 'mwu_two_sided': mwu_2s, 'wilcoxon_two_sided': wil_2s})
    # Runtime tests
    for other_col, other_nm in [('fcw_time_s', 'Fastcore_W'), ('Swiftcore_time_s', 'Swiftcore')]:
        x = sp_new_times
        y = df[other_col].to_numpy(float)
        _, mwu_2s = fmt_pval_mwu(x, y, 'two-sided')
        _, wil_2s = fmt_pval_wilcoxon(x, y, 'two-sided')
        print(f"  {'Runtime (s)':22s} | vs {other_nm:10s}: med_diff={np.median(x-y):+.4f} | MWU_2s={mwu_2s} | Wilcoxon_2s={wil_2s}")
        stat_rows.append({'metric': 'time_s', 'comparator': other_nm,
                          'spectra_med': float(np.median(x)), 'other_med': float(np.median(y)),
                          'paired_med_diff': float(np.median(x - y)), 'mwu_two_sided': mwu_2s, 'wilcoxon_two_sided': wil_2s})
    pd.DataFrame(stat_rows).to_csv(os.path.join(OUT_DIR, 'ccle_1479_new_stats.csv'), index=False)

    # Render updated Fig. 5c (Option A vertical bars with MWU significance brackets)
    sp_c = df['SPECTRA_hall_cov'].to_numpy(float) * 100.0
    fc_c = df['Fastcore_W_hall_cov'].to_numpy(float) * 100.0
    sw_c = df['Swiftcore_hall_cov'].to_numpy(float) * 100.0

    sig_cov_fc = '*' if mannwhitneyu(sp_c, fc_c, alternative='two-sided').pvalue < 0.05 else 'n.s.'
    sig_cov_sw = '*' if mannwhitneyu(sp_c, sw_c, alternative='two-sided').pvalue < 0.05 else 'n.s.'
    sig_rt_fc  = '*' if mannwhitneyu(sp_new_times, fcw_times, alternative='two-sided').pvalue < 0.05 else 'n.s.'
    sig_rt_sw  = '*' if mannwhitneyu(sp_new_times, sw_times, alternative='two-sided').pvalue < 0.05 else 'n.s.'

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

    rt_list = [sp_new_times, fcw_times, sw_times]
    med_t = [np.median(v) for v in rt_list]
    q25_t = [np.percentile(v, 25) for v in rt_list]
    q75_t = [np.percentile(v, 75) for v in rt_list]

    ax2.bar(x_pos, med_t, width=0.58, color=cols, edgecolor=edge_cols, linewidth=1.2, alpha=0.93)
    ax2.errorbar(x_pos, med_t,
                 yerr=[[m - q25 for m, q25 in zip(med_t, q25_t)],
                       [q75 - m for m, q75 in zip(med_t, q75_t)]],
                 fmt='none', ecolor='#111111', elinewidth=2.0, capsize=5, capthick=1.8, zorder=5)

    def fmt_tot(arr):
        tot_s = arr.sum()
        return f"{tot_s/60:.0f} min" if tot_s < 3600 else f"{tot_s/3600:.1f} h"

    tot_labels = [f"{med_t[i]:.1f} s\n({fmt_tot(rt_list[i])})" for i in range(3)]
    for xp, m, q75, lbl in zip(x_pos, med_t, q75_t, tot_labels):
        if xp == 1 and m > 10:
            ax2.text(xp, 0.45 * m, lbl, ha='center', va='center', fontsize=11.5, fontweight='bold', color='#112b11', linespacing=1.15)
        else:
            ax2.text(xp, q75 + 0.9, lbl, ha='center', va='bottom', fontsize=11.2, fontweight='bold', color='#1f1f1f', linespacing=1.12)

    top_t = max(q75_t)
    add_bracket(ax2, 0, 1, top_t + 1.5, 0.9, sig_rt_fc, lw=1.5, fontsize=16)
    add_bracket(ax2, 0, 2, top_t + 4.5, 0.9, sig_rt_sw, lw=1.5, fontsize=16)
    ax2.set_title('Extraction runtime', fontsize=15, fontweight='bold', pad=10)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(methods_lbl, fontsize=13, fontweight='bold')
    ax2.set_ylim(0, top_t + 8.5)
    ax2.set_ylabel('Time per CSM, s (median ± IQR)', fontsize=12.5, fontweight='bold')
    ax2.tick_params(axis='y', labelsize=12)
    ax2.grid(axis='y', linestyle='--', color='grey', alpha=0.22)
    sns.despine(ax=ax2)

    plt.tight_layout(w_pad=1.6)
    plt.savefig(os.path.join(FIG_DIR, 'cancer_5c_new_spectra_bars.pdf'), dpi=300, bbox_inches='tight')
    plt.savefig(os.path.join(FIG_DIR, 'cancer_5c_new_spectra_bars.png'), dpi=300, bbox_inches='tight')
    plt.close()

    # === PART 2: Preliminary 20-Model New FVA + FSR + Upper-Tail FEA ===
    print("\n=== PART 2: 20-Model New FVA + Directional FSR + Upper-Tail FEA ===", flush=True)
    contexts_10 = ['Brain', 'Kidney', 'Liver', 'Lung', 'Eye',
                   'Pancreas', 'Prostate', 'Breast', 'Ovary', 'Biliary Tract']
    cancer_10 = ['ACH-000376', 'ACH-000649', 'ACH-000739', 'ACH-000681', 'ACH-001295',
                 'ACH-000108', 'ACH-000177', 'ACH-000019', 'ACH-000001', 'ACH-001961']
    normal_10 = ['ACH-003150', 'ACH-003143', 'ACH-003155', 'ACH-000064', 'ACH-002466',
                 'ACH-003161', 'ACH-001453', 'ACH-000642', 'ACH-000494', 'ACH-001854']

    # Load previous 98 curated evidence map
    nb = json.load(open('/scratch/pavan/spectra/Visualisations/cancer_spectra_pathway.ipynb'))
    code = ''.join(nb['cells'][0]['source']).replace('\u2011', '-')
    ns = {'pd': pd, 'np': np}
    exec(code, ns)
    df_cur = ns['df'].copy()
    cmap = {
        'Glioblastoma': 'Brain', 'Renal Clear Cell \n Carcinoma': 'Kidney',
        'Liver cancer': 'Liver', 'Lung Adenocarcinoma': 'Lung',
        'Retinoblastoma': 'Eye', 'Adenosquamous Carcinoma \n (Pancreas)': 'Pancreas',
        'Prostate Small \n Cell Carcinoma': 'Prostate', 'Invasive Breast \n Carcinoma': 'Breast',
        'High-Grade Serous \n Ovarian Cancer': 'Ovary', 'Gallbladder \n Cancer': 'Biliary Tract',
    }
    df_cur['context'] = df_cur['cancer'].map(cmap)
    ev_map = {(r['context'], r['pathway']): r['Evidence level'] for _, r in df_cur.iterrows()}
    ev_map[('Biliary Tract', 'Heme synthesis')] = 'Uncertain'

    old_64 = pd.read_csv(os.path.join(ROOT_Q44, 'results', 'step4_new_fsr_pathways_with_mcmc_corroboration.csv'))
    old_64_set = set(zip(old_64['context'], old_64['pathway']))

    rxn_to_sub = dict(zip(base_rxns, subs))
    prelim_rows = []
    rxn_summary = []

    for ctx, c_id, n_id in zip(contexts_10, cancer_10, normal_10):
        fc = pd.read_csv(os.path.join(RERUN_ROOT, 'fva', c_id + '.csv')).set_index('rxn')
        fn = pd.read_csv(os.path.join(RERUN_ROOT, 'fva', n_id + '.csv')).set_index('rxn')
        c_subs = pd.Series([rxn_to_sub[r] for r in fc.index], index=fc.index)

        common = [r for r in fc.index.intersection(fn.index)
                  if not (r.startswith('EX_') or r.startswith('sink_') or r.startswith('DM_'))]

        up_rxns, dn_rxns, clean2b_rxns = [], [], []
        for r in common:
            min_c, max_c = float(fc.loc[r, 'minimum']), float(fc.loc[r, 'maximum'])
            min_n, max_n = float(fn.loc[r, 'minimum']), float(fn.loc[r, 'maximum'])
            span_c = max_c - min_c
            span_n = max_n - min_n
            if span_n <= 0 or not np.isfinite(span_c / span_n):
                continue
            fsr = span_c / span_n
            if (max_c > max_n) and (2.0 <= fsr < 20000.0):
                up_rxns.append(r)
                if (max_c - max_n) >= (min_n - min_c) - 1e-9:
                    clean2b_rxns.append(r)
            elif (max_c < max_n) and (0.01 <= fsr <= 0.5):
                dn_rxns.append(r)
                clean2b_rxns.append(r)

        diff_rxns = up_rxns + dn_rxns
        rxn_summary.append({'context': ctx, 'cancer': c_id, 'normal': n_id,
                            'n_c_rxns': len(fc), 'n_n_rxns': len(fn), 'n_common': len(common),
                            'n_up': len(up_rxns), 'n_dn': len(dn_rxns), 'n_tot': len(diff_rxns)})

        # Upper-tail hypergeometric FEA
        M = len(c_subs)
        all_g, K_cnt = np.unique(c_subs.values, return_counts=True)
        K_map = dict(zip(all_g, K_cnt))
        N = len(diff_rxns)
        hit_g, k_cnt = np.unique(c_subs.loc[diff_rxns].values, return_counts=True)
        pws = []
        for g, k in zip(hit_g, k_cnt):
            K = int(K_map[g])
            pws.append((g, int(k), K, float(hypergeom.sf(int(k) - 1, M, K, N))))
        pws.sort(key=lambda x: x[3])
        fdrs = bh_fdr([x[3] for x in pws])
        for (g, k, K, pv), fdr_v in zip(pws, fdrs):
            if g.startswith('Transport') or g.startswith('Exchange/demand') or g in ('Miscellaneous',):
                continue
            if fdr_v < 0.05:
                prelim_rows.append({
                    'context': ctx, 'pathway': g, 'k_fsr': k, 'K_model': K,
                    'fea_p': pv, 'fea_fdr': float(fdr_v),
                    'in_prev_64': (ctx, g) in old_64_set,
                    'in_curated_98': (ctx, g) in ev_map,
                    'evidence_tier': ev_map.get((ctx, g), 'NEEDS_CURATION'),
                })

    df_rxn_s = pd.DataFrame(rxn_summary)
    df_pw = pd.DataFrame(prelim_rows)
    df_rxn_s.to_csv(os.path.join(OUT_DIR, 'fsr_new_spectra_rxn_counts.csv'), index=False)
    df_pw.to_csv(os.path.join(OUT_DIR, 'fsr_fea_new_spectra_prelim.csv'), index=False)

    print("\n20-Model Reaction Summary:")
    print(df_rxn_s.to_string(index=False))
    print(f"\nTotal enriched metabolic (cancer, pathway) pairs: {len(df_pw)}")
    print(f"  Already in curated 98: {int(df_pw['in_curated_98'].sum())}/{len(df_pw)}")
    print(f"  In previous 64:        {int(df_pw['in_prev_64'].sum())}/{len(df_pw)}")
    print("\nAll enriched pathways:")
    print(df_pw.to_string(index=False))

    pw_freq = df_pw.groupby('pathway')['context'].nunique().sort_values(ascending=False)
    print("\nPan-cancer pathway frequencies (>=4 cancers):")
    print(pw_freq[pw_freq >= 4].to_string())


if __name__ == '__main__':
    main()
