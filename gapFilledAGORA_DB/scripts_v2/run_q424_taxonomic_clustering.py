#!/usr/bin/env python3
"""Query 4.2.4: Quantitative Taxonomic Clustering on Newly Added vs. All Reactions & Subsystems
in the Weighted minNetMILP-Gap-Filled AGORA2 Database (fir, pure numpy + scipy + pandas + matplotlib).

Computes exact Pairwise Jaccard Dissimilarity across:
  - Top 20 abundant Classes (all AGORA2 models & restricted to CLEAN-sequenced models)
  - Top 20 abundant Families (all AGORA2 models & restricted to CLEAN-sequenced models)
and evaluates:
  1. PERMANOVA R^2, pseudo-F, and exact permutation p-value (999 label permutations)
  2. Exact Silhouette score in Jaccard space
  3. Stratified 5-fold cross-validated k-NN taxonomic classification accuracy (k=5, k=15)
  4. Hierarchical Average-Linkage Adjusted Rand Index (ARI) & Normalized Mutual Information (NMI)
compared against B = 100 Monte Carlo size-matched random universal reaction additions:
  - Null 1 (Uniform Candidate Pool): k_i reactions drawn uniformly from U \\ M_i per strain i
  - Null 2 (Empirical Frequency-Weighted Candidate Pool): k_i reactions drawn from U \\ M_i
    proportional to marginal addition frequency across AGORA2.
Also generates publication-ready summary plots (300 DPI PNG + vector PDF).
"""
import os
import time
import numpy as np
import pandas as pd
from scipy import io as sio
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, fcluster
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.expanduser("~/scratch/q_4_2")
RES_DIR = os.path.join(BASE_DIR, "results_agora_db")
PLOT_DIR = os.path.join(RES_DIR, "plots_q424")
os.makedirs(PLOT_DIR, exist_ok=True)


def jaccard_distance_matrix(X_bool):
    """Exact pairwise Jaccard distance D (N x N, float32) via fast BLAS SGEMM."""
    X = np.asarray(X_bool > 0, dtype=np.float32)
    inter = X @ X.T
    r = np.sum(X, axis=1, dtype=np.float32)
    union = r[:, None] + r[None, :] - inter
    D = np.ones_like(inter, dtype=np.float32)
    nz = union > 0
    D[nz] = 1.0 - (inter[nz] / union[nz])
    both_zero = (r[:, None] == 0) & (r[None, :] == 0)
    D[both_zero] = 0.0
    np.fill_diagonal(D, 0.0)
    return np.clip(D, 0.0, 1.0)


def permanova_jaccard(D, y_int, n_perm=999, rng=None):
    """Exact Anderson (2001) PERMANOVA R^2, pseudo-F, and permutation p-value."""
    if rng is None:
        rng = np.random.default_rng(42)
    N = D.shape[0]
    G = int(np.max(y_int)) + 1
    D2 = (D.astype(np.float64)) ** 2
    # Total sum of squared dissimilarities / (2*N)
    ss_total = 0.5 * np.sum(D2) / float(N)
    if ss_total <= 0:
        return 0.0, 0.0, 1.0

    def calc_ss_within(labels):
        M = np.zeros((N, G), dtype=np.float64)
        M[np.arange(N), labels] = 1.0
        counts = np.sum(M, axis=0)
        # sum_{i,j in g} D2_{ij} = diag(M.T @ D2 @ M)
        # Compute column-by-column to avoid allocating G x G via N x G temp only once
        DM = D2 @ M
        grp_sums = np.sum(M * DM, axis=0)
        valid = counts > 0
        return 0.5 * float(np.sum(grp_sums[valid] / counts[valid]))

    ss_w = calc_ss_within(y_int)
    ss_b = max(0.0, ss_total - ss_w)
    r2 = ss_b / ss_total
    f_obs = (ss_b / max(1, G - 1)) / max(1e-15, (ss_w / max(1, N - G)))

    if n_perm <= 0:
        return r2, f_obs, np.nan

    ge_cnt = 1
    for _ in range(n_perm):
        y_p = rng.permutation(y_int)
        ss_wp = calc_ss_within(y_p)
        ss_bp = max(0.0, ss_total - ss_wp)
        f_p = (ss_bp / max(1, G - 1)) / max(1e-15, (ss_wp / max(1, N - G)))
        if f_p >= f_obs - 1e-12:
            ge_cnt += 1
    p_perm = ge_cnt / float(n_perm + 1)
    return r2, f_obs, p_perm


def exact_silhouette(D, y_int):
    """Exact Rousseeuw (1987) mean silhouette score in O(N^2) BLAS."""
    N = D.shape[0]
    G = int(np.max(y_int)) + 1
    M = np.zeros((N, G), dtype=np.float64)
    M[np.arange(N), y_int] = 1.0
    counts = np.sum(M, axis=0)
    S = D.astype(np.float64) @ M  # N x G sum of distances to each group

    own_cnt = counts[y_int]
    own_sum = S[np.arange(N), y_int]
    a = np.where(own_cnt > 1, own_sum / np.maximum(1.0, own_cnt - 1.0), 0.0)

    mean_to_grp = S / np.maximum(1.0, counts[None, :])
    mean_to_grp[np.arange(N), y_int] = np.inf
    b = np.min(mean_to_grp, axis=1)

    denom = np.maximum(a, b)
    s = np.where((own_cnt > 1) & (denom > 0), (b - a) / denom, 0.0)
    return float(np.mean(s))


def knn_cv_accuracy(D, y_int, ks=(5, 15), n_splits=5, seed=42):
    """Stratified K-fold cross-validated k-NN accuracy on precomputed distance matrix D."""
    rng = np.random.default_rng(seed)
    N = D.shape[0]
    G = int(np.max(y_int)) + 1
    folds = np.zeros(N, dtype=np.int32)
    for g in range(G):
        idx_g = np.where(y_int == g)[0]
        idx_g = rng.permutation(idx_g)
        for i, ix in enumerate(idx_g):
            folds[ix] = i % n_splits

    correct = {k: 0 for k in ks}
    for f in range(n_splits):
        test_idx = np.where(folds == f)[0]
        train_idx = np.where(folds != f)[0]
        if test_idx.size == 0 or train_idx.size == 0:
            continue
        D_sub = D[np.ix_(test_idx, train_idx)]
        y_tr = y_int[train_idx]
        max_k = min(max(ks), train_idx.size)
        nn_pos = np.argpartition(D_sub, kth=max_k - 1, axis=1)[:, :max_k]
        # Sort those top max_k neighbors by exact distance
        row_ar = np.arange(test_idx.size)[:, None]
        ord_in = np.argsort(D_sub[row_ar, nn_pos], axis=1)
        nn_sorted = nn_pos[row_ar, ord_in]

        for k in ks:
            kk = min(k, max_k)
            neigh_lbls = y_tr[nn_sorted[:, :kk]]
            # Majority vote (ties broken by closest neighbor order via bincount)
            preds = np.array([np.bincount(row, minlength=G).argmax() for row in neigh_lbls])
            correct[k] += int(np.sum(preds == y_int[test_idx]))

    return {k: correct[k] / float(N) for k in ks}


def ari_and_nmi(D, y_int):
    """Agglomerative average-linkage clustering on D -> exact ARI and NMI."""
    N = D.shape[0]
    G = int(np.max(y_int)) + 1
    cond = squareform(D.astype(np.float64), checks=False)
    Z = linkage(cond, method="average")
    pred = fcluster(Z, t=G, criterion="maxclust") - 1
    K = int(np.max(pred)) + 1

    C = np.zeros((G, K), dtype=np.float64)
    np.add.at(C, (y_int, pred), 1.0)

    # ARI
    sum_comb_c = np.sum(C * (C - 1.0) * 0.5)
    a = np.sum(C, axis=1)
    b = np.sum(C, axis=0)
    sum_comb_a = np.sum(a * (a - 1.0) * 0.5)
    sum_comb_b = np.sum(b * (b - 1.0) * 0.5)
    total_comb = N * (N - 1.0) * 0.5
    prod_ab = (sum_comb_a * sum_comb_b) / max(1.0, total_comb)
    mean_ab = 0.5 * (sum_comb_a + sum_comb_b)
    ari = float((sum_comb_c - prod_ab) / max(1e-15, mean_ab - prod_ab))

    # NMI
    P = C / float(N)
    pa = a / float(N)
    pb = b / float(N)
    nz = P > 0
    mi = float(np.sum(P[nz] * np.log(P[nz] / (pa[:, None] * pb[None, :])[nz])))
    ha = -float(np.sum(pa[pa > 0] * np.log(pa[pa > 0])))
    hb = -float(np.sum(pb[pb > 0] * np.log(pb[pb > 0])))
    nmi = float(2.0 * mi / max(1e-15, ha + hb))
    return ari, nmi


def sample_null_matrix(mat_orig_sub, k_counts, emp_probs=None, rng=None):
    """Sample k_i random additions strictly from U \\ M_i per organism i."""
    if rng is None:
        rng = np.random.default_rng()
    N, P = mat_orig_sub.shape
    X_null = np.zeros((N, P), dtype=np.uint8)
    for i in range(N):
        ki = int(k_counts[i])
        if ki <= 0:
            continue
        cand = np.where(~mat_orig_sub[i])[0]
        if cand.size <= ki:
            X_null[i, cand] = 1
            continue
        if emp_probs is None:
            chosen = rng.choice(cand, size=ki, replace=False)
        else:
            w = emp_probs[cand].copy()
            s = w.sum()
            if s <= 0 or np.count_nonzero(w > 0) < ki:
                w = w + 1e-6
                s = w.sum()
            w /= s
            chosen = rng.choice(cand, size=ki, replace=False, p=w)
        X_null[i, chosen] = 1
    return X_null


def evaluate_matrix(X_bool, y_int, n_perm=999, seed=42):
    D = jaccard_distance_matrix(X_bool)
    r2, f_stat, p_perm = permanova_jaccard(D, y_int, n_perm=n_perm, rng=np.random.default_rng(seed))
    sil = exact_silhouette(D, y_int)
    knn = knn_cv_accuracy(D, y_int, ks=(5, 15), n_splits=5, seed=seed)
    ari, nmi = ari_and_nmi(D, y_int)
    return {
        "permanova_R2": r2,
        "permanova_F": f_stat,
        "permanova_p_perm": p_perm,
        "silhouette": sil,
        "knn5_acc": knn[5],
        "knn15_acc": knn[15],
        "ari": ari,
        "nmi": nmi,
    }


def main():
    t0 = time.time()
    mat_data = sio.loadmat(os.path.join(RES_DIR, "agora_db_binary_matrices.mat"), squeeze_me=True)
    model_names = [str(m) for m in mat_data["modelNames"]]
    has_clean = np.asarray(mat_data["has_clean"], dtype=int)
    mat_all_rxns = np.asarray(mat_data["mat_all_rxns"], dtype=bool)
    mat_new_rxns = np.asarray(mat_data["mat_new_rxns"], dtype=bool)
    mat_orig_rxns = np.asarray(mat_data["mat_orig_rxns"], dtype=bool)
    mat_all_ss = np.asarray(mat_data["mat_all_ss"]) > 0
    mat_new_ss = np.asarray(mat_data["mat_new_ss"]) > 0

    tax_df = pd.read_csv(os.path.join(RES_DIR, "agora2_taxonomy_7302.csv"))
    id_col = tax_df.columns[0]
    tax_df[id_col] = tax_df[id_col].astype(str)
    tax_map = tax_df.set_index(id_col)

    name_to_row = {m: idx for idx, m in enumerate(model_names)}
    valid_models = [m for m in model_names if m in tax_map.index]
    print(f"Matched {len(valid_models)} / {len(model_names)} models to AGORA2_details.xlsx taxonomy.")

    tax_aligned = tax_map.loc[model_names]
    emp_freq = np.mean(mat_new_rxns, axis=0) + 1e-5

    B_NULL = 100
    summary_rows = []
    null_dist_rows = []

    for scope_name, scope_mask in [("All_7302_AGORA2", np.ones(len(model_names), dtype=bool)),
                                   ("CLEAN_6488_Only", has_clean == 1)]:
        sub_tax = tax_aligned[scope_mask]
        for level in ["Class", "Family"]:
            top20 = sub_tax[level].value_counts().nlargest(20).index.tolist()
            in_top20 = scope_mask & tax_aligned[level].isin(top20).to_numpy()
            idx_sub = np.where(in_top20)[0]
            raw_lbls = tax_aligned.iloc[idx_sub][level].astype(str).to_numpy()
            uniq_lbls, y_int = np.unique(raw_lbls, return_inverse=True)
            n_sub = len(idx_sub)
            print(f"\n=== [{scope_name} | Top-20 {level}] N = {n_sub}, G = {len(uniq_lbls)} ===")

            # 1) Evaluate Observed Feature Matrices
            for feat_name, X_full, n_p in [
                ("Newly_Added_Reactions", mat_new_rxns, 999),
                ("All_GapFilled_Reactions", mat_all_rxns, 999),
                ("Original_AGORA2_Reactions", mat_orig_rxns, 199),
                ("Newly_Added_Subsystems_Binary", mat_new_ss, 999),
                ("All_GapFilled_Subsystems_Binary", mat_all_ss, 199),
            ]:
                X_sub = X_full[idx_sub]
                obs = evaluate_matrix(X_sub, y_int, n_perm=n_p, seed=42)
                print(f"  {feat_name:32s}: R2={obs['permanova_R2']:.4f} (F={obs['permanova_F']:.1f}, p={obs['permanova_p_perm']:.4f}) | "
                      f"Sil={obs['silhouette']:.4f} | 5-NN={obs['knn5_acc']:.4f} | ARI={obs['ari']:.4f} | NMI={obs['nmi']:.4f}")
                summary_rows.append({
                    "scope": scope_name,
                    "taxonomic_level": level,
                    "n_models": n_sub,
                    "n_taxa": len(uniq_lbls),
                    "feature_set": feat_name,
                    **obs,
                })

            # 2) Run B = 100 Monte Carlo Null Realizations on Newly Added Reactions (for All_7302 & CLEAN_6488)
            orig_sub = mat_orig_rxns[idx_sub]
            k_sub = np.sum(mat_new_rxns[idx_sub], axis=1)
            obs_new = [r for r in summary_rows
                       if r["scope"] == scope_name and r["taxonomic_level"] == level
                       and r["feature_set"] == "Newly_Added_Reactions"][0]

            for null_type, probs in [("Null_Uniform_CandidatePool", None),
                                     ("Null_FreqWeighted_CandidatePool", emp_freq)]:
                rng = np.random.default_rng(1000 if probs is None else 2000)
                null_metrics = []
                for b in range(B_NULL):
                    X_b = sample_null_matrix(orig_sub, k_sub, emp_probs=probs, rng=rng)
                    m_b = evaluate_matrix(X_b, y_int, n_perm=0, seed=100 + b)
                    null_metrics.append(m_b)
                    null_dist_rows.append({
                        "scope": scope_name,
                        "taxonomic_level": level,
                        "null_model": null_type,
                        "rep": b + 1,
                        **m_b,
                    })

                df_b = pd.DataFrame(null_metrics)
                r2_mean, r2_sd = df_b["permanova_R2"].mean(), df_b["permanova_R2"].std()
                sil_mean, sil_sd = df_b["silhouette"].mean(), df_b["silhouette"].std()
                k5_mean, k5_sd = df_b["knn5_acc"].mean(), df_b["knn5_acc"].std()
                ari_mean, ari_sd = df_b["ari"].mean(), df_b["ari"].std()
                nmi_mean, nmi_sd = df_b["nmi"].mean(), df_b["nmi"].std()
                z_r2 = (obs_new["permanova_R2"] - r2_mean) / max(1e-12, r2_sd)
                fe_r2 = obs_new["permanova_R2"] / max(1e-12, r2_mean)
                p_emp = (1 + int((df_b["permanova_R2"] >= obs_new["permanova_R2"]).sum())) / float(B_NULL + 1)

                print(f"  {null_type:32s}: R2={r2_mean:.4f}+-{r2_sd:.4f} (Obs/Null={fe_r2:.1f}x, Z={z_r2:.1f}, p_emp={p_emp:.4g}) | "
                      f"Sil={sil_mean:.4f}+-{sil_sd:.4f} | 5-NN={k5_mean:.4f}+-{k5_sd:.4f} | ARI={ari_mean:.4f}+-{ari_sd:.4f}")

                summary_rows.append({
                    "scope": scope_name,
                    "taxonomic_level": level,
                    "n_models": n_sub,
                    "n_taxa": len(uniq_lbls),
                    "feature_set": f"{null_type}_MeanOf{B_NULL}",
                    "permanova_R2": r2_mean,
                    "permanova_F": df_b["permanova_F"].mean(),
                    "permanova_p_perm": p_emp,
                    "silhouette": sil_mean,
                    "knn5_acc": k5_mean,
                    "knn15_acc": df_b["knn15_acc"].mean(),
                    "ari": ari_mean,
                    "nmi": nmi_mean,
                    "permanova_R2_sd": r2_sd,
                    "fold_enrichment_R2": fe_r2,
                    "z_score_R2": z_r2,
                })

    sum_df = pd.DataFrame(summary_rows)
    null_df = pd.DataFrame(null_dist_rows)
    sum_df.to_csv(os.path.join(RES_DIR, "q424_taxonomic_clustering_summary.csv"), index=False)
    null_df.to_csv(os.path.join(RES_DIR, "q424_null_distributions_B100.csv"), index=False)

    # Plot Clean Comparison Figure (Observed Newly Added vs Nulls vs All Reactions, Class & Family)
    plot_q424_summary(sum_df, null_df)
    print(f"\nCompleted Query 4.2.4 analysis in {time.time() - t0:.1f}s.")


def plot_q424_summary(sum_df, null_df):
    sub = sum_df[sum_df["scope"] == "All_7302_AGORA2"].copy()
    metrics_cfg = [
        ("permanova_R2", "PERMANOVA $R^2$"),
        ("knn5_acc", "5-NN Taxonomic Accuracy"),
        ("nmi", "Normalized Mutual Info (NMI)"),
        ("silhouette", "Jaccard Silhouette Score"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    axes = axes.flatten()

    groups = [
        ("Uniform Null\n($U \\setminus M_i$)", "Null_Uniform_CandidatePool_MeanOf100", "#cbd5e1"),
        ("Freq-Matched Null\n($U \\setminus M_i$)", "Null_FreqWeighted_CandidatePool_MeanOf100", "#94a3b8"),
        ("SPECTRA Newly\nAdded Rxns", "Newly_Added_Reactions", "#1d4ed8"),
        ("All Gap-Filled\nModel Rxns", "All_GapFilled_Reactions", "#0f766e"),
    ]

    for ax, (mcol, ylabel) in zip(axes, metrics_cfg):
        x = np.arange(len(groups))
        w = 0.35
        for offset, lvl, hatch, alpha in [(-w/2, "Class", "", 0.95), (w/2, "Family", "//", 0.82)]:
            vals = []
            errs = []
            for _, fkey, _ in groups:
                row = sub[(sub["taxonomic_level"] == lvl) & (sub["feature_set"] == fkey)]
                v = float(row[mcol].iloc[0])
                vals.append(v)
                if "Null_" in fkey:
                    nd = null_df[(null_df["scope"] == "All_7302_AGORA2") &
                                 (null_df["taxonomic_level"] == lvl) &
                                 (null_df["null_model"] == fkey.replace("_MeanOf100", ""))]
                    errs.append(float(nd[mcol].std()))
                else:
                    errs.append(0.0)
            bars = ax.bar(
                x + offset, vals, width=w * 0.92,
                color=[g[2] for g in groups], edgecolor="#1e293b", linewidth=1.4,
                hatch=hatch, alpha=alpha, yerr=errs, capsize=3,
                label=f"Top 20 {lvl}" if ax is axes[0] else None,
            )
            for b_rect, v in zip(bars, vals):
                ax.text(
                    b_rect.get_x() + b_rect.get_width() / 2.0,
                    v + (0.018 if v >= 0 else -0.045),
                    f"{v:.3f}", ha="center", va="bottom", fontsize=8.8, fontweight="bold",
                )

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(1.8)
        ax.spines["bottom"].set_linewidth(1.8)
        ax.axhline(0.0, color="#334155", lw=1.0, ls="--")
        ax.set_xticks(x)
        ax.set_xticklabels([g[0] for g in groups], fontsize=10, fontweight="bold")
        ax.set_ylabel(ylabel, fontsize=12.5, fontweight="bold")
        ymin = min(0.0, ax.get_ylim()[0] - 0.04)
        ymax = ax.get_ylim()[1] * 1.18
        ax.set_ylim(ymin, ymax)

    axes[0].legend(frameon=False, fontsize=11, loc="upper left")
    fig.suptitle(
        "Quantitative Taxonomic Clustering in Jaccard Space: Newly Added vs. Null & Full Reconstructions",
        fontsize=13.5, fontweight="bold", y=1.01,
    )
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(PLOT_DIR, f"fig_q424_taxonomic_clustering.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
