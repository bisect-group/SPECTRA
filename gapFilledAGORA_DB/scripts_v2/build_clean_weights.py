#!/usr/bin/env python3
"""Derive 2-tier continuous CLEAN reaction penalty weights on fir (CPU-only)."""
import csv
import glob
import json
import os
import time
import numpy as np
import scipy.io as sio

DATA_DIR = os.path.expanduser("~/scratch/q_4_2/data")
CLEAN_DIR = os.path.join(DATA_DIR, "clean_inputs")
UMODEL_TSV = os.path.join(DATA_DIR, "umodel_rxn_ec.tsv")
OUT_MAT = os.path.join(DATA_DIR, "clean_weights_2tier.mat")
OUT_STATS = os.path.join(DATA_DIR, "clean_weights_stats.json")


def load_umodel_ecs(tsv_path):
    rxns = []
    rxn_ecs = []
    with open(tsv_path, "r", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        next(reader)
        for row in reader:
            rxn_id = row[1].strip()
            ec_raw = row[2].strip() if len(row) > 2 else ""
            ecs = []
            if ec_raw:
                for tok in ec_raw.replace(";", ",").split(","):
                    t = tok.strip()
                    if t.startswith("EC:"):
                        t = t[3:].strip()
                    if t:
                        ecs.append(t)
            rxns.append(rxn_id)
            rxn_ecs.append(ecs)
    return rxns, rxn_ecs


def parse_maxsep_csv(filepath):
    ec_max_prob = {}
    with open(filepath, "r", encoding="utf-8", errors="ignore", newline="") as fh:
        reader = csv.reader(fh)
        for row in reader:
            if len(row) < 2:
                continue
            for tok in row[1:]:
                tok = tok.strip()
                if "EC:" not in tok:
                    continue
                if "/" in tok:
                    ec_part, p_part = tok.split("/", 1)
                    ec = ec_part.replace("EC:", "").strip()
                    try:
                        p = float(p_part.strip())
                    except ValueError:
                        p = 0.0
                else:
                    ec = tok.replace("EC:", "").strip()
                    p = 1.0
                if ec:
                    p = min(1.0, max(0.0, p))
                    prev = ec_max_prob.get(ec)
                    if prev is None or p > prev:
                        ec_max_prob[ec] = p
    return ec_max_prob


def main():
    t0 = time.time()
    rxns, rxn_ecs = load_umodel_ecs(UMODEL_TSV)
    n_rxns = len(rxns)
    n_ec_rxns = sum(1 for e in rxn_ecs if len(e) > 0)
    print(f"Loaded ConsUmodel reactions: {n_rxns} ({n_ec_rxns} with EC numbers)", flush=True)

    csv_files = sorted(glob.glob(os.path.join(CLEAN_DIR, "*_maxsep.csv")))
    if not csv_files:
        csv_files = sorted(glob.glob(os.path.join(CLEAN_DIR, "**", "*_maxsep.csv"), recursive=True))
    n_models = len(csv_files)
    if n_models == 0:
        raise RuntimeError(f"No *_maxsep.csv files found under {CLEAN_DIR}")
    print(f"Found {n_models} CLEAN *_maxsep.csv files", flush=True)

    ec_to_rxn_indices = {}
    for i, ecs in enumerate(rxn_ecs):
        for ec in ecs:
            ec_to_rxn_indices.setdefault(ec, []).append(i)

    model_names = []
    W_clean = np.ones((n_rxns, n_models), dtype=np.float64, order="F")
    matched_counts_any = np.zeros(n_models, dtype=np.int32)
    matched_counts_pos = np.zeros(n_models, dtype=np.int32)
    all_best_probs = []

    for m_idx, fp in enumerate(csv_files):
        mname = os.path.basename(fp).replace("_maxsep.csv", "")
        ec_map = parse_maxsep_csv(fp)
        model_names.append(mname)
        all_best_probs.extend(ec_map.values())

        best_rxn_p = {}
        for ec, p_val in ec_map.items():
            r_list = ec_to_rxn_indices.get(ec)
            if r_list is not None:
                for r_i in r_list:
                    prev = best_rxn_p.get(r_i)
                    if prev is None or p_val > prev:
                        best_rxn_p[r_i] = p_val

        matched_counts_any[m_idx] = len(best_rxn_p)
        n_pos = 0
        for r_i, p_star in best_rxn_p.items():
            if p_star > 0.0:
                W_clean[r_i, m_idx] = 1.0 - 0.9 * p_star
                n_pos += 1
        matched_counts_pos[m_idx] = n_pos

        if (m_idx + 1) % 1000 == 0 or (m_idx + 1) == n_models:
            print(f"  Processed {m_idx + 1}/{n_models} ({time.time() - t0:.1f}s)", flush=True)

    probs_arr = np.asarray(all_best_probs, dtype=np.float64)
    active_weights = W_clean[W_clean < 1.0]
    stats = {
        "n_models": int(n_models),
        "n_umodel_rxns": int(n_rxns),
        "n_umodel_ec_rxns": int(n_ec_rxns),
        "weight_formula": "w_{m,i} = 1.0 - 0.9 * max_{e in E_i intersect CLEAN_m} p_m(e) in [0.1, 1.0]",
        "genome_ec_prob_mean": float(np.mean(probs_arr)),
        "genome_ec_prob_median": float(np.median(probs_arr)),
        "genome_ec_prob_frac_gt_0_5": float(np.mean(probs_arr > 0.5)),
        "matched_umodel_rxns_any_mean": float(np.mean(matched_counts_any)),
        "matched_umodel_rxns_prob_gt_0_mean": float(np.mean(matched_counts_pos)),
        "matched_umodel_rxns_prob_gt_0_median": float(np.median(matched_counts_pos)),
        "discounted_weight_mean": float(np.mean(active_weights)) if active_weights.size else 1.0,
        "discounted_weight_median": float(np.median(active_weights)) if active_weights.size else 1.0,
        "discounted_weight_min": float(np.min(active_weights)) if active_weights.size else 1.0,
        "discounted_weight_max": float(np.max(active_weights)) if active_weights.size else 1.0,
        "elapsed_sec": float(time.time() - t0),
    }
    with open(OUT_STATS, "w", encoding="utf-8") as fh:
        json.dump(stats, fh, indent=2)

    sio.savemat(
        OUT_MAT,
        {
            "model_names": np.array(model_names, dtype=object).reshape(-1, 1),
            "U_rxns": np.array(rxns, dtype=object).reshape(-1, 1),
            "W_clean": W_clean,
        },
        do_compression=True,
    )
    print(f"Saved {OUT_MAT} and {OUT_STATS} in {time.time() - t0:.1f}s", flush=True)
    print(json.dumps(stats, indent=2), flush=True)


if __name__ == "__main__":
    main()
