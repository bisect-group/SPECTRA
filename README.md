<h1 align="center">
<table border="0">
  <tr>
    <td>
      <img src="images/SPECTRA_logo.png" width="80" height="80">
    </td>
    <td>
      <div align="center">
      <b>SPECTRA: Scalable Platform for Extracting</b><br>
      <b>Constraint-based Top-down Reconstructions and Analysis</b>
      </div>
    </td>
  </tr>
</table>
</h1>

# Overview

`SPECTRA` is a unified, scalable mathematical programming framework for flux consistency checking, context-specific metabolic model extraction, database-scale gap filling, microbial community reconstruction, and minimal microbiome design.

> **This `paper_codes` branch holds the manuscript reproducibility scripts, benchmark configurations, figure-rendering pipelines, and lightweight summary datasets** for the *Genome Biology* manuscript.
>
> The core `SPECTRA` software packages live on the `main` branches of their respective repositories:
> - **MATLAB package (`SPECTRA`):** https://github.com/bisect-group/SPECTRA (`main` branch; documentation at https://spectra-cobra-matlab.readthedocs.io/en/latest/)
> - **Python package (`spectra-cobra`):** https://github.com/bisect-group/spectra-cobra (`main` branch; documentation at https://spectra-cobra.readthedocs.io/en/latest/)

# Public Data, Model Archives, and Software Links

To keep this Git repository fast to clone and free of multi-gigabyte binary archives, large model collections (such as the 7,302 refined AGORA2 `.mat`/SBML reconstructions) and external transcriptomic matrices are archived in permanent public repositories, while all reproducibility scripts (`.m`, `.py`, `.sh`), `Recon3D+`, curated reference sets, and lightweight summary tables (`< 25 MB`) are tracked directly on this branch.

| Resource | Repository / Branch | Public Link |
| :-- | :-- | :-- |
| Refined AGORA2 reconstructions (7,302 gap-filled models: 6,488 CLEAN-weighted + 814 unweighted fallback) & benchmark archives | Zenodo (Concept DOI) | https://doi.org/10.5281/zenodo.24671647 |
| CCLE human cancer transcriptomics (1,479 cell lines, DepMap Public 23Q4) | Figshare | https://doi.org/10.25452/figshare.plus.24667905.v2 |
| `SPECTRA` MATLAB toolbox (`spectraCC`, `spectraME`, `spectraCCME`, `minimalMicrobiome`, `minNet`) | GitHub (`main`) | https://github.com/bisect-group/SPECTRA |
| `spectra-cobra` Python package (COBRApy interface) | GitHub (`main`) | https://github.com/bisect-group/spectra-cobra |
| `SPECTRA` MATLAB documentation | Read the Docs | https://spectra-cobra-matlab.readthedocs.io/en/latest/ |
| `spectra-cobra` Python documentation | Read the Docs | https://spectra-cobra.readthedocs.io/en/latest/ |

# Installation & Setup

## Software Prerequisites
- **MATLAB** (R2021a or newer) with the [COBRA Toolbox v3.0+](https://opencobra.github.io/cobratoolbox/stable/index.html)
- **LP / MILP Solver:** Gurobi (9.1+ / 11.0+) or IBM ILOG CPLEX (with `feasTol = 1e-8`, `optTol = 1e-8`)
- **Python 3.10+** (`numpy`, `scipy`, `pandas`, `matplotlib`, `seaborn`, `scikit-learn`, `openpyxl`) for statistical analysis and publication figure rendering

## Side-by-Side Clone & Path Configuration

Clone only the latest commit of the `SPECTRA` MATLAB source (`main`) alongside this `paper_codes` branch:

```bash
git clone --depth 1 --single-branch --branch main https://github.com/bisect-group/SPECTRA.git
git clone --depth 1 --single-branch --branch paper_codes https://github.com/bisect-group/SPECTRA.git SPECTRA-paper
```

Add `SPECTRA/src` to your MATLAB path before running any benchmark or case-study script:

```matlab
initCobraToolbox(false);
changeCobraSolver('gurobi', 'all');
addpath(genpath('path/to/SPECTRA/src'));
cd('path/to/SPECTRA-paper');
```

# Manuscript Section & Figure Mapping

Every figure, case study, and supplementary benchmark in the *Genome Biology* manuscript maps directly to the directories below.

## 1. Figure 2 & Supplementary Benchmarks: Runtime, Flux Consistency, and Toy Networks
**Folders:** `RuntimeComparisons/`, `LP7_vs_LPf/`, `Toy_models/`

Benchmarks `spectraME`, `spectraCCME`, and `spectraCC` against `FASTCORE`, `SWIFTCORE`, `FASTCC`, `SWIFTCC`, and `FASTERCC` across consistent and inconsistent `Recon3D` submodels, expanded multi-cluster `Recon3D` models (up to ~184,000 reactions), random-media AGORA2 communities, and the whole-body Harvey reconstruction, alongside illustrative toy-network demonstrations.

- **Reproducibility scripts:**
  - `RuntimeComparisons/scripts/fig2_init_env.m`: Initializes Gurobi and COBRA Toolbox and bootstraps isolated `fastcore_noremgene` and `swiftcore_noremgene` wrappers so post-extraction unused-gene pruning (`removeUnusedGenes`) is disabled across all compared extraction algorithms (Methods 5.8).
  - `RuntimeComparisons/scripts/run_fig2a_me_task.m`: Model extraction (`spectraME` vs. `Fastcore` and `Swiftcore`) on consistent `Recon3D` across 10 core sizes (Fig. 2a, SI Figs. S9 to S10).
  - `RuntimeComparisons/scripts/run_fig2b_ccme_task.m`: Simultaneous consistency checking and model extraction (`spectraCCME` vs. two-step pipelines) on inconsistent `Recon3D` (Fig. 2b).
  - `RuntimeComparisons/scripts/run_fig2c_cc_task.m` & `run_fig2c_single_draw.m`: Flux consistency checking (`spectraCC` vs. `FASTERCC`, `FASTCC`, `SWIFTCC`) with FVA adjudication (Fig. 2c).
  - `RuntimeComparisons/scripts/run_all_si_toys.m` & `Toy_models/`: Reproduces all Supplementary Section S1.1 to S1.7 toy-network examples (stoichiometric vs. topological consistency, reversible pathways, random weights, and alternative optima).
  - `RuntimeComparisons/scripts/plot_and_summarize_fig2_v2.py`: Aggregates runs and renders Fig. 2 and SI extracted-size summaries.
  - `RuntimeComparisons/FASTERCC_comparison/`: Full scalability harness (`bench_variants.m`, `harvey_fixpoint.m`, `fastercc_lp_backend/`) and result tables (`results_csv/`).
  - `LP7_vs_LPf/LP7_LPf.m`: Direct LP-efficiency comparison between `LPforwardCC` and `FASTCORE` LP7.
- **Summary tables:**
  - `RuntimeComparisons/tables/fig2a_me_*.csv`, `fig2b_ccme_*.csv`, `fig2c_cc_*.csv`, `fig2c_fva_adjudication.csv`, and `si_extracted_sizes_panel_*.csv`.
  - `RuntimeComparisons/FASTERCC_comparison/results_csv/*.csv` and `all_results.csv`.

## 2. Figure 3 / Case Study 1: Database-Scale AGORA2 Gap Filling & CLEAN Sequence Weighting
**Folders:** `gapFilledAGORA_DB/`, `RandomReactionRemovalAGORA/`, `Verify_new_reactions_AGORA_using_DL/`

Evaluates `SPECTRA` (`minNetLP` and `minNetMILP`) against `fastGapFill` under 30% random reaction deletion across AGORA2, and refines all 7,302 AGORA2 human gut microbial reconstructions using deep-learning `CLEAN` Enzyme Commission (EC) sequence-similarity weights (`6,488` organisms with reference proteomes; `814` unweighted fallback models).

- **30% Random Deletion Benchmark (Fig. 3a, SI Figs. S12 to S13):**
  - Scripts: `RandomReactionRemovalAGORA/scripts_v2/run_spectrame_chunk.m`, `run_fastgapfill_chunk.m`, `aggregate_all_30del.m`, `plot_30del_performance.py` (plus single-model templates in `RandomReactionRemovalAGORA/GapFillAGORADraftModels.m`).
  - Summary tables: `RandomReactionRemovalAGORA/table_6runs_overview.csv`, `stats_audit_30del.csv`, and all six per-organism result tables `summary_{fastGapFill,minNetLP,minNetMILP}_{unweighted,weighted}_30.csv`.
- **7,302-Organism AGORA2 Database Refinement, Phylogeny, & Taxonomic Clustering (Fig. 3b to 3c, Additional file 2):**
  - Scripts: `gapFilledAGORA_DB/BuildUmodelFromAGORAdb.m`, `gapFilledAGORA_DB/scripts_v2/export_umodel_ec.m`, `build_clean_weights.py`, `run_agora_db_gapfill_chunk.m`, `aggregate_agora_db_and_tsne.m`, `run_q424_taxonomic_clustering.py`, `render_fig3ac_and_si_fir.py`, `render_fig3b_phylo_fir.py`, and `Verify_new_reactions_AGORA_using_DL/getECmatch.m`.
  - Summary tables & inputs:
    - `Verify_new_reactions_AGORA_using_DL/Data_S9_New_AGORA_clean_Results.csv` (**Additional file 2**: per-organism taxonomy, CLEAN weight regime, blocked reactions before/after gap filling, and newly added reactions across all 7,302 AGORA2 models).
    - `gapFilledAGORA_DB/summary_agora2_db_gapfill_7302.csv`, `agora2_taxonomy_7302.csv`, `q424_taxonomic_clustering_summary.csv`, `q424_null_distributions_B100.csv`, `ConsUmodel.mat`, `AGORA2_details.xlsx`, and `Visualisations/Results/tsne_mat_{all,new}_ss.csv`.
  - **Public model archive:** All 7,302 refined AGORA2 reconstructions are deposited on Zenodo at https://doi.org/10.5281/zenodo.24671647.

## 3. Figure 4 / Case Study 2: Synthetic Human Gut Community (`hCom`) Gap Filling & Multi-Scale `COMMIT` Benchmark
**Folder:** `hCOM_community/`

Demonstrates community-scale metabolic gap filling on the 104-species synthetic human gut microbiome (`hCom`) under defined `SAAC` medium (`SAACmedia.xlsx`) using both CarveMe universal models and 93-species AGORA2 30%-deletion models, and benchmarks multi-scale community gap filling (`k = 5` to `k = 104` species) against `COMMIT`.

- **Reproducibility scripts (`hCOM_community/scripts_v2/` & legacy templates):**
  - `run_v2_carveme_k104.m` & `CommunityGapFilling/`: Community-scale vs. single-species LP and MILP gap filling of the 104 CarveMe draft models with sequence-derived reaction weights (`Carveme_results/*/scores.tsv`, `gram_stain.csv`, `SAACmedia.xlsx`) (Fig. 4a to 4b).
  - `q43_commit_core.m`, `run_v2_commit_scaling_task.m`, `run_v2_commit_k104.m`, `run_v2_pkg1a_scaling.m`: Multi-scale runtime and added-reaction scaling (`k = 5..104` species) comparing `SPECTRA` LP/MILP against `COMMIT` (Fig. 4c).
  - `run_v2_agora_main.m`, `run_v2_commit_agora93.m`, `run_v2_consmodel.m`, `run_v2_consmodel_open_2stage.m`, & `RandomDeletion_AGORA/`: 93-species AGORA2 30%-deletion recovery benchmark (recall, precision, F1, Jaccard) and media/pool ablation controls (Fig. 4d, SI Figs. S18 to S20).
  - `make_v2_q43_figures_and_stats.py`: Computes exact Wilcoxon signed-rank statistics and generates Case Study 2 plots.
- **Summary tables & media definitions:**
  - `hCOM_community/gram_stain.csv` (**Additional file 9**) and `hCOM_community/SAACmedia.xlsx` (**Additional file 10**).
  - `hCOM_community/results_v2/all_wilcoxon_exact_pvalues.csv`, `pkg1b_carveme_fullcore/*.csv`, `pkg1_hcom_scaling/*.csv`, `pkg1_agora_commit/*.csv`, and `pkg2_agora/*.csv`.

## 4. Figure 5 / Case Study 3: `Recon3D+`, 1,479 CCLE Cancer CSMs, & Paired FVA / RHMC MCMC Flux Analysis
**Folders:** `Recon3D+/`, `BuildCancerModels/`

Introduces the curated flux-consistent human metabolic network `Recon3D+` (`11,303` reactions, `3,092` genes, `6,388` metabolites), reconstructs context-specific models across all `1,479` CCLE cancer cell lines from DepMap Public 23Q4 transcriptomics, and characterizes dysregulated cancer pathways across 20 paired cancer vs. tissue-matched non-cancerous CSMs via Flux Variability Analysis (FVA), Flux Span Ratio (FSR), hypergeometric Flux Enrichment Analysis (FEA), and 80-chain Riemannian Hamiltonian Monte Carlo (RHMC) uniform polytope flux sampling.

- **`Recon3D+` Model & Curated References (`Recon3D+/`):**
  - `Recon3D+/AdditionalGPRrules_Recon3D+.xls` (**Additional file 3**: updated GPR rules for former orphan reactions).
  - `Recon3D+/UpdatedRecon3D.mat` (**Additional file 4**: flux-consistent `Recon3D+` MATLAB COBRA model) & `consRecon3DGeneSymbol.mat`.
  - `Recon3D+/CancerCoreReactions.csv` & `BuildCancerModels/coverage_core/CancerCoreReactions.csv` (**Additional file 5**: 135 curated cancer hallmark reactions).
- **1,479 CCLE CSM Reconstruction & Hallmark Recovery (Fig. 5c):**
  - Public input transcriptomics: DepMap Public 23Q4 at https://doi.org/10.25452/figshare.plus.24667905.v2.
  - Scripts: `BuildCancerModels/DepMapModels_Recon/{PrepareDepMapData.m,GiniReactionImportance.m,BuildDepMapModels.m,run_sp_new_array.m,run_fastCoreWeighted_array.m,run_timing_1479_array.m}` (4-CPU node benchmarking without disk I/O or unused-gene pruning inside timing blocks; Methods 5.11) and `BuildCancerModels/coverage_core/analyze_ccle_1479_and_fig5c.py`.
  - Summary tables: `BuildCancerModels/coverage_core/ccle_1479_new_spectra_metrics.csv` and `ccle_1479_new_stats.csv`.
- **Paired Cancer vs. Normal FVA, FSR/FEA, & 80-Chain RHMC MCMC Sampling (Fig. 5d, Additional files 6 to 8):**
  - Scripts: `BuildCancerModels/DepMapModels_Recon/run_fva20_array.m`, `BuildCancerModels/flux_results/{fsranalysis_ccle_sprint.m,run_fsr_fea_mcmc_corroboration.py}`, `BuildCancerModels/flux_sampling/scripts/run_rhmc_new_chain.m`, and `BuildCancerModels/scripts_v2/{analyze_stage2a_1479_and_fsr_fea.py,finalize_stage3_mcmc_and_plots.py}`.
  - Summary tables & workbooks:
    - `BuildCancerModels/flux_results/Data_S4_Upregulated_reactions.xlsx` (**Additional file 6**).
    - `BuildCancerModels/flux_results/Data_S5_Downregulated_reactions.xlsx` (**Additional file 7**).
    - `BuildCancerModels/flux_results/Data_S6_FluxEnrichmentAnalysis.xlsx` (**Additional file 8**).
    - `BuildCancerModels/flux_results/step4_new_fsr_pathways_with_mcmc_corroboration.csv`, `step4_rxn_fsr_mcmc_concordance.csv`, and `BuildCancerModels/flux_sampling/results/{sampling_summary.csv,sampling_per_reaction.csv}`, plus per-cell-line FVA bounds in `BuildCancerModels/fva/ACH-*.xlsx`.

## 5. Supplementary Information: Minimal Microbiome Design Benchmarks
**Folder:** `MinimalMicrobiome/`

Benchmarks `SPECTRA` (`minimalMicrobiome` K-binary indicator-group MILP with pathway exclusion, `minNetLP` IRLS, and single-pass L1) against `minMicrobiome` across the 9-species synthetic gut consortium (`MinimalMicrobiome/models/*.mat`) and multi-scale `hCom` communities under defined dietary constraints.

- **Reproducibility scripts:**
  - `MinimalMicrobiome/scripts/q41_init.m`, `run_exp1_microbiome.m`, `setup_backends_on_fir.sh`, `minmicro_backend/`, `sample_diet.txt`, and `analyze_and_plot_q41.py` (alongside standalone templates `MinimalMicrobiome/createCommModel.m` and `getMinMicrobiome.m`).
- **Summary tables:**
  - `MinimalMicrobiome/exp1_bench9_summary.csv` (9-species consortium benchmark across target growth/SCFA regimes).
  - `MinimalMicrobiome/exp1_scale_merged.csv` (multi-scale `hCom` community parsimony and runtime scaling).

## 6. Publication Visualisations & Dataset-Wide Statistical Audit
**Folder:** `Visualisations/`

Contains the Python scripts, Jupyter notebooks, and unified hypothesis-test audit used to render the finalized main and supplementary manuscript figures.

- **Key scripts & audit tables:**
  - `Visualisations/finalize_approved_figs_and_stats_audit.py`: Renders harmonized publication figures and computes the complete hypothesis-test audit (`Visualisations/full_manuscript_stats_audit.csv`: paired Wilcoxon signed-rank and unpaired Mann-Whitney U tests with Holm-Bonferroni FWER and Benjamini-Hochberg FDR adjustments).
  - `Visualisations/apply_fig3a_and_1sided_holm_fir.py`: Renders Figure 3a (`pre_rec_f1_jac_ran_rem.pdf`) and 1-sided Holm-Bonferroni-adjusted supplementary benchmark violins.
  - `Visualisations/fix_s11_s13_fir.py`: Renders SI Fig. S11 (`SPECTRA_extracted_model_sizes`) and SI Fig. S13 (`cm_random_rxn_rem`).
  - `Visualisations/render_fig4d_fir.py`, `render_fig5a_recon3d_counts.py` (`recon3d_plus_counts.pdf`), and `calibrate_fig5b_height_fir.py` (`Top_20_recon3d_pathways.pdf`).
  - `Visualisations/Runtime_SPECTRA_*.py` & `.ipynb`: Runtime figure scripts for Figure 2.

# Quick Index of Manuscript Additional Files (Additional Files 2 to 10)

| Manuscript File | Description | Path on `paper_codes` |
| :-- | :-- | :-- |
| Additional file 2 | Refined AGORA2 gap-filling summary (7,302 models) | `Verify_new_reactions_AGORA_using_DL/Data_S9_New_AGORA_clean_Results.csv` |
| Additional file 3 | `Recon3D+` updated GPR rules | `Recon3D+/AdditionalGPRrules_Recon3D+.xls` |
| Additional file 4 | `Recon3D+` flux-consistent metabolic model (`11,303` rxns) | `Recon3D+/UpdatedRecon3D.mat` |
| Additional file 5 | 135 curated cancer hallmark reference reactions | `Recon3D+/CancerCoreReactions.csv` & `BuildCancerModels/coverage_core/CancerCoreReactions.csv` |
| Additional file 6 | Upregulated reactions across 10 paired cancer CSMs | `BuildCancerModels/flux_results/Data_S4_Upregulated_reactions.xlsx` |
| Additional file 7 | Downregulated reactions across 10 paired cancer CSMs | `BuildCancerModels/flux_results/Data_S5_Downregulated_reactions.xlsx` |
| Additional file 8 | Hypergeometric Flux Enrichment Analysis & MCMC corroboration | `BuildCancerModels/flux_results/Data_S6_FluxEnrichmentAnalysis.xlsx` |
| Additional file 9 | Gram-staining classifications for 104 `hCom` species | `hCOM_community/gram_stain.csv` & `hCOM_community/CommunityGapFilling/gram_stain.csv` |
| Additional file 10 | Defined `SAAC` medium composition and exchange bounds | `hCOM_community/SAACmedia.xlsx` |

# Applying `SPECTRA` to Your Own Data

To apply `SPECTRA` to custom genome-scale models, multi-omics datasets, or microbial communities, refer to the tutorials and API guides on the `main` branches:
- **MATLAB (`SPECTRA`):** https://github.com/bisect-group/SPECTRA/tree/main
- **Python (`spectra-cobra`):** https://github.com/bisect-group/spectra-cobra/tree/main
