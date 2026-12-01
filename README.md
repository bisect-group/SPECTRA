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

SPECTRA is a unified, scalable MATLAB framework for checking flux consistency and reconstructing metabolic networks from multi-omics data. Built on the COBRA Toolbox, it integrates linear programming (LP) and mixed-integer linear programming (MILP) formulations to extract and curate networks across biological scales: minimal reactomes, context-specific models, gap-filled draft reconstructions, microbial community models, minimal microbiomes, and multi-tissue models.

# Installation & Setup

## Requirements
- MATLAB (R2021a or newer recommended)
- [COBRA Toolbox v3.0](https://opencobra.github.io/cobratoolbox/stable/index.html)
- Optimization solver: Gurobi or IBM CPLEX recommended for MILP formulations (`minNetMILP`, `tradeOff`); LP formulations (`minNetLP`, `optimBiomass`) and `spectraCC` run on any COBRA-supported LP solver, including GLPK.

By default, SPECTRA passes tight tolerances per solve (`feasTol = 1e-9, optTol = 1e-9` for LPs via `lpTolerances`, and `feasTol = 1e-8, optTol = 1e-8, intTol = 1e-9` for MILPs via `milpTolerances`) without modifying global COBRA session settings. Pass `solverTol = 'default'` to use the active COBRA session defaults instead.

## Installation

Clone only the latest commit of the `main` branch:

```bash
git clone --depth 1 --single-branch --branch main https://github.com/bisect-group/SPECTRA.git
cd SPECTRA
```

In MATLAB:

```matlab
initCobraToolbox(false);
addpath(genpath('src'));
changeCobraSolver('gurobi', 'all', 0);
```

# Reproducing the Manuscript

This branch holds the SPECTRA toolbox source code, documentation, tutorials, and unit tests. All manuscript case-study scripts, datasets, and figures live on the [`paper_codes`](https://github.com/bisect-group/SPECTRA/tree/paper_codes) branch:

```bash
git clone --depth 1 --single-branch --branch paper_codes https://github.com/bisect-group/SPECTRA.git SPECTRA-paper
```

# Quick Start

## 1. Flux Consistency Checking and Model Extraction

```matlab
% Load a universal model (ships with the COBRA Toolbox)
model = readCbModel('ecoli_core_model.mat');

% 1. Identify flux-consistent reactions and remove blocked ones
[consistentIDs, nLPs] = spectraCC(model, 1e-3);
blocked = setdiff(1:numel(model.rxns), consistentIDs);
consistent = removeRxns(model, model.rxns(blocked), 'metFlag', false);

% 2. Extract a context-specific model around core reactions (default: minNetLP)
core = {'PGI', 'PFK', 'FBA'};
extracted = spectraME(consistent, core, 1e-3);

% Verify core retention and flux consistency
report = checkExtraction(extracted, core, 1e-3);
disp(report.summary);
```

If the universal model may contain blocked reactions, `spectraCCME` performs consistency checking and model extraction in a single pass, reporting any blocked core reactions rather than failing:

```matlab
[extractedCCME, blockedCore] = spectraCCME(model, {'PGI', 'FRUpts2'}, 1e-3);
```

## 2. Choosing a Network Inference Formulation

| `probType` | Objective | Use Case | Weights |
|---|---|---|---|
| `'minNetLP'` (default) | Minimize weighted flux (chain-normalized Split-Variable $\ell_1$ + IRLS) | Fast LP extraction scaling to hundreds of genome-scale runs | Non-negative (`>= 0`) |
| `'minNetMILP'` | Minimize weighted reaction count | Exact cardinality-minimal network around core reactions | Non-negative (`>= 0`) |
| `'tradeOff'` | Maximize net weight of included reactions | Signed omics evidence (positive rewards, negative penalties) | Any finite real value |
| `'optimBiomass'` | Maximize weighted objective flux minus weighted flux elsewhere | Context-specific extraction coupled to growth | Non-negative (`>= 0`) |

Example with signed evidence weights using `'tradeOff'`:

```matlab
weights = ones(numel(consistent.rxns), 1);
weights(findRxnIDs(consistent, {'SUCDi', 'FRD7', 'FUM', 'MDH'})) = -5;

modelTradeOff = spectraME(consistent, {'PGI'}, 1e-3, 'stoichiometry', ...
    weights, 1, [], 'tradeOff', 600, 0, {}, 0);
```

## 3. Generating Alternative Solutions

Set `nSol > 1` to generate multiple alternative networks. When `altSolMethod` is `[]`, SPECTRA automatically selects `'coreDirection'` for LP formulations (`'minNetLP'`, `'optimBiomass'`) and `'pathwayExclusion'` for MILP formulations (`'minNetMILP'`, `'tradeOff'`):

```matlab
altModels = spectraME(consistent, {'PGI'}, 1e-3, 'stoichiometry', ...
    [], 3, [], 'minNetMILP', 600, 0, {}, 0);
```

# Capabilities Across Biological Scales

All high-level workflows in SPECTRA build directly on `spectraCC`, `spectraME`, and `spectraCCME`:

| Task | Function(s) |
|---|---|
| Flux and topological consistency checking | `spectraCC` |
| Context-specific model extraction | `spectraME`, `spectraCCME`, `spectraME2` |
| Metabolic task evaluation and essentiality | `metabolicTask`, `taskEquation`, `checkTask`, `checkTasks`, `essentialReactionsForTasks`, `parseTaskList` |
| Gap-filling a draft towards growth in media | `gapfillForGrowth` |
| Gap-filling a draft towards metabolic tasks | `gapfillForTasks` |
| Minimal reactome identification | `minimalReactome` |
| Microbial community and multi-tissue assembly | `buildCommunityModel`, `buildMultiTissueModel` |
| Community-level joint gap-filling | `gapfillCommunity` |
| Function-specific minimal microbiome selection | `minimalMicrobiome` |
| Community inspection and decomposition | `communityOrganismOf`, `couplingSummary`, `communitySubset`, `communityWithModel`, `communityDecompose` |
| Independent extraction verification | `checkExtraction` |

### Coupling Constraints (`useCoupling`)
Models constructed with `coupleRxnList2Rxn` or `buildCommunityModel` store linear coupling constraints in `model.C`, `model.d`, and `model.dsense`. By default (`useCoupling = false`), `spectraCC`, `spectraME`, `spectraCCME`, and `minimalReactome` evaluate stoichiometry and box bounds (`S`, `lb`, `ub`) alone; pass `useCoupling = true` whenever coupling constraints are part of the biological specification (such as community or multi-tissue models intended for FBA). `gapfillCommunity` and `minimalMicrobiome` enable `useCoupling` automatically.

# Tutorials & Testing

Self-contained MATLAB Live Script tutorials (`.mlx` and rendered `.html`) are in [`docs/Tutorials`](docs/Tutorials), reference documentation is in [`docs`](docs), and the unit test suite runs via:

```matlab
addpath('test');
runSpectraTests('gurobi');
```

SPECTRA is also available in Python for cobrapy: [spectra-cobra](https://github.com/bisect-group/spectra-cobra).

# Citation

> S, P. K., Sridhar, S., Alsmadi, N., Mahadevan, R., & Bhatt, N. P. (2026). *Generalist method to reconstruct metabolic networks from multi-omics data at large-scale.* bioRxiv. https://doi.org/10.64898/2026.04.02.716249
