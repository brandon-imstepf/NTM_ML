> **This paper is under review and revision.** Code, data and results in this repository may
> change until the revision is complete.

# NTM Surrogate Models

Machine-learning surrogates that speed up simulations of the **Network Transport Model (NTM)**
of tau protein spread in the brain.

The NTM moves tau between brain regions (the nodes of the structural connectome) along
white-matter tracts (its edges). At every time step and on every edge, the numeric NTM solves a
nonlinear boundary-value problem for two quantities:

- **φ_τ**, the tau flux along the edge;
- **Δ_τ**, the edge mass correction (the sensitivity of φ_τ to the tau at the edge's start).

These edge solves take most of the simulation time. This repository trains models that predict
φ_τ and Δ_τ directly from six inputs: the parameters γ, λ, δ and ε, and the concentrations N₁ and
N₂ at the two ends of the edge. It then plugs these models into the network simulation in place
of the solver. The result is the **surrogate NTM (sNTM)**.

Five surrogates are compared:

- linear regression (LR);
- symbolic regression with PySR (SR);
- 1-nearest-neighbor interpolation (1-NN);
- a Gaussian process (GP);
- a multilayer perceptron (MLP).

<p align="center">
  <img src="docs/figures/ntm_model.png" width="85%" alt="The Network Transport Model: brain regions as nodes, axonal tracts as edges, and the two-neuron compartment model on each edge">
</p>
<p align="center"><em>The Network Transport Model. Each edge is a two-neuron, multi-compartment
system; the surrogates replace the edge solve.</em></p>

## Contents

- [How it fits together](#how-it-fits-together)
- [Results at a glance](#results-at-a-glance)
- [Repository layout](#repository-layout)
- [Requirements](#requirements)
- [Getting started](#getting-started)
- [Data format](#data-format)
- [Reproducing the results](#reproducing-the-results)

## How it fits together

<p align="center">
  <img src="docs/figures/workflow.png" width="85%" alt="Workflow: generate single-edge data with the numeric NTM, train LR, SR, 1-NN, GP and MLP surrogates, test them on single edges and in network-wide simulations, then compare anterograde and retrograde transport">
</p>

1. **Generate training data.** Run the numeric single-edge NTM at sampled values of
   (γ, λ, δ, ε, N₁, N₂) and record φ_τ and Δ_τ.
2. **Train the surrogates** on those samples: LR, SR, 1-NN, GP and MLP.
3. **Test them**:
   - on held-out single-edge data;
   - inside full network simulations of the 30-region hippocampal subnetwork of the mouse
     connectome (Allen Mouse Connectivity Atlas, 276 edges), against the numeric NTM over
     180 days.
4. **Analyse** what drives the tau flux (Shapley values), and compare anterograde and
   retrograde transport with the fast MLP sNTM.

## Results at a glance

### Network simulations

The main test is the full network simulation. Every sNTM is compared with the numeric NTM on
the same time grid (151 points over 180 days):

- at the **primary parameter set** (CA1 seed, γ = 0.005, λ = 0.02, δ = 20, ε = 80);
- at 40 further settings:
  - 24 inside the training ranges (8 parameter settings × 3 seed regions);
  - 8 on the edge of the training ranges;
  - 8 outside them.

<p align="center">
  <img src="docs/figures/network_simulations.png" width="85%" alt="Glass-brain tau maps at the seed, day 7, day 15 and day 60, and regional tau curves over 60 days, for the numeric NTM and the LR, SR, 1-NN, GP and MLP sNTMs">
</p>
<p align="center"><em>Tau spread in the numeric NTM and in each sNTM: glass brains (A) and
regional concentration over the first 60 days (B).</em></p>

<p align="center">
  <img src="docs/figures/network_accuracy.png" width="75%" alt="Regional tau of each sNTM against the numeric NTM at months 1, 3 and 5, with the slope b of a fit through the origin, R squared and NMSE for each model">
</p>
<p align="center"><em>Regional tau of each sNTM against the numeric NTM at months 1, 3 and 5,
at the primary parameter set. A slope b = 1 means no proportional bias.</em></p>

Median NMSE against the numeric NTM, over regions and time (lower is better). The number of
runs that did not finish (non-finite values) is in parentheses:

| sNTM | Inside the ranges (24) | Edge of the ranges (8) | Outside the ranges (8) |
|---|---|---|---|
| LR   | 0.29 (0)    | 1.4 (2)  | 1.2 (2) |
| SR   | 0.33 (0)    | 1.3 (2)  | 1.1 (0) |
| 1-NN | 0.085 (0)   | 0.59 (0) | 1.4 (0) |
| GP   | 0.12 (1)    | 1.6 (1)  | 1.0 (2) |
| MLP  | **9.0×10⁻⁴** (0) | 0.28 (2) | 0.44 (0) |

- **Inside the training ranges, the MLP sNTM reproduces the numeric NTM.** Its median R² stays at
  0.989 or above in every month. At the primary parameter set its slope is b = 1.02–1.03 and
  R² = 0.998.
- **Single-edge accuracy is not enough.** The GP is more accurate than SR and 1-NN on a single
  edge, yet it overshoots in the network (b ≈ 1.5). Edge errors accumulate over time.
- **Every surrogate degrades at the edge of the training ranges and beyond.** Use them inside
  the ranges they were trained on.

### Speed

Run time of one 180-day network simulation (mean ± s.d. over repeated runs):

| Model | Run time (s) | Speedup |
|---|---|---|
| Numeric NTM | 14,254 ± 344 | 1× |
| LR   | 194.5 ± 3.6 | 73× |
| SR   | 194.7 ± 4.8 | 73× |
| 1-NN | 202.0 ± 1.0 | 71× |
| GP   | 280.9 ± 6.7 | 51× |
| MLP  | 195.6 ± 4.6 | 73× |

LR, SR and MLP take almost the same time. The remaining ~195 s is the rest of the simulation (the
node equations), not the surrogate.

### Single edge

Held-out NMSE (Eq. 7 of the paper, MSE / Var), mean ± s.d. over 10³ bootstrap resamples:

| Model | φ_τ | Δ_τ |
|---|---|---|
| LR (feature selected) | 0.356 ± 0.025 | 0.458 ± 0.018 |
| SR   | 0.241 ± 0.023 | 0.258 ± 0.020 |
| 1-NN | 0.0302 ± 0.0091 | 0.038 ± 0.015 |
| GP   | (7.5 ± 4.1)×10⁻³ | (2.36 ± 0.72)×10⁻² |
| MLP  | (9 ± 14)×10⁻⁵ | (1.6 ± 4.6)×10⁻³ |

Shapley values give the same ranking of the inputs for all five surrogates. γ matters most for
both targets; next come N₁ and N₂ for φ_τ, and λ for Δ_τ.

## Repository layout

| Folder | What it contains |
|---|---|
| `data/` | Single-edge training and validation data. The MLP data (11 files of 10⁵ samples) are in `data_neural_network_model/training_data_e6/`; the LR and SR data are in `data_baseline_models/`. |
| `linear_regression/` | LR variants (linear, quadratic, interaction, all terms), forward feature selection, feature importance, and the bootstrap of the variants. |
| `Symbolic_Regression/` | PySR training script, plus error and plotting utilities (see `readme_pysr_runmodes.md`). |
| `griddatan/` | The 1-NN surrogate (`griddatan` 'nearest' on scaled inputs) and its validation; it has its own `README.md`. |
| `gaussian_process-interpolant/` | GP fits and their comparison tables (MATLAB). |
| `mlp_training/` | MLP architecture, hyperparameter grid search with 10-fold cross-validation, SHAP analysis, and the Docker files used for training. |
| `network_validation/` | Network simulations with each surrogate, the cluster scripts that run them, and the analyses behind the paper's tables and figures. Details below. |
| `parameter_recovery/` | Exploratory single-edge parameter-recovery experiments (not part of the paper). |
| `visualizations/` | Notebooks from the first submission, and scripts for talk figures (`ntm_math/`, `jmm_2027/`). |
| `docs/figures/` | Figures used in this README. |

### `network_validation/` in more detail

| File(s) | Purpose |
|---|---|
| `sntm_config.m` | Paths and fixed simulation settings for every run (override with environment variables, below). |
| `make_surrogate.m`, `mlp_forward.m` | Wrap each surrogate as a function the simulator calls instead of its numeric edge solver. |
| `models/` | Model files used in the simulations: MLP weights, compact GP model, LR coefficients. |
| `run_sntm_cases.m`, `run_local.m`, `run_cases.slurm` | Run the rows of a manifest (`manifests/*.csv`), on a PC or as a SLURM array. |
| `gp_manuscript/` | Scripts for the revised paper's tables and figures (see [Reproducing the results](#reproducing-the-results)). |
| `timing_table3.m` | Run-time table from repeated timing runs. |
| `solver_check/` | Diagnosis of the numeric network flux solver. |
| `results/` | CSV results, LaTeX tables and dated logs (`RESULTS_*.md`) with the commands that regenerate them. |
| `CHECKING.md`, `FIG8_OFFSET.md` | How to check cluster runs and compare them; the investigation of the network offsets. |

## Requirements

**Python** (MLP training, LR, SR, some figures): Python 3 with the packages in
`mlp_training/requirements.txt` (PyTorch, scikit-learn, pandas, SHAP and others). SR also needs
[PySR](https://github.com/MilesCranmer/PySR).

**MATLAB** (1-NN, GP, network simulations, analyses): run with MATLAB R2022b and R2026a. The
scripts use the Optimization Toolbox (`fsolve`) and the Statistics and Machine Learning Toolbox
(GP, k-d trees). `run_local.m` also uses the Parallel Computing Toolbox.

**NTM simulator:** the network simulations call the NTM code (`NetworkTransportModel.m` and its
helpers). This code is **not** in this repository. Point the scripts at your copy with the
`NTM_SIM_ROOT` environment variable (see below).

## Getting started

### Train the MLP (Docker)

```bash
cd mlp_training
# copy the training CSVs from data/data_neural_network_model/training_data_e6/
# into mlp_training/training_data/ first
docker build -t ntm-mlp .
./run_container.sh
```

### Fit the linear regressions

Run `linear_regression/classical_regressions.ipynb`, then
`feature_selection_and_importance.ipynb`, in Jupyter.

### Run network simulations (MATLAB)

From `network_validation/`:

```matlab
% where the NTM simulator lives, and where outputs go
setenv('NTM_SIM_ROOT', 'C:\path\to\Tau_Transport');      % folder with Code/ and MatFiles/
setenv('SNTM_OUT_DIR', fullfile(pwd, 'outputs'));

% run every case of a manifest on this machine (finished cases are skipped)
run_local('manifests/surrogate.csv', 4)
```

Each manifest row names the method (`numeric`, `lr`, `sr`, `interp` for 1-NN, `gp`, `mlp`),
the parameters and the seed region. Each case writes one `.mat` file holding:
- the regional concentrations `N`;
- the edge fluxes `F`;
- the edge mass correction `W1`;
- the run time and the settings used.

Other environment variables:

| Variable | Effect |
|---|---|
| `SNTM_SMOKE=1` | A few time steps only, for a quick test of the pipeline. |
| `SNTM_T_END` | Stop at this day. |
| `SNTM_DT_MAX` | Cap the time step (days). |
| `SNTM_RELTOL`, `SNTM_ABSTOL` | ODE tolerances. |

On a SLURM cluster, `run_cases.slurm` runs a manifest as an array job. Its header lists example
commands. `CHECKING.md` explains how to check the results.

## Data format

All single-edge CSVs share these columns:

```
gamma1, lambda1, delta, epsilon, NRow, NCol, FValue, W1
```

- `gamma1`–`NCol`: the six inputs (γ, λ, δ, ε, N₁, N₂);
- `FValue`: tau flux φ_τ (target);
- `W1`: edge mass correction Δ_τ (target).

## Reproducing the results

The scripts below are in `network_validation/gp_manuscript/` and write to its `figures/` folder
or to `network_validation/results/`. Each script's header comment gives its exact calls and
inputs.

| Result | Script(s) |
|---|---|
| Workflow figure | `make_workflow_svg.py` |
| LR and SR results figures | `plot_sr_lr_results.m` |
| 1-NN and GP results figures | `plot_results_variants.m` |
| Single-edge table (Table 1) | `table1_bootstrap.m`, `lr_variants_table1.m`, `gp_single_edge_table.m` |
| Shapley values | `shapley_surrogates.m`, then `plot_shapley_super.py` and `plot_shapley_compare.py` |
| Regional accuracy at the primary parameter set | `plot_fig8_gp.m` (call shown in its header) |
| Network error over all 40 settings | `network_error_all.m`, then `../make_table_network_all.py` |
| Error over time | `plot_mse_var_time.m`, `../plot_network_by_month.py` |
| Run times | `../timing_table3.m` |
| Supplementary error and GP size figures | `plot_supp_error_fig.m`, `plot_supp_gp_size.m` |

Notes:
- The network-simulations figure (`docs/figures/network_simulations.png`) was assembled outside
  this repository. Its glass brains come from `glass_brain_images.m` and its regional curves
  from `plot_trajectory_sets.m`.
- The glass-brain images are made with [Brainframe](https://github.com/Raj-Lab-UCSF/Brainframe).
- The notebooks in `visualizations/` draw the figures of the first submission.
