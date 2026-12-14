# polykernels: the ECFP models and their attributions

This is a snapshot (9 December 2026) of the code behind the ECFP results we exported
(`export_gpu_ecfp`, files named `(ECFP3_count_512-COUNT)_MLP-GP...` and
`(ECFP3_count_512-COUNT)_MLP-GP-SN...`). It covers:
- how your ECFP fingerprint is added to the tabular inputs;
- the two models, MLP-GP and MLP-GP-SN;
- how they are trained and evaluated, IID and OOD;
- the three attribution methods (grouped SHAP, grouped GP-SHAP, Expected Gradients) and the
  consistency statistics;
- your own GP-SHAP, run unchanged on these models so its numbers compare with your GP models'.

It is the same codebase as the `polykernels_code` snapshot we sent before, with the ECFP
option added. The files are listed below in a suggested reading order. The other files in
the folder are support code that these import.

## Overview

Each row is one or two molecules (SMILES) plus the dataset's numerical inputs, its
`x_cols`: process conditions and material or solvent descriptors.

The models' input is the fingerprint followed by the `x_cols`, in your `filter_dataset`
order:
- **Fingerprint:** a Morgan count fingerprint of radius 3 folded to 512 bits per molecule:
  `ECFP3_count_512` in your filenames, your `<molecule>_ECFP6_count_512bits` columns
  (ECFP6 names it by diameter). dataset1_pce has a donor and an acceptor, so 1,024 bits,
  donor first. The counts are raw, not scaled.
- **`x_cols`:** standardized on each fold's training rows.

The results come from two kinds of run:
- **IID:** 3 seeds (6, 13, 42) × 5-fold cross-validation.
- **OOD:** your protocol. Each of your `structure_cluster` and `continuous_cluster` clusters
  is held out once, and each is matched by 5 random splits of the same size.

The attributions explain each IID fold's model on that fold's own held-out rows.

## The two models

| Code name | Export name | What it is |
|---|---|---|
| `mlp_gp` | MLP-GP | MLP feature extractor (3 × Linear → LayerNorm → SiLU), with a sparse variational GP head per target on its 128-d output |
| `mlp_gpsn` | MLP-GP-SN | Distance-preserving feature extractor (SNGP / DUE style): a fixed random input projection, then residual layers whose weights have spectral norm ≤ 0.9; the same GP head |

Both use the default hyperparameters (`hypOFF`); nothing was tuned for the fingerprint input.

## Reading order

### 1. Data → model inputs
1. [polykernels/regression_data.py](polykernels/regression_data.py):
   - `REGRESSION_PROBLEMS` defines the seven regression problems: targets, `x_cols`, and
     `ecfp_units`, the molecule column(s) that get a fingerprint.
   - `load_ecfp_features` computes the fingerprints with RDKit. It checks every row
     against your stored `<molecule>_ECFP6_count_512bits` column and stops if any differ.
     `ecfp_column_names` names the columns.
   - `feature_groups` defines the attribution *players*: each molecule's fingerprint as one
     player, then each `x_col`.

### 2. Models
2. [models/mlp.py](polykernels/models/mlp.py): `MLP` is MLP-GP's feature extractor.
   `SNResidualMLP` is MLP-GP-SN's; its input projection is frozen after initialization.
3. [models/spectral.py](polykernels/models/spectral.py): the spectral-norm bound.
4. [models/gp.py](polykernels/models/gp.py):
   - `GPOutputLayer` and `MultiTargetGPHead`: one GP per target, RBF kernel, 256 inducing
     points. The inducing points are seeded from the embeddings, and the lengthscale from
     their median pairwise distance.
   - `MLPWithGPHead` joins the extractor and the head.
   - `train_gp_model` trains with the ELBO.

### 3. Training and evaluation
5. [scripts/train_gnn_regression.py](scripts/train_gnn_regression.py): the entry point.
   - `run_regression_cv`: with `--ecfp true`, adds the fingerprint columns in front of the
     `x_cols`. `standardize_features` then leaves the counts raw and standardizes the
     `x_cols` on each fold's training rows.
   - `get_default_hparams` gives the hyperparameters, and `build_model` builds each model.
   - `warmup_lazy_modules` does the GP setup before training. `train_one_fold` and
     `evaluate_fold` train and score one fold.
   - `make_cv_jobs` lays out the IID and OOD jobs.
   - `save_fold_model` writes each fold model for the attribution scripts.
   - `wall_clock` and `describe_device` record the per-fold timings and the device in
     `timings.csv`.
6. [polykernels/splits.py](polykernels/splits.py): k-fold and leave-one-cluster-out splits.
7. [polykernels/uq_metrics.py](polykernels/uq_metrics.py): RMSE, MAE, R², NLL, and the
   calibration metrics.

### 4. Attribution
Each method treats a molecule's fingerprint as one player and each `x_col` as another. All
values are in target units.

8. [scripts/analyze_shap.py](scripts/analyze_shap.py): SHAP with a permutation explainer.
   `explain_grouped` removes a fingerprint player whole, taking all its bits from the same
   background row.
9. [polykernels/gpshap.py](polykernels/gpshap.py), then
   [scripts/analyze_gpshap.py](scripts/analyze_gpshap.py): GP-SHAP, the stochastic Shapley
   values of the GP posterior (Chau et al. 2023), with credible intervals.
   - `minmax_kernel` (weighted Jaccard) on the fingerprint and the RBF kernel on the
     `x_cols` estimate a player's removal (`grouped_conditional_mean_projections`,
     `group_kernels`).
10. [scripts/analyze_expected_gradients.py](scripts/analyze_expected_gradients.py):
    Expected Gradients (Erion et al. 2021). This is Integrated Gradients averaged over every
    training row of the fold as the baseline. It attributes each fingerprint bit.
    - `expected_gradients_row` computes the attributions and checks how much of each path
      leaves the data.
    - `player_tables` splits each fingerprint into the bits the molecule has and the bits
      it lacks.
    - `AtomMapper` maps the credit of the bits it has onto its atoms.
    - `kl_variance_relevance`, for MLP-GP-SN only, gives the variance term of KL-relevance
      (Paananen et al. 2019): which inputs make the model uncertain.

### 5. Your GP-SHAP on our models
11. [polykernels/third_party/collab_gpshap.py](polykernels/third_party/collab_gpshap.py) is
    your `code_python/training/gpSHAP.py`, copied byte for byte at commit `ab6019a`
    ([SOURCE.md](polykernels/third_party/SOURCE.md) records the hash).
12. [scripts/analyze_gpshap_collab.py](scripts/analyze_gpshap_collab.py) runs it on one of
    our fold models the way your `GPytorch_kernel_mix._get_SHAP` does, with its defaults:
    - `select_rows`: 64 reference rows from the training rows, then at most 64 held-out rows,
      drawn with `random_state` = the model's training seed;
    - `collab_players`: your `grouped_feature_players`, so the players are `fp_<molecule>`
      and then each numerical feature;
    - the raw columns go in (your function standardizes them), with the GP's latent posterior
      in target units.
    It writes `gpshap_collab_importance.json` (your `test_feature_importance_GP_SHAP` entry for
    the fold) and our GP-SHAP tables.

### 6. Consistency
13. [scripts/merge_cv_attributions.py](scripts/merge_cv_attributions.py) stacks a seed's
    five fold runs into one run that explains every row once.
14. [scripts/attribution_agreement.py](scripts/attribution_agreement.py) uses the helpers
    in [scripts/attribution_consistency.py](scripts/attribution_consistency.py) to compute:
    - **fold consistency:** Kendall's W of the importance rankings across the 15 CV fold
      models (5 folds × 3 seeds);
    - **method agreement:** W between SHAP, GP-SHAP and Expected Gradients. Expected
      Gradients' bits are summed into the same players first. Your GP-SHAP ("GP-SHAP
      (collab)") is compared with them in separate rows, on the rows both explained.
    - **atom consistency:** W of the Expected Gradients atom maps across the 3 seeds.

## Support files
These are imported by the files above but aren't needed to follow the ECFP models:
- **Graph-model code**, which the training script imports but MLP-GP and MLP-GP-SN don't
  use: `models/gnn.py`, `models/ensemble.py`, `datasets.py`, `chem.py`, and
  `molgraph/`.
- `models/training.py` and `models/losses.py`, the shared optimizer and training
  utilities.
- `utils.py`, which includes `set_seed`: seeding plus deterministic GPU kernels.
- `paths_and_constants.py`, which sets the file locations.
- `vis.py`, `metrics.py`, `io.py`, `stratification.py` and `types.py`.

## Running it
None of this is needed for reading. The data and the cluster job scripts are not included.

- **Environment:** create it from `environment.yml`, then run `pip install -e .` in this
  folder. The results used RDKit 2026.03.4.
- **Data:** the dataset CSVs go in `data/processed/`, under the file names in
  `polykernels/paths_and_constants.py`. They must keep your `*_ECFP6_count_512bits`
  columns, which the fingerprints are checked against.

The commands below are the ones behind the exported results. `P` is a problem name, for
example `dataset3_membrane`, and `M` is `mlp_gp` or `mlp_gpsn`.

- **IID** (seeds 6, 13, 42 and 5 folds are the defaults):
  ```
  python scripts/train_gnn_regression.py --problem P --model_type M --ecfp true \
      --split_types '[iid]' --save_models true --results_dir results/train_ecfp/P_M
  ```
- **OOD**, one run per held-out cluster:
  ```
  python scripts/train_gnn_regression.py --problem P --model_type M --ecfp true \
      --split_types '[loco]' --ood_clusters structure_cluster \
      --only_cluster 'structure_cluster=0' --seeds '[42]' --results_dir results/ood_ecfp/...
  ```
  - Use `continuous_cluster` for the other grouping.
  - `--ood_clusters` needs your cluster columns in `data/processed/collab_clusters/`.
- **Attribution:** each script explains a saved model. Copy one fold model's
  `model.safetensors`, `hparams.yaml` and `standardization.npz` from
  `<results_dir>/models/iid_seed<s>_fold<f>/` to `R/P_M/`. Then:
  ```
  python scripts/analyze_shap.py --problem P --model_type M --results_dir R \
      --max_evals 500 --background_size 100
  python scripts/analyze_gpshap.py --problem P --model_type M --results_dir R \
      --n_reference 128 --max_explain_rows 0 --bayes_coalitions 0
  python scripts/analyze_expected_gradients.py --problem P --model_type M --results_dir R \
      --n_baselines 0 --steps 128
  ```
- **Consistency:** with every fold's run in `results/<method>_cv_ecfp/iid_seed<s>_fold<f>/`:
  ```
  python scripts/merge_cv_attributions.py --method eg --root results/eg_cv_ecfp --seed 6
  python scripts/attribution_agreement.py --suffix _ecfp
  ```
  Merge each method and seed: `shap`, `gpshap` or `eg`, with seed 6, 13 or 42.
- **Your GP-SHAP**, per fold model (no merge step; it explains at most 64 rows per fold):
  ```
  python scripts/analyze_gpshap_collab.py --problem P --model_type M --results_dir R
  ```
  `attribution_agreement.py --suffix _ecfp` then reads `results/gpshap_collab_cv_ecfp/` too.
