"""The collaborator's GP-SHAP, run unchanged on one of our saved GP fold models.

Their benchmark (github.com/ddomlab/GP_collab) explains every GP model with their own GP-SHAP,
`polykernels/third_party/collab_gpshap.py` (copied verbatim; see SOURCE.md). Running it on our
models makes their numbers and ours comparable. `scripts/analyze_gpshap.py` stays our own
analysis: it averages out a removed fingerprint with a MinMax kernel, where theirs puts every
column, fingerprint bits included, into one RBF.

This mirrors their `GPytorch_kernel_mix._get_SHAP` step by step, with their default settings:
* `rng = default_rng(seed)` draws 64 reference rows from the training rows, then at most 64
  query rows from the held-out rows, both sorted;
* the inputs are the model's raw columns (fingerprint counts, then the unscaled numerical
  features), which their function standardizes on the reference rows itself;
* players come from their `grouped_feature_players`: one `fp_<molecule>` player per fingerprint,
  then each numerical column;
* the GP's latent posterior on the reference rows, in target units, goes to their
  `explain_posterior`, one target at a time.
`seed` defaults to the fold model's training seed, standing in for their `random_state`.

Writes to `<results_dir>/<problem>_<model_type>/`:
* `gpshap_collab_importance.json`, their format: per target the global importance
  `mean_absolute_importance` returns (one fold's `test_feature_importance_GP_SHAP` entry), plus
  the reference and explained rows and the efficiency error;
* `gpshap_values.npz`, `gpshap_local.csv`, `gpshap_global_importance.csv`, `efficiency.csv`,
  our format, as `scripts/analyze_gpshap.py` writes them.

Example:
    python scripts/analyze_gpshap_collab.py --problem dataset5_rg --model_type mlp_gpsn \\
        --results_dir results/gpshap_collab_cv_ecfp/iid_seed6_fold0
"""

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Literal

import draccus
import numpy as np
from scripts.analyze_gpshap import embed_rows, gp_posterior, load_gp_model, write_tables
import torch
import yaml

from polykernels import paths_and_constants, regression_data
from polykernels.third_party import collab_gpshap
from polykernels.utils import get_logger, set_seed

_P = paths_and_constants.Paths()
logger = get_logger()


@dataclass
class CollabGPShapConfig:
    """A run of their GP-SHAP; the defaults are theirs (GPytorch_kernel_mix)."""

    problem: str = "dataset5_rg"
    model_type: Literal["mlp_gp", "mlp_gpsn"] = "mlp_gpsn"
    results_dir: Path = _P.results_dir / "gpshap_collab"
    # gpshap_n_reference: training rows the removal is averaged over (0 = all).
    n_reference: int = 64
    # gpshap_max_query: held-out rows explained, drawn at random when there are more (0 = all).
    max_query: int = 64
    # gpshap_n_coalitions: 0 enumerates every coalition exactly.
    n_coalitions: int = 0
    # gpshap_ridge on the conditional-mean-embedding solve.
    ridge: float = 1e-3
    # gpshap_fp_mode: "grouped" makes each fingerprint one player, "bitwise" every bit.
    fp_mode: Literal["grouped", "bitwise"] = "grouped"
    # Their random_state. 0 uses the fold model's training seed (cv_job.seed).
    seed: int = 0


def select_rows(
    fit_idx: np.ndarray, held_out: np.ndarray, n_reference: int, max_query: int, seed: int
) -> tuple[np.ndarray, np.ndarray]:
    """Reference and explained dataset rows, drawn as their `_get_SHAP` draws them."""
    rng = np.random.default_rng(seed)
    n_ref = collab_gpshap.resolve_reference_count(n_reference, len(fit_idx))
    ref_pos = np.sort(rng.choice(len(fit_idx), size=n_ref, replace=False))
    if max_query and len(held_out) > max_query:
        query_pos = np.sort(rng.choice(len(held_out), size=max_query, replace=False))
    else:
        query_pos = np.arange(len(held_out))
    return np.asarray(fit_idx)[ref_pos], np.asarray(held_out)[query_pos]


def collab_players(
    spec: regression_data.DatasetSpec, x_cols: list[str], fp_mode: str
) -> tuple[list[str], list[list[int]]]:
    """Their players for our columns: `fp_<molecule>` per fingerprint, then each scalar."""
    groups = regression_data.feature_groups(spec, x_cols)
    fingerprints = [cols for _, cols in groups if len(cols) > 1]
    scalars = [int(cols[0]) for _, cols in groups if len(cols) == 1]
    indices = {f"fp_{unit}": [int(c) for c in cols]
               for unit, cols in zip(spec.ecfp_units, fingerprints, strict=False)}
    indices["count"] = scalars
    return collab_gpshap.grouped_feature_players(
        x_cols, indices, group_structural=fp_mode == "grouped"
    )


@draccus.wrap()
def main(config: CollabGPShapConfig) -> None:
    run_dir = config.results_dir / f"{config.problem}_{config.model_type}"
    if not (run_dir / _P.model_file).exists():
        raise FileNotFoundError(
            f"No weights at {run_dir / _P.model_file}. Copy a saved CV fold model there; "
            f"hpc/killarney/attribution_cv.sh does this for a sweep run with --save_models."
        )
    record = yaml.safe_load((run_dir / _P.hparams_file).read_text())
    seed = config.seed or int(record["cv_job"]["seed"])
    set_seed(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    stats = np.load(run_dir / "standardization.npz", allow_pickle=True)
    x_cols = [str(c) for c in stats["x_cols"]]
    target_names = [str(t) for t in stats["target_names"]]
    target_mean = np.asarray(stats["target_mean"], dtype=float)
    target_std = np.asarray(stats["target_std"], dtype=float)
    fit_idx, held_out = stats["fit_idx"], stats["held_out_idx"]
    if len(held_out) == 0:
        raise ValueError("This model held no rows out; explain a CV fold model instead.")

    spec = regression_data.REGRESSION_PROBLEMS[config.problem]
    _, x_features, y, _, _ = regression_data.load_regression_data(spec)
    x_raw = regression_data.model_features(spec, x_features, x_cols).astype(np.float64)
    x_std = (x_raw - stats["x_mean"]) / stats["x_std"]
    y_std = (y - target_mean) / target_std

    model = load_gp_model(config, run_dir, record["hparams"], record["output_dim"], x_std,
                          y_std, fit_idx, None, device)
    ref_idx, explain_idx = select_rows(
        fit_idx, held_out, config.n_reference, config.max_query, seed
    )
    players, player_columns = collab_players(spec, x_cols, config.fp_mode)
    logger.info(
        f"Their GP-SHAP (seed {seed}): {len(ref_idx)} reference rows, {len(explain_idx)} "
        f"explained rows, {len(players)} players: {players[:3]}..."
    )

    posterior = gp_posterior(model, embed_rows(config, model, x_std, None, ref_idx, device))
    x_reference = torch.from_numpy(np.ascontiguousarray(x_raw[ref_idx]))
    x_query = torch.from_numpy(np.ascontiguousarray(x_raw[explain_idx]))
    rng = np.random.default_rng(seed)

    means, covs, payoffs, importance, eff_errors = [], [], [], {}, {}
    for t, (m_ref, k_ref) in enumerate(posterior):
        # Their convention: the latent posterior in target units.
        result = collab_gpshap.explain_posterior(
            m_ref.detach().double().cpu() * target_std[t] + target_mean[t],
            k_ref.detach().double().cpu() * target_std[t] ** 2,
            x_reference, x_query, player_columns,
            n_coalitions=config.n_coalitions, ridge=config.ridge, rng=rng,
        )
        means.append(result.values.numpy())
        covs.append(result.covariance.numpy())
        payoffs.append(result.payoffs)
        importance[target_names[t]] = collab_gpshap.mean_absolute_importance(
            result.values, players
        )
        eff_errors[target_names[t]] = result.efficiency_error

    write_tables(
        config, run_dir,
        {"mean": np.stack(means, axis=-1), "cov": np.stack(covs, axis=-1), "payoffs": payoffs},
        players, target_names, explain_idx, ref_idx,
    )
    (run_dir / "gpshap_collab_importance.json").write_text(json.dumps({
        "test_feature_importance_GP_SHAP": importance,
        "efficiency_error": eff_errors,
        "reference_rows": [int(r) for r in ref_idx],
        "explained_rows": [int(r) for r in explain_idx],
        "settings": {"random_state": seed, "gpshap_n_reference": config.n_reference,
                     "gpshap_max_query": config.max_query,
                     "gpshap_n_coalitions": config.n_coalitions,
                     "gpshap_ridge": config.ridge, "gpshap_fp_mode": config.fp_mode},
        "code": "ddomlab/GP_collab code_python/training/gpSHAP.py @ ab6019a",
    }, indent=2), encoding="utf-8")
    logger.info(
        f"Efficiency error max {max(eff_errors.values()):.2e}. Written to {run_dir}."
    )


if __name__ == "__main__":
    main()
