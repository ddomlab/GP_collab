"""Expected Gradients for the tabular GP models, plus KL-relevance's variance term for mlp_gpsn.

Expected Gradients (Erion et al., Nature Machine Intelligence 2021) is Integrated Gradients
averaged over baselines drawn from the training rows instead of one fixed baseline:

    phi_j(x) = E_b E_alpha[ (x_j - b_j) * d mu(b + alpha (x - b)) / d x_j ],

with `mu` the GP's predictive mean. Averaged over a fold's training rows, the attributions
add up to `mu(x) - E_b[mu(b)]`. Every path starts at a real row, which matters for the
spectral-normalized model: from an all-zero baseline its GP falls back to the prior mean
and IG then measures little more than the way back to the data (see
`scripts/analyze_attributions.py`). Paths between two real rows can still cross
fractional fingerprints far from every training row, so this script records, for every
path, how much of it lies where the GP sees no inducing point
(`path_diagnostics.csv`): if a large share does, read the result with that in mind.

Written for the `--ecfp` models, whose inputs are fingerprint counts plus scalars. Per
explained row and target the attribution splits exactly into:

* the fingerprint bits **present** in the molecule, which are drawn on its atoms (each
  bit's credit is shared equally over the Morgan environments that set it, and each
  environment's share over its atoms);
* the bits **absent** from it, reported as one total ("credit from missing substructures");
* each scalar.

Both models use the same baseline pool, the fold's training rows, so their values compare
directly. Values are in physical target units, like the SHAP and GP-SHAP tables.

KL-relevance (Paananen et al., AISTATS 2019) measures how fast the whole predictive
distribution moves with an input. As the step goes to zero, sqrt(2 KL)/step tends to
sqrt((d mu)^2 / sigma^2 + 2 (d sigma)^2 / sigma^2); the second term, `sqrt(2)|d log
sigma / d x_j|`, is which inputs make the model *uncertain*. It uses the latent sigma (no
observation noise, which would drown it) and is computed for `mlp_gpsn` only: the plain
`mlp_gp` has no distance preservation, so its variance away from the data is not a
reliable signal. It is a derivative, per unit of input, so a fingerprint count and a
standardized scalar are not on the same scale: rank bits among bits and scalars among
scalars, and compare the groups with Expected Gradients or GP-SHAP instead.

Explains a saved fold model in `<results_dir>/<problem>_<model_type>/` (copied there by
`hpc/killarney/attribution_cv.sh`), on that fold's held-out rows.

Example:
    python scripts/analyze_expected_gradients.py --problem dataset3_membrane \
        --model_type mlp_gpsn --results_dir results/eg_cv_ecfp/iid_seed6_fold0
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import draccus
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from scripts.analyze_shap import load_model
import torch
import yaml

from polykernels import paths_and_constants, regression_data
from polykernels.models.gp import cholesky_jitter
from polykernels.utils import get_logger, set_seed
from polykernels.vis import (
    draw_molecule_with_scores,
    plot_attribution_heatmap,
    save_figure,
    set_visualization_style,
)

_P = paths_and_constants.Paths()
logger = get_logger()


@dataclass
class EGConfig:
    """Configuration for an Expected Gradients run on one saved tabular GP model."""

    problem: str = "dataset3_membrane"
    model_type: Literal["mlp_gp", "mlp_gpsn"] = "mlp_gpsn"
    results_dir: Path = _P.results_dir / "eg"
    # Baselines per explained row, drawn from the fold's training rows; 0 takes them all,
    # which makes the reference E_b[mu(b)] the training rows' mean prediction exactly.
    n_baselines: int = 0
    # Midpoint-rule steps along each path. completeness.csv reports how far the sum of
    # the attributions lands from mu(x) - E_b[mu(b)]; raise this if that gap is large. At
    # 32 the worst mlp_gp rows missed by up to 8.5 percent of a prediction SD, at 128 by 1.3 percent.
    steps: int = 128
    # 0 explains every held-out row; anything else truncates (smoke tests).
    max_explain_rows: int = 0
    # Path points per forward/backward pass.
    batch_points: int = 32768
    # A path point counts as "far from the data" when its best kernel value against the
    # GP's inducing points (as a fraction of the outputscale) is below this.
    far_kernel: float = 0.01
    n_exemplars: int = 2
    seed: int = 6


def gp_targets(model) -> list:
    return list(model.gp_head.gps)


def latent_mean_var(model, x: torch.Tensor, need_var: bool):
    """Per-target latent mean (and variance) at inputs `x`: lists of `[n]` tensors.

    The variational strategy memoizes across calls, and a backward pass frees that cached
    graph, so it is cleared before every forward (as `polykernels.attribution` does).
    """
    emb = model.mlp.embed(x)
    means, variances = [], []
    with cholesky_jitter():
        for gp in gp_targets(model):
            gp.variational_strategy._clear_cache()
            latent = gp(emb)
            means.append(latent.mean)
            if need_var:
                variances.append(latent.variance)
    return emb, means, variances


def kernel_proximity(model, emb: torch.Tensor) -> torch.Tensor:
    """Best RBF kernel value against each GP's inducing points, `[n, n_targets]`.

    gpytorch's RBF is exp(-|e - z|^2 / (2 l^2)); its outputscale is left out, so 1 means
    an inducing point sits exactly here and 0 means the GP's data term has vanished.
    """
    out = []
    for gp in gp_targets(model):
        z = gp.variational_strategy.inducing_points
        ell = gp.covar_module.base_kernel.lengthscale.reshape(-1)[0]
        d2 = torch.cdist(emb, z).min(dim=1).values ** 2
        out.append(torch.exp(-d2 / (2 * ell**2)))
    return torch.stack(out, dim=-1)


def expected_gradients_row(
    model, x: torch.Tensor, baselines: torch.Tensor, steps: int, batch_points: int,
    far_kernel: float,
) -> dict:
    """Expected Gradients for one input against a pool of baselines, standardized units.

    Returns the attributions `[d, T]`, the prediction at x `[T]`, and per baseline path the share of points far from the data and the
    lowest kernel proximity met `[n_baselines, T]`.
    """
    n_b, d = baselines.shape
    alphas = (torch.arange(steps, device=x.device, dtype=x.dtype) + 0.5) / steps
    diff = x[None, :] - baselines                                  # [n_b, d]
    n_targets = len(gp_targets(model))
    grad_sum = torch.zeros(n_b, d, n_targets, device=x.device)
    far = torch.zeros(n_b, n_targets, device=x.device)
    lowest = torch.ones(n_b, n_targets, device=x.device)

    # Path points ordered baseline-major: point p belongs to baseline p // steps.
    n_points = n_b * steps
    for start in range(0, n_points, batch_points):
        idx = torch.arange(start, min(start + batch_points, n_points), device=x.device)
        b_idx, a_idx = idx // steps, idx % steps
        pts = (baselines[b_idx] + alphas[a_idx, None] * diff[b_idx]).requires_grad_(True)
        emb, means, _ = latent_mean_var(model, pts, need_var=False)
        for t in range(n_targets):
            (g,) = torch.autograd.grad(means[t].sum(), pts, retain_graph=t < n_targets - 1)
            grad_sum[:, :, t].index_add_(0, b_idx, g.detach())
        with torch.no_grad():
            prox = kernel_proximity(model, emb.detach())           # [n_pts, T]
            far.index_add_(0, b_idx, (prox < far_kernel).float())
            lowest.scatter_reduce_(
                0, b_idx[:, None].expand(-1, n_targets), prox, reduce="amin"
            )

    phi = (diff[:, :, None] * grad_sum / steps).mean(dim=0)       # [d, T]
    with torch.no_grad():
        _, f_x, _ = latent_mean_var(model, x[None], need_var=False)
    return {
        "phi": phi.cpu().numpy(),
        "f_x": torch.stack(f_x, dim=-1)[0].cpu().numpy(),
        "far_share": (far / steps).cpu().numpy(),
        "lowest_proximity": lowest.cpu().numpy(),
    }


def mean_prediction(model, x: torch.Tensor, batch_points: int) -> np.ndarray:
    """Latent mean averaged over the rows of `x`, `[T]` (standardized units)."""
    out = []
    with torch.no_grad():
        for start in range(0, len(x), batch_points):
            _, means, _ = latent_mean_var(model, x[start : start + batch_points], False)
            out.append(torch.stack(means, dim=-1))
    return torch.cat(out).mean(dim=0).cpu().numpy()


def kl_variance_relevance(model, x: torch.Tensor) -> np.ndarray:
    """`sqrt(2) |d log sigma_t / d x_j|` at each row, `[n, d, T]`, latent sigma."""
    x = x.clone().requires_grad_(True)
    _, _, variances = latent_mean_var(model, x, need_var=True)
    out = []
    for t, var in enumerate(variances):
        (g,) = torch.autograd.grad(
            0.5 * torch.log(var).sum(), x, retain_graph=t < len(variances) - 1
        )
        out.append(np.sqrt(2.0) * g.abs().detach().cpu().numpy())
    return np.stack(out, axis=-1)


class AtomMapper:
    """Spreads fingerprint-bit credit over a molecule's atoms, through RDKit's bit info.

    A count bit of value c was set by c Morgan environments (center atom, radius); each
    environment gets 1/c of the bit's credit and spreads it evenly over its atoms (the
    center and every atom within `radius` bonds). The atom scores then add up to the total
    credit of the bits present.
    """

    def __init__(self) -> None:
        self.generator = rdFingerprintGenerator.GetMorganGenerator(
            radius=regression_data.ECFP_RADIUS, fpSize=regression_data.ECFP_BITS
        )
        self._cache: dict[str, tuple[Chem.Mol, dict[int, list[list[int]]]]] = {}

    def environments(self, smiles: str):
        if smiles not in self._cache:
            mol = Chem.MolFromSmiles(smiles)
            info = rdFingerprintGenerator.AdditionalOutput()
            info.AllocateBitInfoMap()
            counts = self.generator.GetCountFingerprintAsNumPy(mol, additionalOutput=info)
            envs = {}
            for bit, entries in info.GetBitInfoMap().items():
                if len(entries) != counts[bit]:
                    raise ValueError(f"{smiles}: bit {bit} count {counts[bit]} vs "
                                     f"{len(entries)} environments.")
                envs[bit] = [self._env_atoms(mol, atom, radius) for atom, radius in entries]
            self._cache[smiles] = (mol, envs)
        return self._cache[smiles]

    @staticmethod
    def _env_atoms(mol: Chem.Mol, atom: int, radius: int) -> list[int]:
        if radius == 0:
            return [atom]
        atoms = {atom}
        for bond_idx in Chem.FindAtomEnvironmentOfRadiusN(mol, radius, atom):
            bond = mol.GetBondWithIdx(bond_idx)
            atoms.update((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        return sorted(atoms)

    def atom_scores(self, smiles: str, bit_credit: np.ndarray) -> np.ndarray:
        mol, envs = self.environments(smiles)
        scores = np.zeros(mol.GetNumAtoms())
        for bit, atom_sets in envs.items():
            share = bit_credit[bit] / len(atom_sets)
            for atoms in atom_sets:
                scores[atoms] += share / len(atoms)
        return scores


def _slug(text: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in text).strip("_")[:40]


def player_tables(
    phi: np.ndarray,
    data: np.ndarray,
    explain_idx: np.ndarray,
    x_cols: list[str],
    target_names: list[str],
    groups: list[tuple[str, np.ndarray]],
    kl_var: np.ndarray | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, pd.DataFrame]]:
    """The players' values and the tables built from them, for the rows `explain_idx`.

    `phi` `[rows, inputs, targets]`, `data` (the model inputs: raw counts for the
    fingerprint, standardized scalars) and `kl_var` cover the same rows; `groups` is
    `regression_data.feature_groups`. Returns `{player: [rows, targets]}`, the fingerprint
    split into bits present and bits absent, then each scalar, and the tables by file name.
    `scripts/merge_cv_attributions.py` calls this on the stacked folds, so the merged
    global tables use exactly these formulas.
    """
    fp_groups = [(name, cols) for name, cols in groups if len(cols) > 1]
    scalar_groups = [(name, cols) for name, cols in groups if len(cols) == 1]

    # Players: fingerprint present / absent per molecule, then each scalar.
    local, player_values = [], {}
    for name, cols in fp_groups:
        present = data[:, cols] > 0
        player_values[f"{name} (bits present)"] = (phi[:, cols, :] * present[:, :, None]).sum(1)
        player_values[f"{name} (bits absent)"] = (phi[:, cols, :] * ~present[:, :, None]).sum(1)
    for name, cols in scalar_groups:
        player_values[name] = phi[:, cols[0], :]
    players = list(player_values)
    for i, r in enumerate(explain_idx):
        for t, t_name in enumerate(target_names):
            for p in players:
                local.append({"row": int(r), "target": t_name, "player": p,
                              "value": float(player_values[p][i, t])})
    tables = {"eg_local.csv": pd.DataFrame(local)}

    glob = []
    for t, t_name in enumerate(target_names):
        mean_abs = {p: float(np.abs(player_values[p][:, t]).mean()) for p in players}
        order = sorted(players, key=lambda p: -mean_abs[p])
        for p in players:
            glob.append({"target": t_name, "player": p, "mean_abs_eg": mean_abs[p],
                         "mean_signed_eg": float(player_values[p][:, t].mean()),
                         "rank": order.index(p) + 1})
        # The whole fingerprint, present and absent bits together, as one player: the
        # quantity grouped SHAP and grouped GP-SHAP report.
        for name, cols in fp_groups:
            total = phi[:, cols, t].sum(axis=1)
            glob.append({"target": t_name, "player": f"{name} (all bits)",
                         "mean_abs_eg": float(np.abs(total).mean()),
                         "mean_signed_eg": float(total.mean()), "rank": 0})
    tables["eg_global_importance.csv"] = pd.DataFrame(glob)

    bits = []
    for name, cols in fp_groups:
        for t, t_name in enumerate(target_names):
            vals = phi[:, cols, t]
            for j, col in enumerate(cols):
                bits.append({"target": t_name, "group": name, "bit": x_cols[col],
                             "mean_signed_eg": float(vals[:, j].mean()),
                             "mean_abs_eg": float(np.abs(vals[:, j]).mean()),
                             "rows_present": int((data[:, col] > 0).sum())})
    if bits:
        tables["eg_bits.csv"] = pd.DataFrame(bits)

    if kl_var is not None:
        kl_rows = []
        for t, t_name in enumerate(target_names):
            for name, cols in groups:
                # Group size: the L2 norm of the per-input relevances in the group.
                norm = np.sqrt((kl_var[:, cols, t] ** 2).sum(axis=1))
                kl_rows.append({
                    "target": t_name, "player": name,
                    "units": "per count" if len(cols) > 1 else "per standard deviation",
                    "mean_kl_variance": float(norm.mean()),
                    "median_kl_variance": float(np.median(norm)),
                })
        tables["kl_variance_relevance.csv"] = pd.DataFrame(kl_rows)
    return player_values, tables


@draccus.wrap()
def main(config: EGConfig) -> None:
    set_seed(config.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    run_dir = config.results_dir / f"{config.problem}_{config.model_type}"
    if not (run_dir / _P.model_file).exists():
        raise FileNotFoundError(
            f"No weights at {run_dir / _P.model_file}. Copy a saved CV fold model there; "
            f"hpc/killarney/attribution_cv.sh does this for a sweep run with --save_models."
        )
    with open(run_dir / _P.hparams_file) as f_in:
        record = yaml.safe_load(f_in)
    hparams, output_dim = record["hparams"], record["output_dim"]
    stats = np.load(run_dir / "standardization.npz", allow_pickle=True)
    x_cols = [str(c) for c in stats["x_cols"]]
    target_names = [str(t) for t in stats["target_names"]]
    target_std = np.asarray(stats["target_std"], dtype=float)
    target_mean = np.asarray(stats["target_mean"], dtype=float)
    fit_idx, held_out = stats["fit_idx"], stats["held_out_idx"]
    if len(held_out) == 0:
        raise ValueError("This model held no rows out; explain a CV fold model instead.")

    spec = regression_data.REGRESSION_PROBLEMS[config.problem]
    _, x_features, y, _, _ = regression_data.load_regression_data(spec)
    x_features = regression_data.model_features(spec, x_features, x_cols)
    x_std = ((x_features - stats["x_mean"]) / stats["x_std"]).astype(np.float32)
    y_std = (y - target_mean) / target_std
    groups = regression_data.feature_groups(spec, x_cols)
    fp_groups = [(name, cols) for name, cols in groups if len(cols) > 1]
    smiles_by_unit = regression_data.unit_smiles(spec) if fp_groups else {}

    model = load_model(
        config.model_type, run_dir, hparams, output_dim, None, x_std, y_std, fit_idx, device
    )
    for p in model.parameters():
        p.requires_grad_(False)

    explain_idx = held_out[: config.max_explain_rows] if config.max_explain_rows else held_out
    rng = np.random.default_rng(config.seed)
    baseline_idx = (
        np.sort(rng.choice(fit_idx, size=config.n_baselines, replace=False))
        if 0 < config.n_baselines < len(fit_idx) else np.asarray(fit_idx)
    )
    baselines = torch.from_numpy(x_std[baseline_idx]).to(device)
    logger.info(
        f"Expected Gradients: {len(explain_idx)} rows x {len(baseline_idx)} baselines x "
        f"{config.steps} steps, {x_std.shape[1]} inputs, {output_dim} target(s)."
    )

    f_base_std = mean_prediction(model, baselines, config.batch_points)
    phi, f_x, diag = [], [], []
    for n, row in enumerate(explain_idx, start=1):
        out = expected_gradients_row(
            model, torch.from_numpy(x_std[row]).to(device), baselines, config.steps,
            config.batch_points, config.far_kernel,
        )
        phi.append(out["phi"])
        f_x.append(out["f_x"])
        for t, t_name in enumerate(target_names):
            diag.append({
                "row": int(row), "target": t_name,
                "far_share_mean": float(out["far_share"][:, t].mean()),
                "paths_mostly_far": float((out["far_share"][:, t] > 0.5).mean()),
                "lowest_proximity_median": float(np.median(out["lowest_proximity"][:, t])),
            })
        if n % 25 == 0 or n == len(explain_idx):
            logger.info(f"  {n}/{len(explain_idx)} rows explained")

    # Physical units: the target scaling is affine, so the attributions scale by its std.
    phi = np.stack(phi) * target_std                     # [n, d, T]
    f_x = np.stack(f_x) * target_std + target_mean       # [n, T]
    f_base = np.broadcast_to(f_base_std * target_std + target_mean, f_x.shape)

    kl_var = None
    if config.model_type == "mlp_gpsn":
        kl_var = kl_variance_relevance(model, torch.from_numpy(x_std[explain_idx]).to(device))

    run_dir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        run_dir / "eg_values.npz",
        values=phi, f_x=f_x, f_baseline=f_base, explain_idx=explain_idx,
        baseline_idx=baseline_idx, data=x_std[explain_idx],
        feature_names=np.array(x_cols, dtype=object),
        target_names=np.array(target_names, dtype=object),
        **({"kl_variance": kl_var} if kl_var is not None else {}),
    )

    # Completeness: the attributions must add up to mu(x) - E_b[mu(b)], up to the
    # midpoint rule's error.
    comp = pd.DataFrame([
        {"row": int(r), "target": t_name, "f_x": f_x[i, t], "f_baseline": f_base[i, t],
         "sum_eg": phi[i, :, t].sum(),
         "abs_error": abs(phi[i, :, t].sum() - (f_x[i, t] - f_base[i, t])),
         "rel_error": abs(phi[i, :, t].sum() - (f_x[i, t] - f_base[i, t]))
         / max(abs(f_x[i, t] - f_base[i, t]), 1e-12)}
        for i, r in enumerate(explain_idx) for t, t_name in enumerate(target_names)
    ])
    comp.to_csv(run_dir / "completeness.csv", index=False)
    logger.info(
        f"Completeness: median relative error {comp.rel_error.median():.2e}, "
        f"90th percentile {comp.rel_error.quantile(0.9):.2e}."
    )
    diag_df = pd.DataFrame(diag)
    diag_df.to_csv(run_dir / "path_diagnostics.csv", index=False)
    logger.info(
        f"Paths: mean share of points far from the data {diag_df.far_share_mean.mean():.3f}; "
        f"share of paths mostly far {diag_df.paths_mostly_far.mean():.3f}."
    )

    data = x_std[explain_idx]
    player_values, tables = player_tables(
        phi, data, explain_idx, x_cols, target_names, groups, kl_var
    )
    players = list(player_values)
    for name, table in tables.items():
        table.to_csv(run_dir / name, index=False)

    # Atom maps: the credit of the bits present, spread over each molecule's atoms.
    mapper = AtomMapper()
    atoms = []
    for (name, cols), unit in zip(fp_groups, spec.ecfp_units, strict=False):
        for i, r in enumerate(explain_idx):
            smi = smiles_by_unit[unit][r]
            for t, t_name in enumerate(target_names):
                credit = np.where(data[i, cols] > 0, phi[i, cols, t], 0.0)
                scores = mapper.atom_scores(smi, credit)
                mol, _ = mapper.environments(smi)
                atoms.extend(
                    {"row": int(r), "target": t_name, "molecule": unit, "smiles": smi,
                     "atom": a, "symbol": mol.GetAtomWithIdx(a).GetSymbol(),
                     "score": float(s)}
                    for a, s in enumerate(scores)
                )
    if atoms:
        pd.DataFrame(atoms).to_csv(run_dir / "atom_attribution.csv", index=False)

    _write_figures(config, run_dir, player_values, players, target_names, explain_idx,
                   y[explain_idx], f_x, fp_groups, spec, smiles_by_unit, data, phi, mapper)
    logger.info(f"Expected Gradients written to {run_dir}")


def _write_figures(config, run_dir, player_values, players, target_names, explain_idx,
                   y_true, y_pred, fp_groups, spec, smiles_by_unit, data, phi,
                   mapper) -> None:
    set_visualization_style()
    fig_dir = run_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    tag = f"{config.problem} / {config.model_type}"
    matrix = np.array([[np.abs(player_values[p][:, t]).mean() for p in players]
                       for t in range(len(target_names))])
    save_figure(
        plot_attribution_heatmap(
            matrix, target_names, players, title=f"Mean |Expected Gradients| -- {tag}",
            diverging=False, cbar_label="Mean |EG| (target units)",
        ),
        fig_dir / "eg_global_importance.png",
    )
    for t, t_name in enumerate(target_names):
        err = np.abs(y_pred[:, t] - y_true[:, t])
        picks = {"best": int(np.argmin(err)), "worst": int(np.argmax(err))}
        for label, i in list(picks.items())[: config.n_exemplars]:
            for (name, cols), unit in zip(fp_groups, spec.ecfp_units, strict=False):
                smi = smiles_by_unit[unit][explain_idx[i]]
                credit = np.where(data[i, cols] > 0, phi[i, cols, t], 0.0)
                scores = mapper.atom_scores(smi, credit)
                fig, svg = draw_molecule_with_scores(
                    smi, scores, cmap_name="coolwarm_r", signed=True,
                    title=(f"Expected Gradients, bits present -- {tag}\n{t_name} | "
                           f"{name} | pred {y_pred[i, t]:.3g} vs true {y_true[i, t]:.3g}"),
                )
                save_figure(fig, fig_dir / f"mol_{_slug(t_name)}_{label}_{_slug(unit)}.png",
                            vector_overlay=svg)


if __name__ == "__main__":
    main()
