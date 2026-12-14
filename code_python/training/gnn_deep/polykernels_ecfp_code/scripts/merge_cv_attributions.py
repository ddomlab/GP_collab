"""Merge the per-fold attribution runs of `hpc/killarney/attribution_cv.sh` into one run per model.

attribution_cv.sh explains each CV fold's saved model on that fold's held-out rows, writing
`<method>_cv/iid_seed<s>_fold<f>/<problem>_<model>/`. The folds partition the dataset, so
stacking them explains every row once, by the model that held it out -- the same model whose
prediction the CV metrics scored.

The merged run, `<method>_cv/merged/seed<s>/<problem>_<model>/`, has the layout of a single run, so
the existing summary scripts read it unchanged: per-row tables and arrays are stacked and
sorted by dataset row, and the global tables are recomputed over all rows. Each fold has
its own weights, so none are copied; `folds.csv` lists each fold's rows and weights digest,
and the `.npz` gains a per-row `fold` array.

Expected Gradients (`eg`, the ECFP tabular models) rebuilds its global tables with
`scripts/analyze_expected_gradients.player_tables`, the function each fold run used.

    python scripts/merge_cv_attributions.py --method shap
    python scripts/merge_cv_attributions.py --method eg --root results/eg_cv_ecfp --seed 13
"""

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from polykernels import regression_data

# Per method: the arrays file, its per-row arrays (stacked), its per-fold index arrays
# (concatenated, with a `<key>_fold` companion) and the per-row tables. A per-row array or
# table that no fold has is skipped (EG's `kl_variance` exists for mlp_gpsn only, its atom
# maps for fingerprint models only); the first table marks a finished fold.
METHODS = {
    "shap": {
        "npz": "shap_values.npz",
        "row_keys": ["values", "base_values", "data", "explain_idx"],
        "fold_keys": ["background_idx"],
        "tables": ["additivity.csv", "shap_local.csv"],
    },
    "gpshap": {
        "npz": "gpshap_values.npz",
        "row_keys": ["mean", "cov_per_query", "sd", "explain_idx"],
        "fold_keys": ["reference_idx"],
        "tables": ["efficiency.csv", "gpshap_local.csv"],
    },
    "ig": {
        "npz": "ig_raw.npz",
        "row_keys": ["feature_sum", "global_ig", "f_input", "f_baseline", "smiles", "row_idx"],
        "fold_keys": [],
        "tables": ["completeness.csv", "node_attribution.csv"],
    },
    "eg": {
        "npz": "eg_values.npz",
        "row_keys": ["values", "f_x", "f_baseline", "data", "explain_idx", "kl_variance"],
        "fold_keys": ["baseline_idx"],
        "tables": ["completeness.csv", "eg_local.csv", "path_diagnostics.csv",
                   "atom_attribution.csv"],
    },
}


def merge_run(method: str, fold_dirs: list[Path], out_dir: Path) -> None:
    spec = METHODS[method]
    zs = [np.load(d / spec["npz"], allow_pickle=True) for d in fold_dirs]
    row_key = "row_idx" if method == "ig" else "explain_idx"
    rows = np.concatenate([z[row_key] for z in zs])
    n_rows = yaml.safe_load((fold_dirs[0] / "hparams.yaml").read_text())["n_rows"]
    if not np.array_equal(np.sort(rows), np.arange(n_rows)):
        raise ValueError(f"{out_dir.name}: the folds do not explain each of the {n_rows} rows "
                         f"exactly once ({len(rows)} rows, {len(np.unique(rows))} distinct).")
    order = np.argsort(rows, kind="stable")
    fold_of_row = np.concatenate([np.full(len(z[row_key]), i) for i, z in enumerate(zs)])
    row_keys = [k for k in spec["row_keys"] if any(k in z.files for z in zs)]
    for k in row_keys:
        if not all(k in z.files for z in zs):
            raise ValueError(f"{out_dir.name}: only some folds have '{k}'.")
    tables = [n for n in spec["tables"] if any((d / n).exists() for d in fold_dirs)]

    merged = {k: np.concatenate([z[k] for z in zs])[order] for k in row_keys}
    merged["fold"] = fold_of_row[order]
    for k in spec["fold_keys"]:
        merged[k] = np.concatenate([z[k] for z in zs])
        merged[f"{k}_fold"] = np.concatenate([np.full(len(z[k]), i) for i, z in enumerate(zs)])
    # Everything else (names, constant columns) describes the dataset, not the fold.
    for k in zs[0].files:
        if k in merged or k in spec["row_keys"] or k in spec["fold_keys"]:
            continue
        if not all(np.array_equal(z[k], zs[0][k]) for z in zs):
            raise ValueError(f"{out_dir.name}: '{k}' differs between folds.")
        merged[k] = zs[0][k]

    out_dir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out_dir / spec["npz"], **merged)
    for name in tables:
        frames = [pd.read_csv(d / name).assign(fold=i) for i, d in enumerate(fold_dirs)]
        pd.concat(frames).sort_values("row", kind="stable").to_csv(out_dir / name, index=False)
    WRITE_GLOBAL[method](merged, out_dir)

    pd.DataFrame([
        {"fold": i, "source": str(d), "n_rows": len(z[row_key]),
         "weights_sha256": hashlib.sha256((d / "model.safetensors").read_bytes()).hexdigest()}
        for i, (d, z) in enumerate(zip(fold_dirs, zs, strict=True))
    ]).to_csv(out_dir / "folds.csv", index=False)


# The global tables, with the formulas of the analysis scripts' own writers.
def _global_shap(m: dict, out_dir: Path) -> None:
    values, x_cols, targets = m["values"], m["feature_names"], m["target_names"]
    mean_abs, mean_signed = np.abs(values).mean(axis=0), values.mean(axis=0)
    rows = []
    for t, t_name in enumerate(targets):
        rank = {col: r + 1 for r, col in enumerate(np.argsort(-mean_abs[:, t]))}
        rows += [{"target": t_name, "x_col": name, "mean_abs_shap": float(mean_abs[c, t]),
                  "mean_signed_shap": float(mean_signed[c, t]), "rank": rank[c]}
                 for c, name in enumerate(x_cols)]
    pd.DataFrame(rows).sort_values(["target", "rank"]).to_csv(
        out_dir / "shap_global_importance.csv", index=False)


def _global_gpshap(m: dict, out_dir: Path) -> None:
    mean, sd = m["mean"], m["sd"]
    rows = [{"target": t_name, "x_col": col,
             "mean_abs_ssv": float(np.abs(mean[:, f, t]).mean()),
             "std_abs_ssv": float(sd[:, f, t].mean()),
             "abs_mean_ssv": float(abs(mean[:, f, t].mean()))}
            for t, t_name in enumerate(m["target_names"])
            for f, col in enumerate(m["feature_names"])]
    imp = pd.DataFrame(rows)
    imp["rank"] = imp.groupby("target").mean_abs_ssv.rank(ascending=False, method="min").astype(int)
    imp.sort_values(["target", "rank"]).to_csv(out_dir / "gpshap_global_importance.csv", index=False)


def _global_ig(m: dict, out_dir: Path) -> None:
    feat_sum, glob_ig, dead = m["feature_sum"], m["global_ig"], set(m["constant_columns"].tolist())
    targets = m["target_names"]
    pd.DataFrame([
        {"target": t_name, "feature": name, "column": c, "is_constant": c in dead,
         "mean_signed_ig": float(feat_sum[:, t, c].mean()),
         "mean_abs_ig": float(np.abs(feat_sum[:, t, c]).mean())}
        for t, t_name in enumerate(targets) for c, name in enumerate(m["feature_names"])
    ]).to_csv(out_dir / "feature_attribution.csv", index=False)
    pd.DataFrame([
        {"target": t_name, "x_col": name,
         "mean_signed_ig": float(glob_ig[:, t, c].mean()),
         "mean_abs_ig": float(np.abs(glob_ig[:, t, c]).mean())}
        for t, t_name in enumerate(targets) for c, name in enumerate(m["x_cols"])
    ]).to_csv(out_dir / "global_attribution.csv", index=False)


def _global_eg(m: dict, out_dir: Path) -> None:
    # Imported here: it pulls in torch and RDKit, which the other methods' merges skip.
    from scripts.analyze_expected_gradients import player_tables

    x_cols = [str(c) for c in m["feature_names"]]
    problem = next(p for p in regression_data.REGRESSION_PROBLEMS
                   if out_dir.name.startswith(f"{p}_"))
    groups = regression_data.feature_groups(regression_data.REGRESSION_PROBLEMS[problem], x_cols)
    _, tables = player_tables(m["values"], m["data"], m["explain_idx"], x_cols,
                              [str(t) for t in m["target_names"]], groups, m.get("kl_variance"))
    # eg_local.csv is per row, so it was stacked from the folds with the other row tables.
    for name, table in tables.items():
        if name != "eg_local.csv":
            table.to_csv(out_dir / name, index=False)


WRITE_GLOBAL = {"shap": _global_shap, "gpshap": _global_gpshap, "ig": _global_ig,
                "eg": _global_eg}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--method", choices=sorted(METHODS), required=True)
    ap.add_argument("--root", type=Path, help="default: results/<method>_cv")
    ap.add_argument("--seed", type=int, default=6)
    args = ap.parse_args()
    root = args.root or Path(f"results/{args.method}_cv")
    done_file = METHODS[args.method]["tables"][0]

    fold_roots = sorted(root.glob(f"iid_seed{args.seed}_fold*"))
    runs = sorted({d.name for f in fold_roots for d in f.iterdir() if d.is_dir()})
    for run in runs:
        fold_dirs = [f / run for f in fold_roots]
        missing = [str(d) for d in fold_dirs if not (d / done_file).exists()]
        if missing:
            print(f"skip {run}: unfinished folds {missing}")
            continue
        merge_run(args.method, fold_dirs, root / "merged" / f"seed{args.seed}" / run)
        print(f"merged {run} from {len(fold_dirs)} folds")


if __name__ == "__main__":
    main()
