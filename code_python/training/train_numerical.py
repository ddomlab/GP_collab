"""Train regressors using the dataset's numerical features only."""

from pathlib import Path

from filter_data import _get_dataset_features
from train_structure_numerical import main_structural_numerical
from utils import parse_arguments


HERE = Path(__file__).resolve().parent
DATASETS = HERE.parent.parent / "datasets" / "Validation datasets"


def main() -> None:
    args = parse_arguments()
    model_name = args.regressor_type
    if model_name and "mgk" in model_name.lower():
        raise ValueError(
            "MGK requires molecular graph inputs. Use "
            "train_structure_numerical.py for MGK training."
        )

    data, numerical_features, all_targets, _ = _get_dataset_features(
        DATASETS,
        args.paper,
        args.dataset,
    )

    targets_to_train = all_targets
    if args.target_features:
        if args.target_features not in all_targets:
            raise ValueError(
                f"Unknown target {args.target_features!r}. "
                f"Available targets: {all_targets}."
            )
        targets_to_train = [args.target_features]

    model_options = {}
    if model_name in {"GPytorchMAP", "GpyroHMC"}:
        model_options = {
            "kernel_type": {"count": args.K_count or "Matern32"},
            "kernel_mixing_method": args.Kernel_mixing_method or "product",
            "use_cuda": True,
            "return_gp_shap": args.return_gp_shap,
        }

    for target in targets_to_train:
        main_structural_numerical(
            dataset=data,
            regressor_type=model_name,
            representation=None,
            polymer_unit=None,
            target_features=[target],
            feat_transformer="Standard",
            target_transformer="Standard",
            numerical_feats=numerical_features,
            hyperparameter_optimization=False,
            output_dir_name=args.paper,
            clustering_method=args.clustering_method,
            **model_options,
        )


if __name__ == "__main__":
    main()
