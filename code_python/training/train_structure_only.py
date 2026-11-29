"""Train regressors using molecular structure features only."""

from filter_data import _get_dataset_features
from train_structure_numerical import DATASETS, main_structural_numerical
from utils import parse_arguments


def main() -> None:
    args = parse_arguments()
    model_name = args.regressor_type
    if model_name and "mgk" in model_name.lower():
        raise ValueError(
            "Use train_structure_numerical.py for MGK training."
        )

    dataset, _, all_targets, polymer_units = _get_dataset_features(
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

    representation = args.representation or "ECFP"
    radius = (args.radius or 3) if representation in {"ECFP", "HDF"} else None
    vector = args.vector if representation == "ECFP" else None
    n_bits = args.n_bits if representation == "HDF" else None

    model_options = {}
    if model_name in {"GPytorchMAP", "GpyroHMC"}:
        model_options = {
            "kernel_type": {"fp": args.K_fp or "TanimotoRBF"},
            "kernel_mixing_method": args.Kernel_mixing_method or "product",
            "use_cuda": True,
            "return_gp_shap": args.return_gp_shap,
        }

    for target in targets_to_train:
        main_structural_numerical(
            dataset=dataset,
            regressor_type=model_name,
            representation=representation,
            polymer_unit=polymer_units,
            radius=radius,
            vector=vector,
            n_bits=n_bits,
            target_features=[target],
            feat_transformer=args.feat_transformer,
            target_transformer="Standard",
            numerical_feats=None,
            hyperparameter_optimization=False,
            output_dir_name=args.paper,
            clustering_method=args.clustering_method,
            **model_options,
        )


if __name__ == "__main__":
    main()
