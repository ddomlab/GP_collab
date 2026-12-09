"""Analyze model performance across datasets of different sizes."""

import os
import re
from hashlib import sha1
from pathlib import Path
from typing import Any, Mapping, Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch

from visualization_setting import (
    annotate_clipped_bar_means,
    apply_vertical_bar_gradients,
    ensure_long_path,
    hatch_best_bars,
    load_analysis_results,
    model_config_label as _model_config_label,
    model_config_sort_key as _model_config_sort_key,
    model_type_color as _model_type_color,
    nll_outlier_upper_limit,
)
from visualize_gp import (
    FEATURE_STABILITY_MODEL_METRICS,
    HYBRIDIZATION_METHOD_COLORS,
    INDIVIDUAL_MODEL_COLORS,
    MODEL_COMPARISON_KERNEL_TRIPLES,
    _add_datapoint_counts,
    _display_model_name,
    _expand_master_scores_for_profile,
    _filter_kernel_triples,
    _metric_higher_is_better,
    _mixing_method_label,
    _model_order_sort_key,
    _prepare_model_feature_importance_stability_data,
    _selection_values,
    load_overall_model_results,
    mixing_methods as DEFAULT_MIXING_METHODS,
)


HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent.parent / "results"
MASTER_DATA = RESULTS / "master_performance_data"



def _hybridization_scores(
    df: pd.DataFrame,
    metric: str,
    model: Any,
    fp_kernels: Any,
    count_kernels: Any,
    mixing_methods: Any,
    kernel_triples: Any,
) -> pd.DataFrame:
    df = _filter_kernel_triples(df, kernel_triples, keep_missing=False)
    plot_df = _expand_master_scores_for_profile(
        df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
    )
    if not plot_df.empty:
        plot_df = plot_df.dropna(subset=["mixing method"]).copy()
    if plot_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} with "
            f"fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
            f"mixing_methods={mixing_methods}, and kernel_triples={kernel_triples}."
        )

    plot_df = _add_datapoint_counts(plot_df)
    plot_df["hybridization method"] = plot_df["mixing method"].map(
        lambda method: _mixing_method_label(method)
        .replace("ΣF", "F")
        .replace("ΠF", "F")
    )
    return plot_df


def _summarize_hybridization_by_target(
    plot_df: pd.DataFrame, metric: str, hue_col: str
) -> pd.DataFrame:
    # Give every selected kernel configuration equal weight, regardless of
    # the number of repeat/fold scores stored for it.
    configuration_group_cols = [
        "dataset",
        "target",
        "n datapoints",
        hue_col,
        "hybridization method",
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
    ]
    configuration_group_cols = list(dict.fromkeys(configuration_group_cols))
    configuration_df = (
        plot_df.groupby(
            configuration_group_cols,
            dropna=False,
            as_index=False,
        )[metric]
        .mean()
        .copy()
    )

    summary_group_cols = list(dict.fromkeys([
        "dataset",
        "target",
        "n datapoints",
        hue_col,
        "hybridization method",
        "model",
        "mixing method",
    ]))
    summary_df = (
        configuration_df.groupby(summary_group_cols, dropna=False)[metric]
        .agg(["mean", "std", "count"])
        .reset_index()
        .rename(columns={
            "mean": f"{metric}_mean",
            "std": f"{metric}_std",
            "count": f"{metric}_count",
        })
    )
    summary_df[f"{metric}_std"] = summary_df[f"{metric}_std"].fillna(0.0)
    return summary_df


def plot_hybridization_performance_vs_data_number(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    dataset_as_experiment_points: bool = True,
    show_all_targets: bool = True,
    figsize: tuple = (10, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Number of datapoints",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 0,
    y_lim: Optional[tuple] = None,
    log_y: bool = False,
    show_values: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
) -> pd.DataFrame:
    """Plot grouped bars of hybridization performance versus dataset size.

    Each color represents a hybridization method. When ``show_all_targets`` is
    True, every dataset-target is a separate x-axis group. Repeat/fold scores
    are first averaged for each selected fingerprint/count kernel
    configuration; bars and error bars then show the mean and standard
    deviation across those configurations.

    Set ``show_all_targets=False`` for the previous behavior: targets with the
    same datapoint count are combined, and error bars show the standard
    deviation across their dataset-target means.

    ``y_lim`` sets the score-axis limits in either orientation. Bars or error
    bars extending past the upper limit are marked with their mean.
    """
    is_scalar_metric = (
        metric in df.columns
        and f"{metric}_seed_fold_scores" not in df.columns
    )
    plot_df = _hybridization_scores(
        df, metric, model, fp_kernels, count_kernels, mixing_methods, kernel_triples
    )
    selected_models = _selection_values(model)
    include_model = selected_models is None or len(selected_models) > 1
    hue_col = (
        "model hybridization method"
        if include_model
        else "hybridization method"
    )
    if include_model:
        plot_df[hue_col] = (
            plot_df["model"].map(_display_model_name)
            + "\n"
            + plot_df["hybridization method"].astype(str)
        )

    if show_all_targets:
        summary_df = _summarize_hybridization_by_target(plot_df, metric, hue_col)
        x_col = "dataset target"
        summary_df[x_col] = (
            summary_df["dataset"].astype(str)
            + "\n"
            + summary_df["target"].astype(str)
        )
    elif dataset_as_experiment_points:
        dataset_group_cols = [
            "dataset",
            "target",
            "n datapoints",
            hue_col,
            "hybridization method",
            "model",
            "mixing method",
        ]
        dataset_group_cols = list(dict.fromkeys(dataset_group_cols))
        plot_df = (
            plot_df.groupby(
                dataset_group_cols,
                dropna=False,
                as_index=False,
            )[metric]
            .mean()
            .copy()
        )

    if not show_all_targets:
        summary_group_cols = list(dict.fromkeys([
            "n datapoints",
            hue_col,
            "hybridization method",
            "model",
            "mixing method",
        ]))
        summary_df = (
            plot_df.groupby(summary_group_cols, dropna=False)[metric]
            .agg(["mean", "std", "count"])
            .reset_index()
            .rename(columns={
                "mean": f"{metric}_mean",
                "std": f"{metric}_std",
                "count": f"{metric}_count",
            })
        )
        x_col = "n datapoints"
        summary_df[f"{metric}_std"] = summary_df[f"{metric}_std"].fillna(0.0)

    selected_mixes = _selection_values(mixing_methods) or DEFAULT_MIXING_METHODS
    selected_models = selected_models or plot_df["model"].drop_duplicates().tolist()
    method_order = {
        str(method).lower(): index
        for index, method in enumerate(selected_mixes)
    }
    model_order = {
        str(model_name).lower(): index
        for index, model_name in enumerate(selected_models)
    }
    config_order = summary_df[
        [hue_col, "model", "mixing method"]
    ].drop_duplicates(subset=[hue_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: (
            *_model_order_sort_key(row["model"], model_order),
            method_order.get(
                str(row["mixing method"]).lower(),
                len(method_order),
            ),
            str(row["mixing method"]),
        ),
        axis=1,
    )
    config_order = config_order.sort_values("sort_key", kind="mergesort")
    hue_order = config_order[hue_col].tolist()
    if show_all_targets:
        target_order_df = (
            summary_df[[x_col, "dataset", "target", "n datapoints"]]
            .drop_duplicates(subset=[x_col])
            .sort_values(
                ["n datapoints", "dataset", "target"],
                kind="mergesort",
            )
        )
        x_order = target_order_df[x_col].tolist()
        x_tick_labels = []
        for _, row in target_order_df.iterrows():
            n_datapoints = row["n datapoints"]
            n_label = (
                f"{int(n_datapoints)}"
                if float(n_datapoints).is_integer()
                else f"{n_datapoints:g}"
            )
            target_label = str(row["target"]).removeprefix("target_")
            x_tick_labels.append(f"{target_label}\n(n={n_label})")
    else:
        x_order = sorted(summary_df["n datapoints"].dropna().unique())
        x_tick_labels = [
            f"{int(value)}" if float(value).is_integer() else f"{value:g}"
            for value in x_order
        ]

    order_lookup = {label: index for index, label in enumerate(hue_order)}
    summary_df["_plot_order"] = summary_df[hue_col].map(order_lookup)
    summary_df = (
        summary_df.sort_values(
            ["n datapoints", "dataset", "target", "_plot_order"]
            if show_all_targets
            else ["n datapoints", "_plot_order"],
            kind="stable",
        )
        .drop(columns="_plot_order")
        .copy()
    )

    fallback_colors = sns.color_palette("Set2", n_colors=max(len(hue_order), 1))
    palette = {
        row[hue_col]: HYBRIDIZATION_METHOD_COLORS.get(
            str(row["mixing method"]),
            fallback_colors[index % len(fallback_colors)],
        )
        for index, (_, row) in enumerate(config_order.iterrows())
    }

    plot_figsize = figsize
    if show_all_targets:
        plot_figsize = (
            figsize[0],
            max(figsize[1], 0.8 * len(x_order) + 2),
        )

    fig, ax = plt.subplots(figsize=plot_figsize)
    if show_all_targets:
        sns.barplot(
            data=summary_df,
            x=f"{metric}_mean",
            y=x_col,
            hue=hue_col,
            order=x_order,
            hue_order=hue_order,
            palette=palette,
            width=0.72,
            errorbar=None,
            orient="h",
            ax=ax,
        )
    else:
        sns.barplot(
            data=summary_df,
            x=x_col,
            y=f"{metric}_mean",
            hue=hue_col,
            order=x_order,
            hue_order=hue_order,
            palette=palette,
            width=0.9,
            errorbar=None,
            ax=ax,
        )

    summary_lookup = summary_df.set_index([x_col, hue_col])[
        [f"{metric}_mean", f"{metric}_std"]
    ]
    upper_limit = y_lim[1] if y_lim is not None else None
    max_label_value = None
    for hue_index, container in enumerate(ax.containers[:len(hue_order)]):
        hue_value = hue_order[hue_index]
        for bar in container.patches:
            group_position = (
                bar.get_y() + bar.get_height() / 2
                if show_all_targets
                else bar.get_x() + bar.get_width() / 2
            )
            # Seaborn can omit bars for missing groups. Use the categorical
            # position to match each bar to its summary row.
            x_value = x_order[round(group_position)]
            if (x_value, hue_value) not in summary_lookup.index:
                continue

            values = summary_lookup.loc[(x_value, hue_value)]
            mean_value = float(values[f"{metric}_mean"])
            std_value = float(values[f"{metric}_std"])
            if np.isnan(mean_value):
                continue

            if show_all_targets:
                if std_value > 0:
                    ax.errorbar(
                        mean_value,
                        group_position,
                        xerr=std_value,
                        fmt="none",
                        ecolor="black",
                        elinewidth=1.1,
                        capsize=3,
                        capthick=1.1,
                        zorder=4,
                    )
            else:
                if std_value > 0:
                    ax.errorbar(
                        group_position,
                        mean_value,
                        yerr=std_value,
                        fmt="none",
                        ecolor="black",
                        elinewidth=1.1,
                        capsize=3,
                        capthick=1.1,
                        zorder=4,
                    )
            upper_extent = mean_value + max(0, std_value)
            if upper_limit is not None and upper_extent > upper_limit:
                ax.annotate(
                    f"{mean_value:.3g} →" if show_all_targets else f"↑ {mean_value:.3g}",
                    xy=(
                        (upper_limit, group_position)
                        if show_all_targets
                        else (group_position, upper_limit)
                    ),
                    xytext=(-3, 0) if show_all_targets else (0, -3),
                    textcoords="offset points",
                    ha="right" if show_all_targets else "center",
                    va="center" if show_all_targets else "top",
                    fontsize=max(fontsize - 6, 6),
                    fontweight="bold",
                    clip_on=True,
                )
                continue

            # Keep negative-score labels visible on the positive side of zero.
            label_value = 0.01 if mean_value < 0 else upper_extent + 0.01
            if upper_limit is None:
                max_label_value = (
                    label_value
                    if max_label_value is None
                    else max(max_label_value, label_value)
                )
            if show_values and (upper_limit is None or label_value <= upper_limit):
                label_position = (
                    (label_value, group_position)
                    if show_all_targets
                    else (group_position, label_value)
                )
                ax.text(
                    *label_position,
                    f"{mean_value:.2f}",
                    ha="left" if show_all_targets else "center",
                    va="center" if show_all_targets else "bottom",
                    fontsize=max(fontsize - 6, 6),
                    fontweight="bold",
                    color="black",
                    clip_on=y_lim is not None,
                )

    if show_all_targets:
        ax.set_xlabel(
            y_label or f"Mean {metric}",
            fontsize=fontsize,
            fontweight="bold",
        )
        target_axis_label = (
            "Target (number of datapoints)"
            if x_label == "Number of datapoints"
            else x_label
        )
        ax.set_ylabel(target_axis_label, fontsize=fontsize, fontweight="bold")
    else:
        ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
        ax.set_ylabel(
            y_label or f"Mean {metric}",
            fontsize=fontsize,
            fontweight="bold",
        )
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    if show_all_targets:
        ax.set_yticks(range(len(x_order)))
        ax.set_yticklabels(x_tick_labels)
    else:
        ax.set_xticks(range(len(x_order)))
        ax.set_xticklabels(
            x_tick_labels,
            rotation=x_tick_rotation,
            ha="right" if x_tick_rotation else "center",
        )

    if log_y:
        positive_values = pd.to_numeric(
            summary_df[f"{metric}_mean"],
            errors="coerce",
        )
        if (positive_values.dropna() <= 0).any():
            raise ValueError("log_y=True requires all plotted values to be positive.")
        if show_all_targets:
            ax.set_xscale("log")
        else:
            ax.set_yscale("log")

    if y_lim is not None:
        if show_all_targets:
            ax.set_xlim(*y_lim)
        else:
            ax.set_ylim(*y_lim)
    elif log_y:
        metric_minimum = pd.to_numeric(
            summary_df[f"{metric}_mean"],
            errors="coerce",
        ).min() * 0.8
        if show_all_targets:
            ax.set_xlim(left=metric_minimum)
        else:
            ax.set_ylim(bottom=metric_minimum)
    elif str(metric).strip().lower() in {"r2", "oof_r2"}:
        if show_all_targets:
            ax.set_xlim(0, 1.05)
        else:
            ax.set_ylim(0, 1.05)
    elif is_scalar_metric or not _metric_higher_is_better(metric):
        if show_all_targets:
            ax.set_xlim(left=0)
        else:
            ax.set_ylim(bottom=0)
    if max_label_value is not None:
        if show_all_targets:
            left, right = ax.get_xlim()
            ax.set_xlim(left, max(right, max_label_value + 0.05))
        else:
            bottom, top = ax.get_ylim()
            ax.set_ylim(bottom, max(top, max_label_value + 0.05))

    legend = ax.get_legend()
    if legend is not None:
        handles, labels = ax.get_legend_handles_labels()
        legend.remove()
        legend = ax.legend(
            handles,
            labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 1.02),
            ncol=max(1, len(labels)),
            frameon=False,
            title=None,
        )
        for text in legend.get_texts():
            text.set_fontsize(fontsize - 3)

    plt.tight_layout(rect=(0, 0, 1, 0.92))

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(
                str(value)
                for value in (_selection_values(model) or ["all"])
            )
            file_name = (
                f"{model_name}_{metric}_hybridization_performance_"
                "vs_data_number.png"
            )
        fig.savefig(
            ensure_long_path(save_dir / file_name),
            bbox_inches="tight",
            format="png",
            dpi=900 if high_quality else 100,
        )

    if show:
        plt.show()
    else:
        plt.close(fig)

    return summary_df


def plot_model_performance_by_target_grid(
    df: pd.DataFrame,
    metric: str = "OOF_R2",
    model: Any = None,
    kernel_triples: Any = None,
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    include_kernel_config: bool = True,
    figsize: tuple = (7, 5),
    ncols: int = 3,
    fontsize: int = 12,
    x_label: str = "Model",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 35,
    y_lim: Optional[tuple] = None,
    y_max_iqr_factor: Optional[float] = None,
    log_y: bool = False,
    show_values: bool = False,
    highlight_best: bool = True,
    show: bool = False,
    high_quality: bool = False,
    save_dir: Optional[Path] = (
        HERE / "result_analysis" / "absolute_metric" / "model_comparison"
    ),
    file_name: Optional[str] = None,
) -> None:
    """Plot regular-data model comparisons for every dataset-target.

    This function accepts the combined table returned by
    ``visualize_gp.load_overall_model_results``. Each subplot represents one
    dataset-target pair and contains one bar per selected model or model/kernel
    configuration. Bars show the mean +/- sample standard deviation across
    the stored seed/fold scores. Subplots are ordered by dataset-target size.

    ``kernel_triples`` may be one triple, a list of triples, or a dictionary
    mapping raw/display model names to model-specific triples. Kernel-free
    tree and deep-learning models remain in the comparison. Set
    ``include_kernel_config=False`` to average selected kernel configurations
    within each seed/fold and produce one bar per model. Leave ``y_lim=None``
    for independently autoscaled limits in every dataset-target subplot; pass
    a two-value tuple only when all subplots should use the same fixed limits.
    Set ``y_max_iqr_factor`` to clip only values above the subplot's upper
    Tukey fence (Q3 + factor * IQR), preventing an unusually high model from
    compressing the other bars. Clipped bars are marked at the top of the
    subplot with their actual mean value.

    Example
    -------
    ``result_df = load_overall_model_results("GPU")``
    ``plot_model_performance_by_target_grid(result_df, model=models)``
    """
    filtered_df = _filter_kernel_triples(
        df,
        kernel_triples,
        keep_missing=True,
    )
    score_df = _expand_master_scores_for_profile(
        filtered_df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
    )
    if score_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} with "
            f"fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
            f"mixing_methods={mixing_methods}, and "
            f"kernel_triples={kernel_triples}."
        )

    configuration_col = "model configuration"
    score_df[configuration_col] = score_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )
    raw_configuration_cols = [
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
    ]

    if include_kernel_config:
        # Compact labels such as "GP-MAP (Bitwise)" can represent multiple
        # selected triples. Append the exact triple only when needed to keep
        # the plotted bars unambiguous.
        configurations = score_df[
            [configuration_col, *raw_configuration_cols]
        ].drop_duplicates()
        label_counts = configurations.groupby(
            configuration_col,
            dropna=False,
        ).size()
        duplicate_labels = set(label_counts[label_counts.gt(1)].index)

        def _unique_configuration_label(row: pd.Series) -> str:
            label = row[configuration_col]
            if label not in duplicate_labels:
                return label
            triple = " / ".join(
                str(row[column])
                for column in (
                    "fp kernel",
                    "count kernel",
                    "mixing method",
                )
                if pd.notna(row[column])
            )
            return f"{label}\n{triple}" if triple else label

        score_df[configuration_col] = score_df.apply(
            _unique_configuration_label,
            axis=1,
        )
        configuration_cols = [
            configuration_col,
            *raw_configuration_cols,
        ]
        repeat_values = score_df.groupby(
            ["dataset", "target", "repeat", *configuration_cols],
            as_index=False,
            dropna=False,
            sort=False,
        )[metric].mean()
    else:
        repeat_values = score_df.groupby(
            ["dataset", "target", "repeat", "model"],
            as_index=False,
            dropna=False,
            sort=False,
        )[metric].mean()
        repeat_values[configuration_col] = repeat_values["model"].map(
            _display_model_name
        )
        for column in raw_configuration_cols[1:]:
            repeat_values[column] = np.nan
        configuration_cols = [
            configuration_col,
            *raw_configuration_cols,
        ]

    summary_df = repeat_values.groupby(
        ["dataset", "target", *configuration_cols],
        as_index=False,
        dropna=False,
        sort=False,
    )[metric].agg(mean="mean", std="std", n_scores="count")
    summary_df["std"] = summary_df["std"].fillna(0.0)
    summary_df["metric"] = metric
    summary_df = _add_datapoint_counts(summary_df)

    selected_models = (
        _selection_values(model)
        or summary_df["model"].drop_duplicates().tolist()
    )
    model_order = {
        str(model_name).lower(): index
        for index, model_name in enumerate(selected_models)
    }
    configuration_order = summary_df[
        configuration_cols
    ].drop_duplicates()
    configuration_order["_sort key"] = configuration_order.apply(
        lambda row: _model_config_sort_key(row, model_order),
        axis=1,
    )
    configuration_order = configuration_order.sort_values(
        "_sort key",
        kind="mergesort",
    )
    configuration_rank = {
        label: index
        for index, label in enumerate(
            configuration_order[configuration_col]
        )
    }
    summary_df["_configuration order"] = summary_df[
        configuration_col
    ].map(configuration_rank)
    summary_df = summary_df.sort_values(
        [
            "n datapoints",
            "dataset",
            "target",
            "_configuration order",
        ],
        kind="stable",
    ).reset_index(drop=True)

    summary_df["_bar color"] = [
        INDIVIDUAL_MODEL_COLORS.get(
            configuration,
            INDIVIDUAL_MODEL_COLORS.get(str(model_name), _model_type_color(model_name)),
        )
        for configuration, model_name in zip(
            summary_df[configuration_col], summary_df["model"]
        )
    ]
    _plot_target_performance_grid(
        summary_df,
        configuration_col=configuration_col,
        metric=metric,
        figsize=figsize,
        ncols=ncols,
        fontsize=fontsize,
        x_label=x_label,
        y_label=y_label,
        x_tick_rotation=x_tick_rotation,
        y_lim=y_lim,
        y_max_iqr_factor=y_max_iqr_factor,
        log_y=log_y,
        show_values=show_values,
        highlight_best=highlight_best,
        show=show,
        high_quality=high_quality,
        save_dir=save_dir,
        file_name=file_name or f"{metric}_model_comparison_by_target.png",
    )


def plot_model_feature_importance_stability_by_target_grid(
    df: pd.DataFrame,
    model_importance_metrics: Mapping[str, str],
    *,
    y_label: str = "Kendall's W",
    y_lim: Optional[tuple] = (0, 1.05),
    save_dir: Optional[Path] = (
        HERE / "result_analysis" / "average_performance" / "model_comparison"
        / "all_targets"
    ),
    file_name: str = "feature_importance_stability.png",
    **grid_options: Any,
) -> None:
    """Plot stored Kendall's W scores in panels ordered by dataset-target size.

    The mapping selects a stability source for each model, using the same
    model and metric names as the overall stability comparison. Each bar
    uses the stored agreement across CV fold models for one configuration.
    Kernel filters and layout options are passed to
    :func:`plot_model_performance_by_target_grid`.
    """
    comparison_df, resolved_metrics = _prepare_model_feature_importance_stability_data(
        df, model_importance_metrics
    )
    plot_model_performance_by_target_grid(
        df=comparison_df,
        metric="lengthscale_kendalls_w",
        model=list(resolved_metrics),
        y_label=y_label,
        y_lim=y_lim,
        save_dir=save_dir,
        file_name=file_name,
        **grid_options,
    )


def plot_hybridization_performance_by_target_grid(
    df: pd.DataFrame,
    metric: str = "OOF_R2",
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    figsize: tuple = (7, 5),
    ncols: int = 3,
    fontsize: int = 12,
    x_label: str = "Hybridization method",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 0,
    y_lim: Optional[tuple] = None,
    y_max_iqr_factor: Optional[float] = None,
    log_y: bool = False,
    show_values: bool = False,
    highlight_best: bool = True,
    show: bool = False,
    high_quality: bool = False,
    save_dir: Optional[Path] = (
        HERE / "result_analysis" / "average_performance" / "hybridization_comparison"
        / "dataset_downbreak"
    ),
    file_name: Optional[str] = None,
) -> pd.DataFrame:
    """Compare hybridization methods for one model in a grid of dataset-targets.

    Panels are ordered by datapoint count. Each bar summarizes the selected
    kernel configurations for one hybridization method. Repeat/fold scores
    are averaged within each configuration before computing the bar mean and
    sample standard deviation across configurations.

    Pass ``y_lim`` for shared limits or ``y_max_iqr_factor`` for an upper limit
    based on each panel's error bar extents. Clipped upper extents are marked
    with the actual mean. Returns the per-target method summary.
    """
    selected_models = _selection_values(model)
    if selected_models is None or len(selected_models) != 1:
        raise ValueError("Select exactly one model for the hybridization grid.")
    model_name = selected_models[0]
    score_df = _hybridization_scores(
        df, metric, model_name, fp_kernels, count_kernels, mixing_methods, kernel_triples
    )
    method_col = "hybridization method"
    summary_df = _summarize_hybridization_by_target(score_df, metric, method_col)

    methods = (
        summary_df[["mixing method", method_col]]
        .drop_duplicates()
        .set_index("mixing method")[method_col]
    )
    # Keep distinct methods identifiable when their compact labels coincide.
    duplicate_labels = methods.duplicated(keep=False)
    methods.loc[duplicate_labels] = methods.index[duplicate_labels].map(
        _mixing_method_label
    )
    summary_df[method_col] = summary_df["mixing method"].map(methods)

    selected_mixes = _selection_values(mixing_methods) or DEFAULT_MIXING_METHODS
    method_rank = {
        str(method).lower(): rank for rank, method in enumerate(selected_mixes)
    }
    summary_df["_method order"] = (
        summary_df["mixing method"].str.lower().map(method_rank).fillna(len(method_rank))
    )
    summary_df = (
        summary_df.sort_values(
            ["n datapoints", "dataset", "target", "_method order", "mixing method"],
            kind="stable",
        )
        .drop(columns="_method order")
        .reset_index(drop=True)
    )
    fallback_colors = sns.color_palette("Set2", n_colors=len(methods))
    palette = {
        method: HYBRIDIZATION_METHOD_COLORS.get(method, fallback)
        for method, fallback in zip(methods.index, fallback_colors)
    }
    grid_df = summary_df.rename(
        columns={f"{metric}_mean": "mean", f"{metric}_std": "std"}
    ).assign(**{"_bar color": summary_df["mixing method"].map(palette)})
    _plot_target_performance_grid(
        grid_df,
        configuration_col=method_col,
        metric=metric,
        figsize=figsize,
        ncols=ncols,
        fontsize=fontsize,
        x_label=x_label,
        y_label=y_label,
        x_tick_rotation=x_tick_rotation,
        y_lim=y_lim,
        y_max_iqr_factor=y_max_iqr_factor,
        log_y=log_y,
        show_values=show_values,
        highlight_best=highlight_best,
        show=show,
        high_quality=high_quality,
        save_dir=save_dir,
        file_name=file_name or (
            f"{_safe_filename_component(model_name)}_{_safe_filename_component(metric)}"
            "_hybridization_performance_by_target.png"
        ),
        mark_fixed_limit=True,
    )
    return summary_df


def _plot_target_performance_grid(
    summary_df: pd.DataFrame,
    *,
    configuration_col: str,
    metric: str,
    figsize: tuple,
    ncols: int,
    fontsize: int,
    x_label: str,
    y_label: Optional[str],
    x_tick_rotation: int,
    y_lim: Optional[tuple],
    y_max_iqr_factor: Optional[float],
    log_y: bool,
    show_values: bool,
    highlight_best: bool,
    show: bool,
    high_quality: bool,
    save_dir: Optional[Path],
    file_name: str,
    mark_fixed_limit: bool = False,
) -> None:
    if ncols < 1:
        raise ValueError("ncols must be at least 1.")
    if y_lim is not None and (
        len(y_lim) != 2
        or not np.isfinite(y_lim).all()
        or not y_lim[0] < y_lim[1]
    ):
        raise ValueError(
            "y_lim must contain two finite values with lower < upper."
        )
    if y_max_iqr_factor is not None:
        y_max_iqr_factor = float(y_max_iqr_factor)
        if not np.isfinite(y_max_iqr_factor) or y_max_iqr_factor <= 0:
            raise ValueError(
                "y_max_iqr_factor must be a positive finite number."
            )
        if y_lim is not None:
            raise ValueError(
                "Use either y_lim or y_max_iqr_factor, not both."
            )
        if log_y:
            raise ValueError(
                "y_max_iqr_factor cannot currently be combined with log_y."
            )

    target_groups = list(
        summary_df.groupby(
            ["dataset", "target"],
            sort=False,
            dropna=False,
        )
    )
    nrows = int(np.ceil(len(target_groups) / ncols))
    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols,
        figsize=(figsize[0] * ncols, figsize[1] * nrows),
        squeeze=False,
    )
    axes_flat = axes.ravel()
    higher_is_better = _metric_higher_is_better(metric)

    try:
        for ax, ((_, target), target_df) in zip(
            axes_flat,
            target_groups,
        ):
            positions = np.arange(len(target_df), dtype=float)
            means = target_df["mean"].to_numpy(dtype=float)
            standard_deviations = target_df["std"].to_numpy(dtype=float)
            colors = target_df["_bar color"].tolist()

            if log_y:
                if (means <= 0).any():
                    raise ValueError(
                        "log_y=True requires all plotted means to be positive."
                    )
                positive_floor = float(np.min(means)) * 0.1
                lower_errors = np.minimum(
                    standard_deviations,
                    np.maximum(means - positive_floor, 0),
                )
                error_values = np.vstack(
                    [lower_errors, standard_deviations]
                )
            else:
                error_values = standard_deviations

            bars = ax.bar(
                positions,
                means,
                width=0.67,
                yerr=error_values if error_values.any() else None,
                capsize=3,
                color=colors,
                edgecolor="none",
                error_kw={"elinewidth": 1.0, "capthick": 1.0},
            )
            if highlight_best:
                best_value = (
                    np.nanmax(means)
                    if higher_is_better
                    else np.nanmin(means)
                )
                for bar, mean_value, color in zip(bars, means, colors):
                    if np.isclose(mean_value, best_value):
                        bar.set_hatch("///")
                        bar.set_edgecolor(color)
                        bar.set_linewidth(1.0)
            if show_values:
                ax.bar_label(
                    bars,
                    labels=[f"{value:.2f}" for value in means],
                    padding=2,
                    fontsize=max(fontsize - 5, 6),
                    clip_on=True,
                )

            n_datapoints = float(target_df["n datapoints"].iloc[0])
            n_label = (
                f"{int(n_datapoints)}"
                if n_datapoints.is_integer()
                else f"{n_datapoints:g}"
            )
            target_label = str(target).removeprefix("target_")
            ax.set_title(
                f"{target_label} (n={n_label})",
                fontsize=fontsize + 1,
            )
            ax.set_xticks(positions)
            ax.set_xticklabels(
                target_df[configuration_col],
                rotation=x_tick_rotation,
                ha="right" if x_tick_rotation else "center",
            )
            ax.set_xlabel(x_label, fontsize=fontsize)
            ax.set_ylabel(
                y_label or f"Mean {metric}",
                fontsize=fontsize,
            )
            ax.tick_params(axis="both", labelsize=fontsize - 2)
            upper_extents = means + standard_deviations
            displayed_upper = None
            if y_lim is not None:
                ax.set_ylim(*y_lim)
                if mark_fixed_limit:
                    displayed_upper = y_lim[1]
            elif y_max_iqr_factor is not None:
                lower_extents = means - standard_deviations
                finite_lower = lower_extents[np.isfinite(lower_extents)]
                finite_upper = upper_extents[np.isfinite(upper_extents)]
                lower_limit = min(
                    0.0,
                    float(np.min(finite_lower)),
                )
                first_quartile, third_quartile = np.percentile(
                    finite_upper,
                    [25, 75],
                )
                upper_fence = third_quartile + y_max_iqr_factor * (
                    third_quartile - first_quartile
                )
                robust_upper = max(
                    0.0,
                    min(float(np.max(finite_upper)), float(upper_fence)),
                )
                data_span = robust_upper - lower_limit
                if data_span <= 0:
                    data_span = max(
                        abs(robust_upper),
                        abs(lower_limit),
                        1.0,
                    )
                padding = 0.06 * data_span
                displayed_lower = (
                    lower_limit - padding
                    if lower_limit < 0
                    else 0.0
                )
                displayed_upper = robust_upper + padding
                ax.set_ylim(displayed_lower, displayed_upper)

            if displayed_upper is not None:
                annotate_clipped_bar_means(
                    ax,
                    positions,
                    means,
                    upper_extents,
                    displayed_upper,
                    fontsize=max(fontsize - 5, 7),
                )
            if log_y:
                ax.set_yscale("log")

        for ax in axes_flat[len(target_groups):]:
            ax.set_visible(False)

        fig.tight_layout()
        if save_dir is not None:
            output_dir = ensure_long_path(Path(save_dir))
            os.makedirs(output_dir, exist_ok=True)
            output_path = ensure_long_path(output_dir / file_name)
            fig.savefig(
                output_path,
                bbox_inches="tight",
                format="png",
                dpi=900 if high_quality else 150,
            )
        if show:
            plt.show()
    finally:
        plt.close(fig)


def _safe_filename_component(value: Any) -> str:
    """Return a filesystem-safe, readable filename component."""
    component = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("._")
    return component or "unnamed"


def _compact_filename_component(value: Any, max_length: int = 60) -> str:
    """Shorten long components while retaining a collision-resistant suffix."""
    component = _safe_filename_component(value)
    if len(component) <= max_length:
        return component
    digest = sha1(component.encode("utf-8")).hexdigest()[:8]
    return f"{component[:max_length - len(digest) - 1]}_{digest}"


def plot_regular_vs_permuted_fp_performance_by_target(
    regular_df: Optional[pd.DataFrame] = None,
    permuted_df: Optional[pd.DataFrame] = None,
    count_only_df: Optional[pd.DataFrame] = None,
    permuted_count_df: Optional[pd.DataFrame] = None,
    metric: str = "OOF_R2",
    model: str = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    figsize: tuple = (7, 5),
    ncols: int = 3,
    fontsize: int = 13,
    y_label: Optional[str] = None,
    y_lim: Optional[tuple] = None,
    log_y: bool = False,
    show_values: bool = True,
    show: bool = False,
    high_quality: bool = True,
    save_dir: Optional[Path] = None,
    *,
    gradient_bars: bool = False,
    file_name: Optional[str] = None,
    highlight_best: bool = False,
) -> pd.DataFrame:
    """Compare any available regular and permuted-feature results by target.

    One subplot is created per dataset-target pair, with all subplots combined
    in a single figure. The number of datapoints is shown in each subplot
    title. ``figsize`` specifies the size of one subplot and ``ncols`` controls
    the number of subplot columns. Mixing methods are shown on the x-axis and
    the training conditions are placed next to each other. Every input
    DataFrame is optional, but at least one must contain plottable values. When
    multiple hybrid DataFrames are supplied, only configurations shared by
    those DataFrames are compared. Count-only bars are added for ``sum`` and
    ``product`` when matching hybrid results are available, or plotted on
    their own when no hybrid DataFrame is supplied.

    ``fp_kernels`` and ``count_kernels`` accept either one kernel or a list.
    When multiple matching kernel configurations are selected, their values
    are averaged once for each mixing method and training condition. With one
    matching configuration, its value is retained.

    Set ``gradient_bars=True`` to shade each bar using its existing color.
    Set ``highlight_best=True`` to hatch the best mean in each target, including ties.
    Pass ``file_name`` to override the generated PNG name in ``save_dir``.
    NLL panels keep negative values visible and cap the upper axis at a
    pronounced gap in the bar and error-bar heights. Clipped bars are marked
    with their actual mean. Use ``y_lim=(None, upper)`` to set an explicit cap
    while keeping each panel's automatic lower limit.

    The returned DataFrame contains the plotted mean, standard deviation,
    value count, and output path for every condition and mixing method.
    """
    selected_fp_kernels = _selection_values(fp_kernels) or ["TanimotoMatern32"]
    selected_count_kernels = _selection_values(count_kernels) or ["Matern32"]
    selected_methods = _selection_values(mixing_methods) or list(
        DEFAULT_MIXING_METHODS
    )
    if all(
        source_df is None
        for source_df in (
            regular_df,
            permuted_df,
            count_only_df,
            permuted_count_df,
        )
    ):
        raise ValueError("At least one performance DataFrame must be provided.")

    condition_frames = []
    for condition, source_df in (
        ("C + FP", regular_df),
        ("C + Permuted FP", permuted_df),
        ("Permuted C + FP", permuted_count_df),
    ):
        if source_df is None:
            continue
        expanded = _expand_master_scores_for_profile(
            source_df,
            metric=metric,
            model=model,
            fp_kernels=selected_fp_kernels,
            count_kernels=selected_count_kernels,
            mixing_methods=selected_methods,
        )
        if expanded.empty:
            continue
        expanded = expanded.dropna(subset=[metric, "mixing method"]).copy()
        if expanded.empty:
            continue
        expanded["training condition"] = condition
        condition_frames.append(expanded)

    comparison_frames = []
    paired_comparison_df = None
    if condition_frames:
        paired_comparison_df = pd.concat(condition_frames, ignore_index=True)
        paired_comparison_df = _add_datapoint_counts(paired_comparison_df)

        if len(condition_frames) > 1:
            pair_columns = [
                "dataset",
                "target",
                "fp kernel",
                "count kernel",
                "mixing method",
            ]
            paired_methods = (
                paired_comparison_df.groupby(
                    pair_columns,
                    dropna=False,
                )["training condition"]
                .nunique()
                .loc[lambda counts: counts == len(condition_frames)]
                .index
            )
            paired_method_df = pd.DataFrame(
                paired_methods.tolist(),
                columns=pair_columns,
            )
            paired_comparison_df = paired_comparison_df.merge(
                paired_method_df,
                on=pair_columns,
                how="inner",
            )

        if not paired_comparison_df.empty:
            comparison_frames.append(paired_comparison_df)

    count_only_methods = [
        method
        for method in selected_methods
        if str(method).lower() in {"sum", "product"}
    ]
    if count_only_df is not None and count_only_methods:
        count_only_expanded = _expand_master_scores_for_profile(
            count_only_df,
            metric=metric,
            model=model,
            count_kernels=selected_count_kernels,
            mixing_methods=count_only_methods,
        )
        if not count_only_expanded.empty:
            count_only_expanded = count_only_expanded.dropna(
                subset=[metric, "mixing method"]
            ).copy()
        if not count_only_expanded.empty:
            count_only_expanded["training condition"] = "C only"
            count_only_expanded = _add_datapoint_counts(count_only_expanded)
            if (
                paired_comparison_df is not None
                and not paired_comparison_df.empty
            ):
                count_match_columns = [
                    "dataset",
                    "target",
                    "count kernel",
                    "mixing method",
                ]
                paired_count_keys = paired_comparison_df[
                    count_match_columns
                ].drop_duplicates()
                count_only_expanded = count_only_expanded.merge(
                    paired_count_keys,
                    on=count_match_columns,
                    how="inner",
                )
            if not count_only_expanded.empty:
                comparison_frames.append(count_only_expanded)

    if not comparison_frames:
        raise ValueError(
            "None of the provided DataFrames contain mutually plottable "
            f"{metric} values for model={model}, "
            f"fp_kernels={selected_fp_kernels}, "
            f"count_kernels={selected_count_kernels}, and "
            f"mixing_methods={selected_methods}."
        )

    comparison_df = pd.concat(comparison_frames, ignore_index=True)

    comparison_df["hybridization method"] = comparison_df["mixing method"].map(
        lambda method: _mixing_method_label(method)
        .replace("ΣF", "F")
        .replace("ΠF", "F")
    )
    summary_df = (
        comparison_df.groupby(
            [
                "dataset",
                "target",
                "n datapoints",
                "mixing method",
                "hybridization method",
                "training condition",
            ],
            dropna=False,
        )[metric]
        .agg(["mean", "std", "count"])
        .reset_index()
        .rename(
            columns={
                "mean": f"{metric}_mean",
                "std": f"{metric}_std",
                "count": f"{metric}_count",
            }
        )
    )
    summary_df[f"{metric}_std"] = summary_df[f"{metric}_std"].fillna(0.0)
    summary_df["output path"] = None

    method_rank = {
        str(method).lower(): index
        for index, method in enumerate(selected_methods)
    }
    available_conditions = set(summary_df["training condition"])
    condition_order = [
        condition
        for condition in (
            "C only",
            "C + FP",
            "C + Permuted FP",
            "Permuted C + FP",
        )
        if condition in available_conditions
    ]
    condition_palette = {
        "C only": "#d7191c",
        "C + FP": "#fdae61",
        "C + Permuted FP": "#2c7bb6",
        "Permuted C + FP": "#646464",
    }
    if ncols < 1:
        raise ValueError("ncols must be at least 1.")

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)

    summary_df = summary_df.sort_values(
        ["n datapoints", "dataset", "target"],
        kind="stable",
    ).reset_index(drop=True)
    group_columns = ["dataset", "target"]
    target_groups = list(summary_df.groupby(group_columns, sort=False))
    nrows = int(np.ceil(len(target_groups) / ncols))
    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols,
        figsize=(figsize[0] * ncols, figsize[1] * nrows),
        sharey=False,
        squeeze=False,
    )
    axes_flat = axes.ravel()
    legend_handles = [
        Patch(facecolor=condition_palette[condition], label=condition)
        for condition in condition_order
    ]
    metric_key = str(metric).strip().lower()
    is_nll = metric_key in {"nll", "oof_nll"}
    higher_is_better = _metric_higher_is_better(metric)
    requested_lower, requested_upper = y_lim if y_lim is not None else (None, None)

    for ax, ((dataset, target), target_df) in zip(axes_flat, target_groups):
        lower_limit = requested_lower
        upper_limit = requested_upper
        if is_nll and upper_limit is None and not log_y:
            upper_extents = (
                target_df[f"{metric}_mean"] + target_df[f"{metric}_std"]
            ).to_numpy()
            cap = nll_outlier_upper_limit(upper_extents)
            if cap is not None and (requested_lower is None or requested_lower < cap):
                upper_limit = cap
                if lower_limit is None:
                    lowest_extent = (
                        target_df[f"{metric}_mean"] - target_df[f"{metric}_std"]
                    ).min()
                    lower_limit = (
                        lowest_extent - 0.05 * (cap - lowest_extent)
                        if lowest_extent < 0
                        else 0.0
                    )

        target_df = target_df.copy()
        target_df["_method_rank"] = target_df["mixing method"].map(
            lambda method: method_rank.get(
                str(method).lower(),
                len(method_rank),
            )
        )
        target_df = target_df.sort_values(
            ["_method_rank", "mixing method", "training condition"],
            kind="stable",
        )
        method_order = (
            target_df[["hybridization method", "_method_rank"]]
            .drop_duplicates()
            .sort_values("_method_rank", kind="stable")["hybridization method"]
            .tolist()
        )

        sns.barplot(
            data=target_df,
            x="hybridization method",
            y=f"{metric}_mean",
            hue="training condition",
            order=method_order,
            hue_order=condition_order,
            palette=condition_palette,
            errorbar=None,
            ax=ax,
        )

        summary_lookup = target_df.set_index(
            ["hybridization method", "training condition"]
        )[[f"{metric}_mean", f"{metric}_std"]]
        bar_containers = ax.containers[: len(condition_order)]
        value_labels = []
        for condition_index, container in enumerate(bar_containers):
            condition = condition_order[condition_index]
            condition_methods = [
                method
                for method in method_order
                if (method, condition) in summary_lookup.index
            ]
            for bar, method in zip(container.patches, condition_methods):
                values = summary_lookup.loc[(method, condition)]
                mean_value = float(values[f"{metric}_mean"])
                std_value = float(values[f"{metric}_std"])
                x_position = bar.get_x() + bar.get_width() / 2
                if std_value > 0:
                    ax.errorbar(
                        x_position,
                        mean_value,
                        yerr=std_value,
                        fmt="none",
                        ecolor="black",
                        elinewidth=1.0,
                        capsize=3,
                        capthick=1.0,
                        zorder=4,
                    )
                upper_extent = mean_value + max(std_value, 0)
                if is_nll and upper_limit is not None and upper_extent > upper_limit:
                    ax.annotate(
                        f"↑ {mean_value:.3g}",
                        xy=(x_position, upper_limit),
                        xytext=(0, -3),
                        textcoords="offset points",
                        ha="center",
                        va="top",
                        fontsize=max(fontsize - 4, 7),
                        fontweight="bold",
                        clip_on=True,
                    )
                    continue

                value_labels.append((x_position, upper_extent, mean_value))

        target_label = str(target).removeprefix("target_")
        n_datapoints = target_df["n datapoints"].iloc[0]
        n_label = (
            f"{int(n_datapoints)}"
            if float(n_datapoints).is_integer()
            else f"{n_datapoints:g}"
        )
        ax.set_title(
            f"{target_label} (n={n_label})",
            fontsize=fontsize + 1,
        )
        ax.set_xlabel("Hybridization method", fontsize=fontsize)
        ax.set_ylabel(y_label or f"Mean {metric}", fontsize=fontsize)
        ax.tick_params(axis="both", labelsize=fontsize - 2)
        ax.tick_params(axis="x", rotation=20)

        if log_y:
            values = pd.to_numeric(target_df[f"{metric}_mean"], errors="coerce")
            if (values.dropna() <= 0).any():
                plt.close(fig)
                raise ValueError(
                    "log_y=True requires all plotted values to be positive."
                )
            ax.set_yscale("log")
        if y_lim is not None or upper_limit is not None:
            ax.set_ylim(bottom=lower_limit, top=upper_limit)
        elif metric_key in {"r2", "oof_r2"}:
            ax.set_ylim(0, 1.05)
        elif not is_nll and not higher_is_better:
            ax.set_ylim(bottom=0)
        if value_labels and not log_y and upper_limit is None:
            bottom, top = ax.get_ylim()
            highest_extent = max(upper_extent for _, upper_extent, _ in value_labels)
            ax.set_ylim(bottom, max(top, highest_extent + 0.05))

        if show_values:
            bottom, top = ax.get_ylim()
            label_floor = max(bottom, 0.0) if top > 0 else bottom
            for x_position, upper_extent, mean_value in value_labels:
                ax.annotate(
                    f"{mean_value:.2f}",
                    xy=(x_position, max(upper_extent, label_floor)),
                    xytext=(0, 3),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=max(fontsize - 3, 7),
                    clip_on=upper_limit is not None,
                )

        bars = [bar for container in bar_containers for bar in container.patches]
        colors = [bar.get_facecolor() for bar in bars]
        if gradient_bars:
            apply_vertical_bar_gradients(ax, bars, colors, light_mix=0.25, edge_linewidth=0)
        if highlight_best:
            hatch_best_bars(
                bars,
                [bar.get_height() for bar in bars],
                colors,
                higher_is_better=higher_is_better,
            )

        legend = ax.get_legend()
        if legend is not None:
            legend.remove()

    for ax in axes_flat[len(target_groups):]:
        ax.set_visible(False)

    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.995),
        ncol=len(condition_order),
        frameon=False,
        fontsize=fontsize + 5,
        handlelength=2.5,
        handleheight=1.5,
        columnspacing=2.0,
    )

    fig.tight_layout(rect=(0, 0, 1, 0.95))
    if save_dir is not None:
        if file_name is None:
            condition_filename = "_vs_".join(
                _safe_filename_component(condition).lower()
                for condition in condition_order
            )
            filename_parts = [
                model,
                "-".join(map(str, selected_fp_kernels)),
                "-".join(map(str, selected_count_kernels)),
                metric,
                f"{condition_filename}_by_target",
            ]
            file_name = "_".join(
                _compact_filename_component(part) for part in filename_parts
            ) + ".png"
        output_path = ensure_long_path(save_dir / file_name)
        fig.savefig(
            output_path,
            bbox_inches="tight",
            format="png",
            dpi=900 if high_quality else 100,
        )
        summary_df["output path"] = str(output_path)

    if show:
        plt.show()
    plt.close(fig)

    return summary_df


if __name__ == "__main__":
    master_device = "GPU"
    result_df = load_overall_model_results(master_device)

    structure_and_count_results = load_analysis_results(
        MASTER_DATA / f"Tree_and_GP_structure_and_count_{master_device}.pkl"
    )
    
    count_results = load_analysis_results(
        MASTER_DATA / f"Tree_and_GP_COUNT_only_{master_device}.pkl"
    )
    permuted_fp_result = load_analysis_results(
        MASTER_DATA / f"GP_random_fp_permutation_{master_device}.pkl"
    )

    unique_permuted_fp_result = load_analysis_results(
        MASTER_DATA / f"GP_unique_fp_permutation_{master_device}.pkl"
    )
    permuted_count_result = load_analysis_results(
        MASTER_DATA / f"GP_random_count_permutation_{master_device}.pkl"
    )

    Separate_datasets_save = (
        HERE
        / "result_analysis"
        / "average_performance"
        / "hybridization_comparison"
        / "target_grid"
    )

    # plot_hybridization_performance_vs_data_number(
    #     df=result_df,
    #     metric="OOF_R2",
    #     model="GpyroHMC",
    #     fp_kernels=[
    #         "TanimotoRBF",
    #         "TanimotoMatern32",
    #         "TanimotoMatern52",
    #     ],
    #     count_kernels=[
    #         "RBF",
    #         "Matern32",
    #         "Matern52",],
    #     show_all_targets=True,
    #     mixing_methods=[
    #         "sum",
    #         "product",
    #         "(count:+)x(fp:+)",
    #         "(count:x)+(fp:x)",
    #     ],
    #     y_label="R² (OOF)",
    #     fontsize=17,
    #     figsize=(11, 8),
    #     show=True,
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "average_performance"
    #         / "hybridization_comparison"
    #         / "dataset_downbreak"
    #     ),
    #     file_name="R2OOF_GpyroHMC_SK_all_config_vs_data_number_all_targets.png",
    # )



    models = [
        "RF",
        "XGBR",
        "NGB",
        "GPytorchMAP",
        "GpyroHMC",
        # "MGK",
        # "GNN-GP",
        # "GNN-GP-SN",
        # "GNN-MLP",
        # "GNN-MLP-Ens",
        "MLP-GP",
        "MLP-GP-SN",
    ]
    selected_kernel_triples = {
        "MGK": ("Graph", "Matern32", "(count:+)x(graph:x)"),
        "GP-MAP": [
            ("Matern32", "Matern32", "(count:x)+(fp:x)"),
            ("TanimotoMatern32", "Matern32", "(count:x)+(fp:x)"),
        ],
        "GP-HMC": [
            ("Matern32", "Matern32", "(count:+)x(fp:x)"),
            ("TanimotoMatern32", "Matern32", "(count:+)x(fp:x)"),
        ],
    }

    # plot_model_performance_by_target_grid(
    #     df=result_df,
    #     metric="OOF_nll",
    #     model=models,
    #     kernel_triples=selected_kernel_triples,
    #     y_label="NLL (OOF)",
    #     # y_lim=(0,1),
    #     # y_max_iqr_factor=10.0,
    #     ncols=3,
    #     fontsize=15,
    #     figsize=(5, 4),
    #     show=True,
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "average_performance"
    #         / "model_comparison"
    #         / "all_targets"
    #     ),
    #     file_name="OOF_NLL.png",
    # )

    # feature_importance_df = load_analysis_results(
    #     MASTER_DATA / "feature_importance_stability.pkl"
    # )
    # plot_model_feature_importance_stability_by_target_grid(
    #     df=feature_importance_df,
    #     model_importance_metrics=FEATURE_STABILITY_MODEL_METRICS,
    #     kernel_triples=MODEL_COMPARISON_KERNEL_TRIPLES,
    #     ncols=3,
    #     fontsize=15,
    #     figsize=(5, 4),
    #     show=True,
    # )


    # plot_hybridization_performance_vs_data_number(
    #     df=unique_permuted_fp_result,
    #     metric="OOF_R2",
    #     model="GpytorchMAP",
    #     fp_kernels=[
    #         # "RBF",
    #         "TanimotoMatern32",
    #         # "Matern52",
    #     ],
    #     count_kernels=["Matern32"],
    #     show_all_targets=True,
    #     mixing_methods=[
    #         "sum",
    #         "product",
    #         "(count:+)x(fp:+)", 
    #         "(count:x)+(fp:x)",
    #     ],
    #     y_label="R² (OOF)",
    #     fontsize=17,
    #     figsize=(11, 8),
    #     show=True,
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "average_performance"
    #         / "hybridization_comparison"
    #         / "dataset_downbreak"
    #     ),
    #     file_name="R2OOF_GPytorchMAP_SK_all_config_vs_data_number_all_targets_unique_permuted_fp.png",
    # )


    plot_hybridization_performance_vs_data_number(
        df=result_df,
        metric="OOF_R2",
        model="GpyroHMC",
        fp_kernels=["Matern32", ],
        count_kernels=["Matern32"],
        show_all_targets=True,
        mixing_methods=[
            "sum",
            "product",
            "(count:+)x(fp:+)",
            "(count:x)+(fp:x)",
        ],
        y_label="R² (OOF)",
        y_lim=(0, 1.08),
        fontsize=17,
        figsize=(11, 8),
        high_quality=False,
        show=True,
        save_dir=(
            HERE
            / "result_analysis"
            / "average_performance"
            / "hybridization_comparison"
            / "dataset_downbreak"
        ),
        file_name="R2OOF_GPyroHMC_Bitwise_all_config.png",
    )


    # target_grid_dir = (
    #     HERE
    #     / "result_analysis"
    #     / "average_performance"
    #     / "hybridization_comparison"
    #     / "target_grid"
    # )
    # model_kernel_groups = [
    #     (
    #         "GPytorchMAP",
    #         ["Matern32", "Matern52", "RBF"],
    #         {
    #             "Bitwise": ["Matern32", "Matern52", "RBF"],
    #             "SK": ["TanimotoMatern32", "TanimotoMatern52", "TanimotoRBF", "Tanimoto"],
    #         },
    #     ),
    #     (
    #         "GpyroHMC",
    #         ["Matern32"],
    #         {
    #             "Bitwise": ["Matern32"],
    #             "SK": ["TanimotoMatern32"],
    #         },
    #     ),
    # ]
    # for model, count_kernels, fp_kernel_groups in model_kernel_groups:
    #     for representation, fp_kernels in fp_kernel_groups.items():
    #         config_name = (
    #             f"{fp_kernels[0]}_{count_kernels[0]}"
    #             if len(fp_kernels) == len(count_kernels) == 1
    #             else "all_config"
    #         )
    #         plot_hybridization_performance_by_target_grid(
    #             df=result_df,
    #             metric="OOF_sharpness",
    #             model=model,
    #             fp_kernels=fp_kernels,
    #             count_kernels=count_kernels,
    #             mixing_methods=[
    #                 "sum",
    #                 "product",
    #                 "(count:+)x(fp:x)",
    #                 "(count:x)+(fp:x)",
    #             ],
    #             y_label="Sharpness (OOF)",
    #             # y_lim=(0, 20),
    #             ncols=3,
    #             fontsize=14,
    #             figsize=(5, 3.5),
    #             show=False,
    #             save_dir=target_grid_dir,
    #             file_name=f"SHARPNESSOOF_{model}_{representation}_{config_name}_by_target.png",
    #         )

    # plot_hybridization_performance_vs_data_number(
    #     df=result_df,
    #     metric="OOF_R2",
    #     model="MGK",
    #     fp_kernels=["Graph"],
    #     count_kernels=["Matern32", "Matern52", "RBF"],
    #     show_all_targets=True,
    #     mixing_methods=[
    #         "sum",
    #         "product",
    #         "(count:+)x(Graph:x)",# train on this
    #         "(count:x)+(Graph:x)",
    #     ],
    #     y_label="R² (OOF)",
    #     fontsize=17,
    #     figsize=(11, 8),
    #     show=True,
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "average_performance"
    #         / "hybridization_comparison"
    #         / "dataset_downbreak"
    #     ),
    #     file_name="R2OOF_MGK_all_config_vs_data_number_all_targets.png",
    # )


    plot_regular_vs_permuted_fp_performance_by_target(
        regular_df=result_df,
        permuted_df=unique_permuted_fp_result,
        # count_only_df=count_results,
        permuted_count_df=permuted_count_result,
        metric="OOF_R2",
        model="GPytorchMAP",
        fp_kernels=[
            "TanimotoMatern32",
        ],
        count_kernels=["Matern32"],
        mixing_methods=[
            "sum",
            "product",
            "(count:+)x(fp:+)",
            "(count:x)+(fp:x)",
        ],
        y_label="R² (OOF)",
        fontsize=15,
        # y_lim=(0, .5),
        figsize=(6, 5),
        show=False,
        save_dir=Separate_datasets_save,
        gradient_bars=False,
        highlight_best=False,
        high_quality=False,
        file_name=(
            "R2OOF_GPytorchMAP_TanimotoMatern32_Matern32"
            "_FP_Only_Conly_vs_CFP_vs_Cpermuted_vs_FPpermuted.png"
        ),
    )
