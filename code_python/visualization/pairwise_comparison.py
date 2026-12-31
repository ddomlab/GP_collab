"""Paired score statistics and heatmaps for performance-profile comparisons."""

from itertools import combinations
from typing import Literal, Optional

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
import pingouin as pg
from scipy.stats import wilcoxon
import seaborn as sns


DEFAULT_PAIRWISE_P_VALUE_BINS = (0.0, 0.05, 0.10, 0.50, 0.70, 1.0)

METRIC_LABELS = {
    "r2": "R²",
    "OOF_R2": "R²",
    "rmse": "RMSE",
    "mae": "MAE",
    "nll": "NLL",
    "OOF_nll": "NLL",
    "cvpp_ama": "AMA",
    "OOF_cvpp_ama": "AMA",
    "cdf_ama": "CDF AMA",
    "OOF_cdf_ama": "CDF AMA",
    "ece": "ECE",
    "OOF_ece": "ECE",
    "RUSC": "RUSC",
    "OOF_RUSC": "RUSC",
    "Cv": "Cv",
    "OOF_Cv": "Cv",
    "sharpness": "Sharpness",
    "OOF_sharpness": "Sharpness",
}


def pairwise_score_statistics(
    score_matrix: pd.DataFrame,
    metric: str,
    *,
    dataset_level: str = "dataset",
    test_repeats_separately: bool = False,
    include_mean_difference: bool = False,
) -> pd.DataFrame:
    """Compare method columns with rows aligned by case and repeat."""
    test_levels = [column for column in score_matrix.index.names if column != "repeat"]
    rows = []
    p_values = []
    mean_differences = []
    for method_a, method_b in combinations(score_matrix.columns, 2):
        differences = (score_matrix[method_a] - score_matrix[method_b]).dropna()
        test_differences = (
            differences
            if test_repeats_separately
            else differences.groupby(level=test_levels, dropna=False).median()
        )
        p_value = np.nan
        if len(test_differences) >= 2:
            p_value = (
                wilcoxon(test_differences, alternative="two-sided").pvalue
                if test_differences.ne(0).any()
                else 1.0
            )
        p_values.append(p_value)
        if include_mean_difference:
            mean_differences.append(test_differences.mean())
        rows.append((
            metric,
            method_a,
            method_b,
            len(differences),
            differences.index.get_level_values(dataset_level).nunique(),
            len(test_differences),
            test_differences.median(),
        ))

    comparisons = pd.DataFrame(rows, columns=[
        "metric",
        "method_a",
        "method_b",
        "n_matched_scores",
        "n_datasets",
        "n_test_cases",
        "median_paired_score_difference",
    ])
    p_values = np.asarray(p_values)
    testable = np.isfinite(p_values)
    comparisons["holm_adjusted_p_value"] = np.nan
    if testable.any():
        comparisons.loc[testable, "holm_adjusted_p_value"] = pg.multicomp(
            p_values[testable], method="holm"
        )[1]
    if metric.lower() in {"nll", "oof_nll"}:
        # The A-minus-B NLL gap is a log density ratio for B over A.
        gap = comparisons["median_paired_score_difference"]
        comparisons["predictive_density_ratio_b_over_a"] = np.exp(gap)
        comparisons["predictive_density_percent_change_b_vs_a"] = 100 * np.expm1(gap)
    if include_mean_difference:
        comparisons["mean_paired_score_difference"] = mean_differences
    return comparisons


def plot_pairwise_heatmap(
    comparisons: pd.DataFrame,
    method_order: list[str],
    metric: str,
    fontsize: int,
    show_values: bool,
    p_value_bins: tuple[float, ...],
    difference_limit: Optional[float],
    difference_statistic: Literal["median", "mean"] = "median",
    *,
    compact: bool = False,
    show_density_change: bool = False,
    show_oof_suffix: bool = True,
) -> plt.Figure:
    bins = np.asarray(p_value_bins, dtype=float)
    if (
        bins.ndim != 1 or len(bins) < 2 or bins[0] != 0 or bins[-1] != 1
        or not np.all(np.diff(bins) > 0)
    ):
        raise ValueError("p_value_bins must be strictly increasing edges from 0 to 1.")
    if difference_limit is not None and (
        not np.isfinite(difference_limit) or difference_limit <= 0
    ):
        raise ValueError(f"{difference_statistic}_diff_limit must be positive and finite.")

    p_values = pd.DataFrame(np.nan, index=method_order, columns=method_order)
    effects = pd.DataFrame(np.nan, index=method_order, columns=method_order)
    for method in method_order:
        effects.loc[method, method] = 0
    columns = [
        "method_a", "method_b", f"{difference_statistic}_paired_score_difference",
        "holm_adjusted_p_value",
    ]
    pairs = comparisons[columns].itertuples(index=False, name=None)
    for method_a, method_b, difference, p_value in pairs:
        p_values.loc[method_b, method_a] = p_value
        effects.loc[method_a, method_b] = difference
        effects.loc[method_b, method_a] = 0.0 if difference == 0 else -difference

    if show_density_change:
        # A row's density relative to a column's uses NLL_column minus NLL_row.
        with np.errstate(over="ignore"):
            effects = 100 * np.expm1(-effects)
        effects = effects.where(np.isfinite(effects)).mask(effects.eq(0), 0.0)

    max_difference = float(np.nanmax(np.abs(effects.to_numpy())))
    if difference_limit is None:
        maximum = max_difference or 1.0
        locator = MaxNLocator(nbins=4, symmetric=True)
        difference_limit = float(locator.tick_values(-maximum, maximum)[-1])

    if compact:
        # Match the model plots' tile width while leaving room for the labels.
        panel_size = max(1.84, 0.46 * len(method_order))
        figsize = (2 * panel_size + 3.8, panel_size + 0.72)
    else:
        panel_size = max(4.2, 0.60 * len(method_order))
        figsize = (2 * panel_size + 2.8, panel_size + 2.0)
    fig, (p_ax, effect_ax) = plt.subplots(
        1, 2, figsize=figsize, layout="constrained",
        gridspec_kw={"wspace": 0.11} if compact else None,
    )
    tick_size = max(7, min(fontsize - 2, 10 if compact else 11))
    heatmap_options = {
        "square": True,
        "linewidths": 1.0,
        "linecolor": "white",
        "annot": show_values,
        "annot_kws": {"fontsize": min(tick_size, 6.5 if compact else 7)},
        "xticklabels": method_order,
        "yticklabels": method_order,
    }
    colorbar_options = {
        "shrink": 0.72 if compact else 0.58,
        "aspect": 22 if compact else 29,
        "fraction": 0.025,
        "pad": 0.025,
    }

    p_palette = ListedColormap(sns.color_palette("Purples_r", len(bins) - 1))
    p_colorbar_ax = None
    if compact and len(method_order) > 1:
        # Leave half a tile between the last colored tile and the bar.
        colorbar_height = colorbar_options["shrink"]
        p_colorbar_ax = p_ax.inset_axes([
            1 - 0.5 / len(method_order),
            (1 - colorbar_height) / 2,
            colorbar_height / colorbar_options["aspect"],
            colorbar_height,
        ])
    sns.heatmap(
        p_values,
        mask=np.triu(np.ones(p_values.shape, dtype=bool)),
        cmap=p_palette,
        norm=BoundaryNorm(bins, p_palette.N, clip=True),
        vmin=0,
        vmax=1,
        cbar_ax=p_colorbar_ax,
        fmt=".2g",
        cbar_kws={
            **colorbar_options,
            "pad": 0.01 if compact else colorbar_options["pad"],
            "ticks": (bins[:-1] + bins[1:]) / 2,
            "spacing": "uniform",
        },
        ax=p_ax,
        **heatmap_options,
    )
    p_colorbar = p_ax.collections[0].colorbar
    p_colorbar.set_ticklabels(
        [f"<{bins[1]:g}"] + [f"{low:g}–{high:g}" for low, high in zip(bins[1:-1], bins[2:])]
    )
    sns.heatmap(
        effects,
        cmap="RdBu_r",
        center=0,
        vmin=-difference_limit,
        vmax=difference_limit,
        fmt=".2g",
        cbar_kws={
            **colorbar_options,
            "ticks": np.linspace(-difference_limit, difference_limit, 5),
            "extend": "both" if max_difference > difference_limit else "neither",
        },
        ax=effect_ax,
        **heatmap_options,
    )
    if show_density_change:
        effect_label = "Density change (%)"
    else:
        metric_label = (
            "Kendall’s W" if metric == "kendalls_w" else METRIC_LABELS.get(metric, metric)
        )
        if show_oof_suffix and metric.lower().startswith("oof_"):
            metric_label = f"{metric_label} (OOF)"
        effect_label = f"{difference_statistic.title()} Δ{metric_label}"

    for ax, label in ((p_ax, "Holm-adjusted p-value"), (effect_ax, effect_label)):
        ax.set_xticklabels(method_order, rotation=45, ha="right", rotation_mode="anchor")
        ax.set_yticklabels(method_order, rotation=0)
        ax.tick_params(axis="both", labelsize=tick_size, length=0, pad=5)
        colorbar = ax.collections[0].colorbar
        colorbar.set_label(label, fontsize=tick_size, fontweight="bold")
        colorbar.ax.tick_params(labelsize=tick_size)
        colorbar.ax.minorticks_off()
    return fig
