import json
from itertools import combinations
from pathlib import Path
from typing import List, Optional, Any, Dict, Literal, Mapping
import os 
import re
import sys

# visualization imports
# import cmcrameri.cm as cmc
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.collections import PolyCollection
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import Bbox

import numpy as np
import pandas as pd
import seaborn as sns

#statistics imports
# import krippendorff
import pingouin as pg
from scipy.stats import kendalltau
from scipy.stats import t as student_t
from sklearn.metrics import auc
from scipy.stats import wilcoxon

#docs
from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH

# internal imports
from visualization_setting import (
    EXCLUDED_ANALYSIS_TARGET,
    FEATURE_STABILITY_COLUMNS,
    GNN_MODELS,
    MODEL_DISPLAY_NAMES,
    MODEL_TYPE_COLORS,
    TREE_MODELS,
    apply_vertical_bar_gradients,
    display_model_name as _display_model_name,
    filter_analysis_targets,
    filter_selection as _filter_selection,
    is_feature_stability_metric as _is_feature_stability_metric,
    is_tree_model as _is_tree_model,
    load_analysis_results,
    metric_higher_is_better as _metric_higher_is_better,
    model_config_label as _model_config_label,
    model_config_sort_key as _model_config_sort_key,
    model_type_color as _model_type_color,
    selection_values as _selection_values,
    ensure_long_path,
    save_img_path,
    set_plot_style,
)

set_plot_style()

HERE = Path(__file__).resolve().parent

# DATASETS = HERE.parent.parent / "datasets" / "Validation datasets"
RESULTS = HERE.parent.parent / "results"
MASTER_DATA = RESULTS / "master_performance_data"
TRAINING = HERE.parent / "training"
if str(TRAINING) not in sys.path:
    sys.path.insert(0, str(TRAINING))


def _numeric_feature_value(value: Any) -> float:
    if value is None:
        return np.nan

    if isinstance(value, (int, float, np.integer, np.floating)):
        return float(value)

    try:
        values = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        return np.nan

    if values.size == 0:
        return np.nan

    finite_values = values[~np.isnan(values)]
    return float(np.mean(finite_values)) if finite_values.size else np.nan


def _feature_records_dataframe(
    feature_records: Any,
    fill_missing_value: Optional[float] = None,
) -> pd.DataFrame:
    source_index = None
    if feature_records is None:
        records = []
    elif isinstance(feature_records, pd.DataFrame):
        source_index = feature_records.index
        records = feature_records.to_dict(orient="records")
    elif isinstance(feature_records, dict):
        records = [feature_records]
    else:
        records = [
            record for record in feature_records if isinstance(record, dict)
        ]

    normalized_records = [
        {
            feature: _numeric_feature_value(value)
            for feature, value in record.items()
        }
        for record in records
    ]
    df_feature = pd.DataFrame.from_records(normalized_records)
    if source_index is not None:
        df_feature.index = source_index

    df_feature = df_feature.dropna(axis=1, how="all")
    if fill_missing_value is not None:
        df_feature = df_feature.fillna(fill_missing_value)

    return df_feature


def _validate_tolerance_percent(tolerance_percent: Optional[float]) -> Optional[float]:
    if tolerance_percent is None:
        return None

    try:
        tolerance_percent = float(tolerance_percent)
    except (TypeError, ValueError) as exc:
        raise ValueError("tolerance must be a number between 0 and 100 percent.") from exc

    if not np.isfinite(tolerance_percent) or not 0 <= tolerance_percent <= 100:
        raise ValueError("tolerance must be a number between 0 and 100 percent.")
    return tolerance_percent


def _tolerance_rank_row(
    row: pd.Series,
    tolerance_fraction: float,
    tolerance_mode: str,
) -> pd.Series:
    """Rank one run after grouping features whose full span is within tolerance."""
    values = pd.to_numeric(row, errors="coerce").astype(float)

    if tolerance_mode == "tree_normalized":
        if (values < 0).any():
            raise ValueError(
                "Tree feature importances must be non-negative when tolerance is used."
            )
    elif tolerance_mode == "gp_normalized":
        if (values <= 0).any():
            raise ValueError(
                "GP lengthscales must be positive when tolerance is used."
            )
    else:
        raise ValueError(
            "tolerance_mode must be either 'tree_normalized' or 'gp_normalized'."
        )

    total_value = values.sum()
    comparison_values = (
        values / total_value
        if total_value > 0
        else pd.Series(0.0, index=values.index)
    )

    ordered = comparison_values.sort_values(ascending=False, kind="mergesort")
    groups = []
    current_group = []
    group_min = None
    group_max = None

    for feature, value in ordered.items():
        value = float(value)
        if not current_group:
            current_group = [feature]
            group_min = value
            group_max = value
            continue

        candidate_min = min(group_min, value)
        candidate_max = max(group_max, value)
        within_tolerance = candidate_max - candidate_min <= tolerance_fraction

        if within_tolerance:
            current_group.append(feature)
            group_min = candidate_min
            group_max = candidate_max
        else:
            groups.append(current_group)
            current_group = [feature]
            group_min = value
            group_max = value

    if current_group:
        groups.append(current_group)

    ranks = pd.Series(index=row.index, dtype=float)
    first_rank = 1
    for group in groups:
        last_rank = first_rank + len(group) - 1
        ranks.loc[group] = (first_rank + last_rank) / 2.0
        first_rank = last_rank + 1
    return ranks


def _p_statistics_similarity_matrix(
    df_input: pd.DataFrame,
    tolerance_mode: str,
    p_threshold: float = 0.05,
) -> np.ndarray:
    """Return pairwise non-significance decisions from paired t-tests."""
    values = df_input.to_numpy(dtype=float)
    if tolerance_mode == "tree_normalized":
        if (values < 0).any():
            raise ValueError(
                "Tree feature importances must be non-negative when p-statistics "
                "ties are used."
            )
        row_totals = values.sum(axis=1, keepdims=True)
        comparison_values = np.divide(
            values,
            row_totals,
            out=np.zeros_like(values),
            where=row_totals > 0,
        )
    elif tolerance_mode == "gp_normalized":
        if (values <= 0).any():
            raise ValueError(
                "GP lengthscales must be positive when p-statistics ties are used."
            )
        comparison_values = np.log(values)
    else:
        raise ValueError(
            "tolerance_mode must be either 'tree_normalized' or 'gp_normalized'."
        )

    n_runs = comparison_values.shape[0]
    means = comparison_values.mean(axis=0)
    mean_differences = means[:, None] - means[None, :]
    covariance = np.atleast_2d(
        np.cov(comparison_values, rowvar=False, ddof=1)
    )
    variances = np.diag(covariance)
    difference_variances = (
        variances[:, None] + variances[None, :] - 2.0 * covariance
    )
    difference_variances = np.maximum(difference_variances, 0.0)
    standard_errors = np.sqrt(difference_variances / n_runs)

    p_values = np.zeros_like(mean_differences, dtype=float)
    has_standard_error = standard_errors > np.finfo(float).eps
    t_statistics = np.zeros_like(mean_differences, dtype=float)
    np.divide(
        np.abs(mean_differences),
        standard_errors,
        out=t_statistics,
        where=has_standard_error,
    )
    p_values[has_standard_error] = 2.0 * student_t.sf(
        t_statistics[has_standard_error],
        df=n_runs - 1,
    )
    no_detectable_difference = np.isclose(
        mean_differences,
        0.0,
        rtol=1e-12,
        atol=1e-15,
    )
    p_values[~has_standard_error & no_detectable_difference] = 1.0
    np.fill_diagonal(p_values, 1.0)
    return p_values >= p_threshold


def _p_statistics_rank_row(
    row: pd.Series,
    tolerance_mode: str,
    similarity_matrix: np.ndarray,
) -> pd.Series:
    """Rank one run, tying only mutually non-significant feature groups."""
    values = pd.to_numeric(row, errors="coerce").to_numpy(dtype=float)
    if tolerance_mode == "tree_normalized":
        total_importance = values.sum()
        comparison_values = (
            values / total_importance
            if total_importance > 0
            else np.zeros_like(values)
        )
    elif tolerance_mode == "gp_normalized":
        comparison_values = values
    else:
        raise ValueError(
            "tolerance_mode must be either 'tree_normalized' or 'gp_normalized'."
        )

    ordered_positions = np.argsort(-comparison_values, kind="stable")
    groups = []
    current_group = []
    for position in ordered_positions:
        position = int(position)
        if not current_group or similarity_matrix[position, current_group].all():
            current_group.append(position)
        else:
            groups.append(current_group)
            current_group = [position]
    if current_group:
        groups.append(current_group)

    ranks = np.empty(len(row), dtype=float)
    first_rank = 1
    for group in groups:
        last_rank = first_rank + len(group) - 1
        ranks[group] = (first_rank + last_rank) / 2.0
        first_rank = last_rank + 1
    return pd.Series(ranks, index=row.index)


def _top_n_feature_scores_per_run(
    feature_records: Any,
    top_n: int,
    higher_is_more_important: bool,
) -> pd.DataFrame:
    """Keep each run's own top-n features and tie the remainder at the bottom."""
    df_input = _feature_records_dataframe(feature_records)
    df_input = df_input.dropna(axis=1, how="any")
    if not isinstance(top_n, (int, np.integer)) or top_n < 2:
        raise ValueError("top_n must be an integer of at least 2.")

    values = df_input.to_numpy(dtype=float)
    importance_scores = values if higher_is_more_important else -values
    n_features = importance_scores.shape[1]
    if top_n >= n_features:
        return pd.DataFrame(
            importance_scores,
            index=df_input.index,
            columns=df_input.columns,
        )

    truncated_scores = np.empty_like(importance_scores)
    for run_idx, run_scores in enumerate(importance_scores):
        selected_positions = np.argsort(
            -run_scores,
            kind="stable",
        )[:top_n]
        bottom_score = np.nextafter(np.min(run_scores), -np.inf)
        truncated_scores[run_idx, :] = bottom_score
        truncated_scores[run_idx, selected_positions] = run_scores[
            selected_positions
        ]

    return pd.DataFrame(
        truncated_scores,
        index=df_input.index,
        columns=df_input.columns,
    )


def kendalls_w(
    df_input,
    tie_corrected=True,
    fill_missing_value: Optional[float] = None,
    tolerance_percent: Optional[float] = None,
    tolerance_mode: Optional[str] = None,
    p_statistics: bool = False,
    p_threshold: float = 0.05,
):
    """
    Kendall's W for agreement across raters (rows) on items (columns).
    If tie_corrected=True, applies the standard tie correction.
    ``df_input`` can be a DataFrame or a list of fold-level feature dictionaries.
    Missing feature values are left as NaN by default; incomplete feature
    columns are excluded before computing W because Kendall's W needs every
    rater to rank the same items.

    When ``tolerance_percent`` is provided, practically equal values are tied
    before W is calculated. Both ``tree_normalized`` and ``gp_normalized``
    divide each run's values by their sum, then use
    ``max(normalized) - min(normalized) <= tolerance / 100``.
    With ``p_statistics=True``, paired t-tests across runs replace the numeric
    tolerance: pairs with ``p >= p_threshold`` are eligible to be tied.
    """
    tolerance_percent = _validate_tolerance_percent(tolerance_percent)
    if tolerance_percent is not None and p_statistics:
        raise ValueError(
            "Use either tolerance_percent or p_statistics, not both."
        )
    if not 0 < p_threshold < 1:
        raise ValueError("p_threshold must be between 0 and 1.")
    if tolerance_percent is not None and tolerance_mode not in {
        "tree_normalized",
        "gp_normalized",
    }:
        raise ValueError(
            "A valid tolerance_mode is required when tolerance_percent is provided."
        )
    if p_statistics and tolerance_mode not in {
        "tree_normalized",
        "gp_normalized",
    }:
        raise ValueError(
            "A valid tolerance_mode is required when p_statistics is enabled."
        )

    df_input = _feature_records_dataframe(df_input, fill_missing_value=fill_missing_value)
    if fill_missing_value is None:
        df_input = df_input.dropna(axis=1, how="any")

    m = len(df_input)          # raters / folds
    n = len(df_input.columns)  # items / features

    if m < 2 or n < 2:
        return {
            "m (Runs)": m,
            "n (Features)": n,
            "Kendall's W": np.nan,
            "Chi-square": np.nan,
            "Degrees of Freedom": max(n - 1, 0),
            "Tie Corrected": tie_corrected
        }

    # Rank each row. With a tolerance, complete-span groups ensure every pair
    # inside a tie group satisfies the requested similarity criterion.
    if p_statistics:
        similarity_matrix = _p_statistics_similarity_matrix(
            df_input,
            tolerance_mode,
            p_threshold=p_threshold,
        )
        ranks = pd.DataFrame(
            [
                _p_statistics_rank_row(row, tolerance_mode, similarity_matrix)
                for _, row in df_input.iterrows()
            ],
            index=df_input.index,
            columns=df_input.columns,
        )
    elif tolerance_percent is None:
        ranks = df_input.rank(axis=1, ascending=False, method="average")
    else:
        tolerance_fraction = tolerance_percent / 100.0
        ranks = pd.DataFrame(
            [
                _tolerance_rank_row(row, tolerance_fraction, tolerance_mode)
                for _, row in df_input.iterrows()
            ],
            index=df_input.index,
            columns=df_input.columns,
        )

    # Sum of ranks for each feature
    R = ranks.sum(axis=0)
    R_bar = m * (n + 1) / 2.0

    # S term
    S = np.sum((R - R_bar) ** 2)

    if not tie_corrected:
        # Classic denominator
        S_max = (m**2 * (n**3 - n)) / 12.0
        W = S / S_max if S_max != 0 else np.nan
        chi_sq = m * (n - 1) * W
        df_chi = n - 1
        return {
            "m (Runs)": m,
            "n (Features)": n,
            "Kendall's W": W,
            "Chi-square": chi_sq,
            "Degrees of Freedom": df_chi,
            "Tie Corrected": False
        }

    # -------- Tie corrected version --------
    T_total = 0
    for _, row in ranks.iterrows():
        counts = row.value_counts()
        ties = counts[counts > 1]
        if len(ties) > 0:
            T_total += np.sum(ties**3 - ties)

    denom = (m**2 * (n**3 - n)) - (m * T_total)
    W = (12 * S) / denom if denom != 0 else np.nan

    chi_sq = m * (n - 1) * W
    df_chi = n - 1

    return {
        "m (Runs)": m,
        "n (Features)": n,
        "Kendall's W": W,
        "Chi-square": chi_sq,
        "Degrees of Freedom": df_chi,
        "Tie Corrected": True,
        "Total Tie Correction Term (Σ(t^3−t))": T_total
    }



def get_scores(data: Dict, metric: List[str]):
    special = {"rmse", "r2", "mae"}

    return {
        score: (
            f"{round(data[f'{score}_avg'], 2)} ± {round(data[f'{score}_stdev'], 2)}"
            if score.lower() in special
            else f"{int(round(data[score]))}"
        )
        for score in metric
    }


def create_word_table_table(rows_data, folder_path, file_name="results_gp_table.docx"):
    document = Document()

    rows = len(rows_data) + 3
    cols = 9   # <-- 9 columns now (Combination + 2 models × 3 metrics)
    table = document.add_table(rows=rows, cols=cols)
    table.style = "Table Grid"

    # ---------------- HEADER LEVEL 1 ----------------
    h = table.rows[0].cells
    h[0].text = "Combination"
    h[3].text = "GPyro HMC"
    h[6].text = "GPyTorch MAP"

    h[0].merge(h[2])   # Combination spans Count/FP/Mixing
    h[3].merge(h[5])   # GPyro HMC spans RMSE / R² / runtime
    h[6].merge(h[8])   # GPyTorch MAP spans RMSE / R² / runtime

    # ---------------- HEADER LEVEL 2 ----------------
    h2 = table.rows[1].cells
    h2[0].text = "Kernel"
    h2[3].text = "RMSE"
    h2[4].text = "R²"
    h2[5].text = "Run time (sec)"
    h2[6].text = "RMSE"
    h2[7].text = "R²"
    h2[8].text = "Run time (sec)"
    h2[0].merge(h2[1])

    # ---------------- HEADER LEVEL 3 ----------------
    h3 = table.rows[2].cells
    h3[0].text = "Count"
    h3[1].text = "FP"
    h3[2].text = "Mixing method"

    # ---- VERTICAL MERGES ----
    table.rows[1].cells[2].merge(table.rows[2].cells[2])
    for i in range(3, 9):
        table.rows[1].cells[i].merge(table.rows[2].cells[i])

    # ---------------- DATA ROWS ----------------
    r = 3
    for row in rows_data:
        cells = table.rows[r].cells
        for c, v in enumerate(row):
            cells[c].text = str(v)
        r += 1

    # ---------------- STYLING ----------------
    for row in table.rows:
        for cell in row.cells:
            for p in cell.paragraphs:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                for run in p.runs:
                    run.font.size = Pt(10)

    os.makedirs(folder_path, exist_ok=True)
    document.save(folder_path / file_name)
    print(f"Saved Word table → {file_name}")



PLS_Ranks = pd.DataFrame([{
                "Xn": 1,
                "Mw (g/mol)": 2,
                "Concentration (mg/ml)": 3,
                "Temperature SANS/SLS/DLS/SEC (K)": 4,
                "polymer dD": 5,
                "solvent dD": 6,
                "polymer dP": 7,
                "solvent dP": 8,
                "polymer dH": 9,
                "solvent dH": 10,
                "fp": 11,
                "PDI": 12
            }], 
            index=["expert_rank"]
            )

BMS_Ranks = pd.DataFrame([{
                "HOMO_D (eV)": 1,
                "LUMO_A (eV)": 2,
                "Eg_D (eV)": 3,
                "Eg_A (eV)": 4,
                "Ehl_D (eV)": 5,
                "Ehl_A (eV)": 6,
                "HOMO_A (eV)": 7,
                "LUMO_D (eV)": 8,
                "fp_Donor": 9,
                "fp_Acceptor": 10,
                "D:A ratio (m/m)": 11,
                "temperature of thermal annealing": 12,
                "solvent additive conc. (% v/v)": 13,
                "HTL energy level (eV)": 14,
                "ETL energy level (eV)": 15
            }],
            index=["expert_rank"]
            )

PAPER = {
    "Robust Learning from Literature Data_Model Generalizability and Uncertainty for Predicting Conjugated Polymer Solution Conformation": {
        "target": ["target_log Rg (nm)"],
        "expert_impt": PLS_Ranks,
        "n_datapoints":[256]
    },
    "Beyond molecular structure_ critically assessing machine learning for designing organic photovoltaic materials and devices": {
        "target": ["target_calculated PCE (%)"],
        "expert_impt": BMS_Ranks,
        "n_datapoints":[558]
    },
    "Machine Learning for Polymer Design to Enhance Pervaporation-Based Organic Recovery": {
        "target": ["target_log (Separation factor)", "target_log (Total flux)"],
        "expert_impt": None,
        "n_datapoints": [2311,2283]
    },
    "Machine Learning-Enabled Prediction and High-Throughput Screening of Polymer Membranes for Pervaporation Separation": {
        "target": ["target_log (Separation factor)", "target_log (Total flux)"],
        "expert_impt": None,
        "n_datapoints": [681,681]
    },
    "Understanding and Designing a High-Performance Ultrafiltration Membrane Using Machine Learning": {
        "target": [
            "target_flux decline ratio (%)",
            "target_flux recovery ratio (%)",
            "target_irreversible fouling ratio(%)",
            "target_organic compound removal (%)",
            "target_reversible fouling ratio (%)",
            "target_water permeability (LMH/bar)"
        ],
        "expert_impt": None,
        "n_datapoints": [318,318,318,318,318,318]
    },
    "Miniaturization of Popular Reactions from the Medicinal Chemists Toolbox for Ultrahigh_Throughput Experimentation": {
        "target": ["target_Approx Conv (%)"],
        "expert_impt": None,
        "n_datapoints": [768]
    },
}



fp_sk_kernels = ["TanimotoMatern32", "TanimotoMatern52", "TanimotoRBF", "Tanimoto"]
fp_bit_kernels = ["Matern32", "Matern52", "RBF"]
count_kernels    = ["Matern32", "Matern52", "RBF"]
LEGACY_MIXING_METHODS = ["sum", "product", "averageProduct"]
FP_MIXING_METHODS = LEGACY_MIXING_METHODS + [
    "(count:+)x(fp:x)",
    "(count:+)x(fp:+)",
    "(count:x)+(fp:x)",
]
MGK_MIXING_METHODS = LEGACY_MIXING_METHODS + [
    "(count:+)x(graph:x)",
    "(count:+)x(graph:+)",
    "(count:x)+(graph:x)",
]
# Public/default ordering used by plotting and filtering functions.  File
# discovery uses the model-specific lists above so that ``fp`` method names are
# never substituted into MGK filenames (and vice versa).
mixing_methods = list(dict.fromkeys(FP_MIXING_METHODS + MGK_MIXING_METHODS))
HYBRIDIZATION_METHOD_COLORS = {
    "sum": "#2A9C9D",
    "product": "#C77B7B",
    "averageProduct": "#EDC525",
    "(count:+)x(fp:x)": "#5B8FF9",
    "(count:+)x(graph:x)": "#5B8FF9",
    "(count:+)x(fp:+)": "#5B8FF9",
    "(count:+)x(graph:+)": "#61DDAA",
    "(count:x)+(fp:x)": "#F6BD16",
    "(count:x)+(graph:x)": "#F6BD16",
}
mixing_labels = {
    "sum": "ΣC + ΣF",
    "product": "ΠC × ΠF",
    "averageProduct": "Av(C) × F",
    "(count:+)x(fp:x)": "ΣC × ΠF",
    "(count:+)x(graph:x)": "ΣC × G",
    "(count:+)x(fp:+)": "ΣC × ΣF",
    "(count:+)x(graph:+)": "ΣC × ΣG",
    "(count:x)+(fp:x)": "ΠC + ΠF",
    "(count:x)+(graph:x)": "ΠC + G",
}
INDIVIDUAL_MODEL_COLORS = {
    "RF": "#174C85",
    "XGBR": "#5482B3",
    "NGB": "#94AFCC",
    "GP-MAP (Bitwise)": "#D88F8F",
    "GP-MAP (SK)": "#E03B3B",
    "GP-HMC (SK)": "#7E1919",
    "MGK": "#CB6D01",
}

MODEL_COMPARISON_KERNEL_TRIPLES = {
    # "MGK": ("Graph", "Matern32", "(count:+)x(graph:x)"),
    "GP-MAP": [
        ("Matern32", "Matern32", "(count:x)+(fp:x)"),
        ("TanimotoMatern32", "Matern32", "(count:x)+(fp:x)"),
    ],
    "GP-HMC": [
        ("Matern32", "Matern32", "(count:x)+(fp:x)"),
        ("TanimotoMatern32", "Matern32", "(count:x)+(fp:x)"),
    ],
}

FEATURE_STABILITY_MODEL_METRICS = {
    "RF": "SHAP",
    "XGBR": "SHAP",
    "NGB": "SHAP",
    "GPytorchMAP": "lengthscale",
    "GpyroHMC": "lengthscale",
    # "GNN-GP": "GP-SHAP",
    # "GNN-GP-SN": "GP-SHAP",
    # "GNN-MLP": "IG",
    "MLP-GP": "GP-SHAP",
    "MLP-SNGP": "GP-SHAP",
}

MODELS = ["RF", "XGBR", "NGB", "GpyroHMC", "GPytorchMAP", "MGK"]
DEFAULT_PAIRWISE_P_VALUE_BINS = (0.0, 0.05, 0.10, 0.50, 0.70, 1.0)

label_conversion_source = {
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


def _feature_kendalls_w(
    records: Any,
    tolerance_percent: Optional[float] = None,
    tolerance_mode: Optional[str] = None,
    p_statistics: bool = False,
) -> Optional[float]:
    if records is None or (
        isinstance(records, pd.DataFrame) and records.empty
    ):
        return None
    if not isinstance(records, pd.DataFrame) and not records:
        return None

    value = kendalls_w(
        records,
        tolerance_percent=tolerance_percent,
        tolerance_mode=tolerance_mode,
        p_statistics=p_statistics,
    )["Kendall's W"]
    return None if pd.isna(value) else value


def add_legend_box(
    indices, legend, color="grey", linestyle="dashed", alpha=1.0, linewidth=1.5, pad=5
):
    # Utilitary function to add a box in the legend of a figure.
    fig = legend.figure
    renderer = fig.canvas.get_renderer()

    texts = legend.get_texts()
    handles = legend.legend_handles

    text_boxes = [texts[i].get_window_extent(renderer) for i in indices]
    handle_boxes = [handles[i].get_window_extent(renderer) for i in indices]

    all_boxes = text_boxes + handle_boxes

    if not all_boxes:
        return

    full_box = Bbox.union(all_boxes).padded(pad)

    trans = fig.transFigure.inverted()
    full_box_fig = trans.transform_bbox(full_box)

    rect = patches.Rectangle(
        (full_box_fig.x0, full_box_fig.y0),
        full_box_fig.width,
        full_box_fig.height,
        transform=fig.transFigure,
        facecolor="none",
        edgecolor=color,
        linestyle=linestyle,
        linewidth=linewidth,
        alpha=alpha,
        zorder=5,
    )
    fig.patches.append(rect)


def _coerce_score_list(value: Any) -> Optional[List[Any]]:
    if isinstance(value, list):
        return value
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, str):
        try:
            parsed = json.loads(value)
        except json.JSONDecodeError:
            return None
        return parsed if isinstance(parsed, list) else None
    return None


def _kernel_label(row: pd.Series, include_model: bool = False) -> str:
    model = _display_model_name(row["model"])
    if pd.isna(row["fp kernel"]) and pd.isna(row["count kernel"]):
        return model

    label = f"{row['fp kernel']}-{row['count kernel']}_{row['mixing method']}"
    return f"{model}: {label}" if include_model else label


def run_topsis(
    df: pd.DataFrame,
    criteria_weights: Any,
    criteria_types: Any,
) -> pd.Series:
    criteria_weights = np.asarray(criteria_weights, dtype=float)
    criteria_types = np.asarray(criteria_types, dtype=int)

    norm_df = df / (np.sqrt((df**2).sum(axis=0)) + 1e-12)
    weighted_df = norm_df * criteria_weights

    ideal_pos = np.where(
        criteria_types == 1,
        weighted_df.max(axis=0),
        weighted_df.min(axis=0),
    )
    ideal_neg = np.where(
        criteria_types == 1,
        weighted_df.min(axis=0),
        weighted_df.max(axis=0),
    )

    dist_pos = np.sqrt(((weighted_df - ideal_pos) ** 2).sum(axis=1))
    dist_neg = np.sqrt(((weighted_df - ideal_neg) ** 2).sum(axis=1))

    closeness = dist_neg / (dist_pos + dist_neg + 1e-12)
    return pd.Series(closeness, index=df.index, name="TOPSIS_Score")


def _mixing_method_label(value: Any) -> str:
    value = str(value)
    return mixing_labels.get(value, mixing_labels.get(value.lower(), value))


def _hybridization_comparison_label(
    mixing_method: Any,
    fp_kernel: Any,
) -> str:
    """Return an FP- or Graph-specific hybridization display label."""
    label = _mixing_method_label(mixing_method)
    if str(fp_kernel).strip().lower() == "graph":
        return (
            label.replace("Av(C) × F", "ΣC × G")
            .replace("ΣF", "G")
            .replace("ΠF", "G")
        )
    return (
        label.replace("Av(C) × F", "ΣC × FP")
        .replace("ΣF", "FP")
        .replace("ΠF", "FP")
    )


def _expand_master_scores_for_profile(
    df: pd.DataFrame,
    metric: str,
    model: Any,
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    tree_feature_importance: str = "MDI",
    tolerance_percent: Optional[float] = None,
    p_statistics: bool = False,
    top_n_by_task: Optional[Dict[tuple, int]] = None,
) -> pd.DataFrame:
    rows = []
    selected_models = _selection_values(model)
    model_df = _filter_selection(
        filter_analysis_targets(df), "model", selected_models
    )
    model_df = _filter_selection(model_df, "fp kernel", fp_kernels, keep_missing=True)
    model_df = _filter_selection(model_df, "count kernel", count_kernels, keep_missing=True)
    model_df = _filter_selection(model_df, "mixing method", mixing_methods, keep_missing=True)
    include_model = selected_models is None or len(selected_models) > 1
    feature_stability_metric = _is_feature_stability_metric(metric)
    tolerance_percent = _validate_tolerance_percent(tolerance_percent)

    if feature_stability_metric:
        tree_stability_col = _tree_feature_stability_column(tree_feature_importance)
        recompute_with_ties = tolerance_percent is not None or p_statistics
        use_sk_feature_count = top_n_by_task is not None
        if recompute_with_ties and use_sk_feature_count:
            raise ValueError(
                "Top-n feature selection cannot be combined with tolerance ties."
            )

        if not recompute_with_ties and not use_sk_feature_count:
            required_columns = {"lengthscale_kendalls_w"}
            if model_df["model"].apply(_is_tree_model).any():
                required_columns.add(tree_stability_col)
        else:
            required_columns = set()
            for _, feature_row in model_df.iterrows():
                score_column = _feature_stability_column_for_model(
                    feature_row["model"],
                    tree_feature_importance,
                )
                if recompute_with_ties or _uses_sk_feature_count(feature_row):
                    required_columns.add(
                        score_column.removesuffix("_kendalls_w")
                    )
                else:
                    required_columns.add(score_column)
        missing_columns = required_columns.difference(df.columns)
        if missing_columns:
            raise ValueError(
                "df is missing required columns: "
                + ", ".join(sorted(missing_columns))
            )
        use_seed_fold_scores = False
        score_col = None
    else:
        score_col = f"{metric}_seed_fold_scores"
        use_seed_fold_scores = True
        if score_col not in df.columns and metric in df.columns:
            score_col = metric
            use_seed_fold_scores = False
        if score_col not in df.columns:
            raise ValueError(f"Missing required column: {score_col}")

    for _, row in model_df.iterrows():
        feature_stability_source = None
        tree_feature_source = None
        if feature_stability_metric:
            score_col = _feature_stability_column_for_model(
                row["model"],
                tree_feature_importance,
            )
            if use_sk_feature_count and not _uses_sk_feature_count(row):
                # SK GP already contains exactly its own feature-lengthscale
                # set; MGK and other non-bitwise models also stay unchanged.
                scores = [row[score_col]]
            elif use_sk_feature_count:
                if _is_tree_model(row["model"]):
                    feature_data_col = score_col.removesuffix("_kendalls_w")
                    higher_is_more_important = True
                else:
                    feature_data_col = "lengthscale"
                    higher_is_more_important = False
                top_n = top_n_by_task.get((row["paper"], row["target"]))
                if top_n is None:
                    continue
                per_run_top_n_scores = _top_n_feature_scores_per_run(
                    row[feature_data_col],
                    top_n,
                    higher_is_more_important=higher_is_more_important,
                )
                scores = [
                    _feature_kendalls_w(per_run_top_n_scores)
                ]
            elif recompute_with_ties:
                if _is_tree_model(row["model"]):
                    feature_data_col = score_col.removesuffix("_kendalls_w")
                    tolerance_mode = "tree_normalized"
                else:
                    feature_data_col = "lengthscale"
                    tolerance_mode = "gp_normalized"
                scores = [
                    _feature_kendalls_w(
                        row[feature_data_col],
                        tolerance_percent=tolerance_percent,
                        tolerance_mode=tolerance_mode,
                        p_statistics=p_statistics,
                    )
                ]
            else:
                scores = [row[score_col]]
            feature_stability_source = _feature_stability_source_label(score_col)
            tree_feature_source = _feature_stability_source_label(
                _tree_feature_stability_column(tree_feature_importance)
            )
        elif use_seed_fold_scores:
            scores = _coerce_score_list(row[score_col])
            if scores is None:
                continue
        else:
            scores = [row[score_col]]

        dataset = row["paper"]
        target = row["target"]
        kernel = _kernel_label(row, include_model=include_model)
        for repeat_idx, score in enumerate(scores):
            try:
                score = float(score)
            except (TypeError, ValueError):
                continue
            if np.isnan(score):
                continue
            row_data = {
                "dataset": dataset,
                "target": target,
                "repeat": repeat_idx,
                "kernel": kernel,
                "model": row["model"],
                "fp kernel": row["fp kernel"],
                "count kernel": row["count kernel"],
                "mixing method": row["mixing method"],
                metric: score,
            }
            if feature_stability_metric:
                row_data["feature stability source"] = feature_stability_source
                row_data["tree feature importance"] = tree_feature_source
            rows.append(row_data)

    return pd.DataFrame(rows)



def _is_sk_gp_row(row: pd.Series) -> bool:
    """Return whether a results row is a similarity-kernel GP."""
    return (
        not _is_tree_model(row["model"])
        and "tanimoto" in str(row["fp kernel"]).lower()
    )


def _uses_sk_feature_count(row: pd.Series) -> bool:
    """Top-rank tree models and bitwise GPs, but leave SK GPs unchanged."""
    if _is_tree_model(row["model"]):
        return True
    fp_kernel = row["fp kernel"]
    return (
        "GP" in str(row["model"]).upper()
        and pd.notna(fp_kernel)
        and str(fp_kernel).lower() != "graph"
        and not _is_sk_gp_row(row)
    )


def _model_group_sort_rank(model: Any) -> int:
    model_name = str(model)
    model_upper = model_name.upper()
    if _is_tree_model(model_name):
        return 0
    if model_name == "MGK" or "GP" in model_upper:
        return 1
    if model_name in GNN_MODELS or any(token in model_upper for token in GNN_MODELS):
        return 2
    return 3


def _model_order_sort_key(model: Any, model_order: Optional[Dict[str, int]] = None) -> tuple:
    model_name = str(model)
    model_rank = len(model_order) if model_order is not None else 0
    if model_order is not None:
        model_rank = model_order.get(model_name.lower(), model_rank)
    return (_model_group_sort_rank(model_name), model_rank, model_name)


def _tree_feature_stability_column(tree_feature_importance: str) -> str:
    aliases = {
        "mdi": "feature_importance_MDI_kendalls_w",
        "model": "feature_importance_MDI_kendalls_w",
        "model_importance": "feature_importance_MDI_kendalls_w",
        "feature_importance_mdi": "feature_importance_MDI_kendalls_w",
        "feature_importance_mdi_kendalls_w": "feature_importance_MDI_kendalls_w",
        "shap": "feature_importance_SHAP_kendalls_w",
        "feature_importance_shap": "feature_importance_SHAP_kendalls_w",
        "feature_importance_shap_kendalls_w": "feature_importance_SHAP_kendalls_w",
    }
    key = str(tree_feature_importance).strip().lower()
    if key not in aliases:
        raise ValueError("tree_feature_importance must be either 'MDI' or 'SHAP'.")
    return aliases[key]


def _feature_stability_source_label(column: str) -> str:
    labels = {
        "lengthscale_kendalls_w": "Lengthscale",
        "feature_importance_MDI_kendalls_w": "MDI",
        "feature_importance_SHAP_kendalls_w": "SHAP",
        "feature_importance_GP_SHAP_kendalls_w": "GP-SHAP",
        "feature_importance_IG_kendalls_w": "IG",
        "feature_importance_EG_kendalls_w": "EG",
    }
    return labels.get(column, column)


def _feature_importance_stability_metric_column(metric: Any) -> str:
    """Resolve a friendly feature-stability metric name to its data column."""
    aliases = {
        "lengthscale": "lengthscale_kendalls_w",
        "lengthscalekendallsw": "lengthscale_kendalls_w",
        "mdi": "feature_importance_MDI_kendalls_w",
        "featureimportancemdikendallsw": "feature_importance_MDI_kendalls_w",
        "shap": "feature_importance_SHAP_kendalls_w",
        "featureimportanceshapkendallsw": "feature_importance_SHAP_kendalls_w",
        "gpshap": "feature_importance_GP_SHAP_kendalls_w",
        "featureimportancegpshapkendallsw": (
            "feature_importance_GP_SHAP_kendalls_w"
        ),
        "ig": "feature_importance_IG_kendalls_w",
        "integratedgradients": "feature_importance_IG_kendalls_w",
        "featureimportanceigkendallsw": "feature_importance_IG_kendalls_w",
        "eg": "feature_importance_EG_kendalls_w",
        "expectedgradients": "feature_importance_EG_kendalls_w",
        "featureimportanceegkendallsw": "feature_importance_EG_kendalls_w",
    }
    key = re.sub(r"[^a-z0-9]+", "", str(metric).strip().lower())
    if key not in aliases:
        raise ValueError(
            "Feature-importance stability metric must be one of: "
            "lengthscale, MDI, SHAP, GP-SHAP, IG, or EG."
        )
    return aliases[key]


def _feature_stability_column_for_model(
    model: Any,
    tree_feature_importance: str,
) -> str:
    if _is_tree_model(model):
        return _tree_feature_stability_column(tree_feature_importance)
    return "lengthscale_kendalls_w"


def _filter_metric_selection(
    df: pd.DataFrame,
    metric: Any,
    column: str = "metric",
) -> pd.DataFrame:
    selected = _selection_values(metric)
    if selected is None or column not in df.columns:
        return df

    selected_lower = {str(value).strip().lower() for value in selected}
    column_values = df[column].astype(str).str.strip().str.lower()
    mask = column_values.isin(selected_lower)
    if any(_is_feature_stability_metric(value) for value in selected):
        mask = mask | df[column].map(_is_feature_stability_metric)
    return df[mask].copy()


def _kernel_triple_values(kernel_triples: Any) -> Optional[List[tuple]]:
    if kernel_triples is None:
        return None
    if (
        isinstance(kernel_triples, tuple)
        and len(kernel_triples) == 3
        and not any(isinstance(value, (list, tuple)) for value in kernel_triples)
    ):
        return [kernel_triples]

    triples = list(kernel_triples)
    for triple in triples:
        if not isinstance(triple, (list, tuple)) or len(triple) != 3:
            raise ValueError(
                "kernel_triples must be a triple or a list of "
                "(fp_kernel, count_kernel, mixing_method) triples."
            )
    return triples


def _filter_kernel_triples(
    df: pd.DataFrame,
    kernel_triples: Any,
    keep_missing: bool = True,
) -> pd.DataFrame:
    """Select analysis targets and global or model-specific kernel configurations.

    ``kernel_triples`` may be one triple, a list of triples, or a mapping from
    raw/display model names to separate triple selections. With a mapping,
    kernel-bearing models absent from the mapping are excluded. When
    ``keep_missing=True``, kernel-free model rows are retained.
    """
    df = filter_analysis_targets(df)
    if isinstance(kernel_triples, Mapping):
        if "model" not in df.columns:
            raise ValueError(
                "df must contain a 'model' column when kernel_triples is "
                "specified by model."
            )

        selected_by_model = {}
        for model_name, model_triples in kernel_triples.items():
            model_key = str(model_name).strip().lower()
            if model_key in selected_by_model:
                raise ValueError(
                    f"Duplicate model key in kernel_triples: {model_name!r}."
                )
            triples = _kernel_triple_values(model_triples)
            if triples is None:
                raise ValueError(
                    "Each model in kernel_triples must map to a triple or a "
                    "list of triples."
                )
            selected_by_model[model_key] = {
                (str(fp).lower(), str(count).lower(), str(mix).lower())
                for fp, count, mix in triples
            }

        row_triples = pd.Series(
            list(
                zip(
                    df["fp kernel"].astype(str).str.lower(),
                    df["count kernel"].astype(str).str.lower(),
                    df["mixing method"].astype(str).str.lower(),
                )
            ),
            index=df.index,
        )
        raw_model_keys = df["model"].astype(str).str.strip().str.lower()
        display_model_keys = (
            df["model"]
            .map(_display_model_name)
            .astype(str)
            .str.strip()
            .str.lower()
        )
        mask = pd.Series(False, index=df.index)
        for model_key, selected_triples in selected_by_model.items():
            model_mask = raw_model_keys.eq(model_key) | display_model_keys.eq(
                model_key
            )
            mask |= model_mask & row_triples.isin(selected_triples)

        if keep_missing:
            mask |= (
                df["fp kernel"].isna()
                & df["count kernel"].isna()
                & df["mixing method"].isna()
            )
        return df[mask].copy()

    triples = _kernel_triple_values(kernel_triples)
    if triples is None:
        return df

    selected = {
        (str(fp).lower(), str(count).lower(), str(mix).lower())
        for fp, count, mix in triples
    }
    row_triples = zip(
        df["fp kernel"].astype(str).str.lower(),
        df["count kernel"].astype(str).str.lower(),
        df["mixing method"].astype(str).str.lower(),
    )
    mask = pd.Series(
        [row_triple in selected for row_triple in row_triples],
        index=df.index,
    )
    if keep_missing:
        mask = mask | (
            df["fp kernel"].isna()
            & df["count kernel"].isna()
            & df["mixing method"].isna()
        )
    return df[mask].copy()


def _infer_top_n_by_task(
    df: pd.DataFrame,
    kernel_triples: Any = None,
) -> Dict[tuple, int]:
    """Count complete feature lengthscales in the selected SK for each task."""
    if "lengthscale" not in df.columns:
        raise ValueError("df is missing required column: lengthscale")

    selected_reference_df = _filter_kernel_triples(
        df,
        kernel_triples,
        keep_missing=False,
    )
    selected_reference_df = selected_reference_df[
        selected_reference_df["fp kernel"]
        .astype(str)
        .str.contains("tanimoto", case=False, na=False)
    ]

    if selected_reference_df.empty:
        raise ValueError(
            "Top-n stability requires a selected SK kernel to supply n."
        )

    feature_counts_by_task = {}
    for _, row in selected_reference_df.iterrows():
        records_df = _feature_records_dataframe(row["lengthscale"])
        records_df = records_df.dropna(axis=1, how="any")
        n_features = len(records_df.columns)
        if n_features < 2:
            continue
        task = (row["paper"], row["target"])
        feature_counts_by_task.setdefault(task, set()).add(n_features)

    if not feature_counts_by_task:
        raise ValueError(
            "No usable SK lengthscale records were found to determine top n."
        )

    ambiguous_tasks = {
        task: counts
        for task, counts in feature_counts_by_task.items()
        if len(counts) > 1
    }
    if ambiguous_tasks:
        raise ValueError(
            "Selected SK kernels have different feature-lengthscale counts for "
            "the same task; select one SK feature dimensionality for top-n "
            "stability."
        )

    return {
        task: next(iter(counts))
        for task, counts in feature_counts_by_task.items()
    }


def _select_runtime_metric_by_model(
    df: pd.DataFrame,
    metric: str,
    model: Any,
    runtime_devices: Any,
    runtime_folds: int = 1,
    runtime_unit: str = "seconds",
) -> tuple[pd.DataFrame, str, Optional[Dict[str, str]]]:
    """Build one runtime column using a CPU/GPU choice for each model."""
    if not isinstance(runtime_folds, int) or runtime_folds < 1:
        raise ValueError("runtime_folds must be a positive integer.")
    seconds_per_unit = {"seconds": 1, "minutes": 60}.get(runtime_unit)
    if seconds_per_unit is None:
        raise ValueError("runtime_unit must be 'seconds' or 'minutes'.")
    runtime_divisor = runtime_folds * seconds_per_unit
    runtime_metric_names = {
        "running time",
        "running time (cpu)",
        "running time (gpu)",
    }

    if runtime_devices is None:
        if runtime_divisor == 1:
            return df, metric, None
        if str(metric).strip().lower() not in runtime_metric_names:
            option = "runtime_unit" if runtime_unit == "minutes" else "runtime_folds"
            raise ValueError(f"{option} can only be used with a running-time metric.")
        if metric not in df.columns:
            raise ValueError(f"Missing required column: {metric}")
        runtime_df = df.copy()
        runtime_df[metric] = (
            pd.to_numeric(runtime_df[metric], errors="coerce") / runtime_divisor
        )
        return runtime_df, metric, None

    selected_models = _selection_values(model)
    if selected_models is None:
        raise ValueError(
            "model must be specified when runtime_devices is provided."
        )

    if isinstance(runtime_devices, str):
        selected_devices = [runtime_devices] * len(selected_models)
    else:
        selected_devices = list(runtime_devices)
    if len(selected_devices) != len(selected_models):
        raise ValueError(
            "runtime_devices must contain one CPU/GPU entry for each model "
            f"({len(selected_models)} expected, {len(selected_devices)} received)."
        )

    runtime_device_map = {}
    for model_name, device in zip(selected_models, selected_devices):
        normalized_device = str(device).strip().upper()
        if normalized_device not in {"CPU", "GPU"}:
            raise ValueError(
                "runtime_devices entries must be either 'CPU' or 'GPU'."
            )
        model_key = str(model_name).lower()
        if (
            model_key in runtime_device_map
            and runtime_device_map[model_key] != normalized_device
        ):
            raise ValueError(
                f"Model {model_name!r} has conflicting runtime device selections."
            )
        runtime_device_map[model_key] = normalized_device

    if str(metric).strip().lower() not in runtime_metric_names:
        raise ValueError(
            "runtime_devices can only be used with a running-time metric."
        )

    required_runtime_columns = {
        f"Running time ({device})" for device in runtime_device_map.values()
    }
    missing_columns = required_runtime_columns.difference(df.columns)
    if missing_columns:
        raise ValueError(
            "df is missing required runtime columns: "
            + ", ".join(sorted(missing_columns))
        )

    runtime_df = df.copy()
    device_by_row = (
        runtime_df["model"].astype(str).str.lower().map(runtime_device_map)
    )
    metric = "Running time"
    runtime_df[metric] = np.nan
    for device in sorted(set(runtime_device_map.values())):
        device_mask = device_by_row.eq(device)
        runtime_df.loc[device_mask, metric] = pd.to_numeric(
            runtime_df.loc[device_mask, f"Running time ({device})"],
            errors="coerce",
        ) / runtime_divisor

    return runtime_df, metric, runtime_device_map


def plot_model_distribution_comparison(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    kernel_triples: Any = None,
    include_kernel_config: bool = True,
    dataset_as_experiment_points: bool = False,
    figsize: tuple = (9, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Model",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 35,
    y_lim: Optional[tuple] = None,
    log_y: bool = False,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
    runtime_devices: Any = None,
    average_over_tasks: bool = False,
    runtime_folds: int = 1,
    *,
    exclude_rf_conversion_outliers: bool = False,
) -> pd.DataFrame:
    """
    Make a box plot of a metric score for selected models/kernels.

    Score metrics use ``<metric>_seed_fold_scores``. Scalar columns such as
    ``Running time (CPU)`` are plotted directly across dataset/model rows.
    For a mixed CPU/GPU runtime plot, pass one entry in ``runtime_devices``
    for each entry in ``model``. For example, ``["CPU", "CPU", "GPU"]``
    selects the runtime column independently for each model. In that case,
    ``metric`` may be ``"Running time"``, ``"Running time (CPU)```, or
    ``"Running time (GPU)``; the per-model selection takes precedence.
    Set ``runtime_folds`` to the number of cross-validation folds represented
    by each stored runtime to plot average runtime per fold.
    For GP models, pass ``kernel_triples`` as one triple, a list of
    ``(fp_kernel, count_kernel, mixing_method)`` triples, or a dictionary
    mapping each model name to its own triple selection.
    Set ``average_over_tasks=True`` to give every dataset/target task equal
    weight and print the resulting mean for each displayed model
    configuration. This does not change the distributional plot.
    Set ``log_y=True`` to show the y-axis on a log scale.
    Set ``exclude_rf_conversion_outliers=True`` with ``metric="OOF_nll"``
    to omit the two RF conversion predictions from seed 42, fold 3.
    The saved filename then ends in ``_excluded_highest`` before its extension.
    """
    if exclude_rf_conversion_outliers:
        if metric != "OOF_nll":
            raise ValueError("exclude_rf_conversion_outliers requires metric='OOF_nll'.")
        df = _exclude_rf_conversion_nll_outliers(df)

    df, metric, runtime_device_map = _select_runtime_metric_by_model(
        df,
        metric,
        model,
        runtime_devices,
        runtime_folds,
    )

    df = _filter_kernel_triples(df, kernel_triples, keep_missing=True)
    is_scalar_metric = metric in df.columns and f"{metric}_seed_fold_scores" not in df.columns
    plot_df = _expand_master_scores_for_profile(
        df,
        metric=metric,
        model=model,
    )
    if plot_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} "
            f"with kernel_triples={kernel_triples}."
        )

    x_col = "model configuration"
    plot_df[x_col] = plot_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )
    if runtime_device_map is not None:
        plot_df["runtime device"] = (
            plot_df["model"].astype(str).str.lower().map(runtime_device_map)
        )

    selected_models = _selection_values(model) or MODELS
    model_order = {
        str(model_name).lower(): idx
        for idx, model_name in enumerate(selected_models)
    }
    config_order = plot_df[
        [x_col, "model", "fp kernel", "count kernel", "mixing method"]
    ].drop_duplicates(subset=[x_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: _model_config_sort_key(row, model_order),
        axis=1,
    )
    order = config_order.sort_values("sort_key", kind="mergesort")[x_col].tolist()

    if average_over_tasks:
        task_group_cols = ["dataset", "target", x_col, "model"]
        summary_group_cols = [x_col, "model"]
        if runtime_device_map is not None:
            task_group_cols.append("runtime device")
            summary_group_cols.append("runtime device")
        average_df = (
            plot_df.groupby(task_group_cols, dropna=False, as_index=False)[metric]
            .mean()
            .groupby(summary_group_cols, dropna=False, as_index=False)[metric]
            .mean()
        )
        print(f"Average {metric.lower()} across all tasks:")
        average_lookup = average_df.set_index(x_col)[metric]
        unit = " s" if metric.lower().startswith("running time") else ""
        for label in order:
            print(f"  {label}: {average_lookup.loc[label]:.3f}{unit}")

    if dataset_as_experiment_points:
        group_cols = [
            "dataset",
            "target",
            x_col,
            "model",
            "fp kernel",
            "count kernel",
            "mixing method",
        ]
        plot_df = (
            plot_df.groupby(group_cols, dropna=False, as_index=False)[metric]
            .mean()
            .copy()
        )

    violin_palette = {
        label: _model_type_color(plot_df.loc[plot_df[x_col] == label, "model"].iloc[0])
        for label in order
    }
    fig, ax = plt.subplots(figsize=figsize)
    positions = list(range(len(order)))
    sns.violinplot(
        data=plot_df,
        x=x_col,
        y=metric,
        hue=x_col,
        order=order,
        hue_order=order,
        ax=ax,
        width=0.65,
        palette=violin_palette,
        inner_kws=dict(box_width=10, whis_width=2, color=".4",solid_capstyle="round"),
        cut=0,
        linewidth=1,
        dodge=False,
        legend=False,
    )
    for collection in ax.collections:
        if not isinstance(collection, PolyCollection):
            continue
        for path in collection.get_paths():
            vertices = path.vertices
            if len(vertices) == 0:
                continue
            center = min(positions, key=lambda pos: abs(pos - np.median(vertices[:, 0])))
            vertices[:, 0] = np.maximum(vertices[:, 0], center)
    for line in ax.lines:
        x_data = np.asarray(line.get_xdata(), dtype=float)
        if len(x_data) == 0:
            continue
        center = min(positions, key=lambda pos: abs(pos - np.mean(x_data)))
        line.set_xdata(np.maximum(x_data, center))

    # if show_points:
    #     sns.stripplot(
    #         data=plot_df,
    #         x=x_col,
    #         y=metric,
    #         order=order,
    #         ax=ax,
    #         color="black",
    #         size=3,
    #         alpha=point_alpha,
    #         jitter=0.22,
    #     )
    #     for collection in ax.collections:
    #         if isinstance(collection, PolyCollection) or not hasattr(collection, "get_offsets"):
    #             continue
    #         offsets = collection.get_offsets()
    #         if len(offsets) == 0:
    #             continue
    #         for offset in offsets:
    #             center = min(positions, key=lambda pos: abs(pos - offset[0]))
    #             offset[0] = max(offset[0], center)
    #         collection.set_offsets(offsets)

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label or metric.capitalize(), fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize-2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(
        order,
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    if log_y:
        positive_values = pd.to_numeric(plot_df[metric], errors="coerce")
        if (positive_values.dropna() <= 0).any():
            raise ValueError("log_y=True requires all plotted values to be positive.")
        ax.set_yscale("log")

    if y_lim is not None:
        ax.set_ylim(*y_lim)
    elif log_y:
        ax.set_ylim(bottom=pd.to_numeric(plot_df[metric], errors="coerce").min() * 0.8)
    elif is_scalar_metric:
        ax.set_ylim(bottom=0)
    else:
        ax.set_ylim(0, 1.05)
    plt.tight_layout()

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            file_name = f"{model_name}_{metric}_boxplot.png"
        if exclude_rf_conversion_outliers:
            file_path = Path(file_name)
            file_name = file_path.with_stem(f"{file_path.stem}_excluded_highest")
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

    return plot_df


def plot_model_feature_importance_stability_comparison(
    df: pd.DataFrame,
    model: Any = None,
    kernel_triples: Any = None,
    tree_feature_importance: str = "MDI",
    include_kernel_config: bool = True,
    dataset_as_experiment_points: bool = False,
    figsize: tuple = (9, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Model",
    y_label: str = "Kendall's W (feature stability)",
    x_tick_rotation: int = 35,
    y_lim: Optional[tuple] = (0, 1.05),
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
    *,
    model_importance_metrics: Optional[Mapping[str, str]] = None,
) -> pd.DataFrame:
    """Plot half-violin distributions of Kendall's W by model configuration.

    ``model_importance_metrics`` selects the models and the stability metric
    for each, as in :func:`plot_model_feature_importance_stability_profile_comparison`.
    With no mapping, GP-style models use lengthscale stability and tree models
    use ``tree_feature_importance`` (MDI or SHAP).
    Set ``dataset_as_experiment_points=True`` to use one value per dataset,
    target, and model configuration, as in the mean and SD comparison.
    """
    resolved_metrics = {}
    tree_stability_col = None
    if model_importance_metrics is None:
        tree_stability_col = _tree_feature_stability_column(tree_feature_importance)
    else:
        df, resolved_metrics = _prepare_model_feature_importance_stability_data(
            df,
            model_importance_metrics,
        )
        model = list(resolved_metrics)

    required_columns = {
        "paper",
        "target",
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
        "lengthscale_kendalls_w",
    }
    missing_columns = required_columns.difference(df.columns)
    if missing_columns:
        raise ValueError(
            "df is missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    filtered_df = _filter_kernel_triples(df, kernel_triples, keep_missing=True)
    filtered_df = _filter_selection(filtered_df, "model", model)
    if (
        tree_stability_col is not None
        and tree_stability_col not in df.columns
        and filtered_df["model"].apply(_is_tree_model).any()
    ):
        raise ValueError(f"df is missing required column: {tree_stability_col}")

    rows = []
    for _, row in filtered_df.iterrows():
        stability_col = (
            tree_stability_col
            if tree_stability_col is not None and _is_tree_model(row["model"])
            else "lengthscale_kendalls_w"
        )
        try:
            stability_value = float(row[stability_col])
        except (TypeError, ValueError):
            continue
        if np.isnan(stability_value):
            continue

        source_col = resolved_metrics.get(row["model"], stability_col)
        rows.append({
            "dataset": row["paper"],
            "target": row["target"],
            "model": row["model"],
            "fp kernel": row["fp kernel"],
            "count kernel": row["count kernel"],
            "mixing method": row["mixing method"],
            "feature stability source": _feature_stability_source_label(source_col),
            "feature stability": stability_value,
        })

    plot_df = pd.DataFrame(rows)
    if plot_df.empty:
        raise ValueError(
            "No feature-importance stability values found for "
            f"model={model} and kernel_triples={kernel_triples}."
        )

    x_col = "model configuration"
    plot_df[x_col] = plot_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )

    if dataset_as_experiment_points:
        group_cols = [
            "dataset",
            "target",
            x_col,
            "model",
            "fp kernel",
            "count kernel",
            "mixing method",
            "feature stability source",
        ]
        plot_df = (
            plot_df.groupby(group_cols, dropna=False, as_index=False)["feature stability"]
            .mean()
            .copy()
        )

    selected_models = _selection_values(model) or MODELS
    model_order = {str(model_name).lower(): idx for idx, model_name in enumerate(selected_models)}
    config_order = plot_df[
        [x_col, "model", "fp kernel", "count kernel", "mixing method"]
    ].drop_duplicates(subset=[x_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: _model_config_sort_key(row, model_order),
        axis=1,
    )
    order = config_order.sort_values("sort_key", kind="mergesort")[x_col].tolist()
    violin_palette = {
        label: _model_type_color(plot_df.loc[plot_df[x_col] == label, "model"].iloc[0])
        for label in order
    }

    fig, ax = plt.subplots(figsize=figsize)
    sns.violinplot(
        data=plot_df,
        x=x_col,
        y="feature stability",
        hue=x_col,
        order=order,
        hue_order=order,
        ax=ax,
        width=0.65,
        palette=violin_palette,
        inner_kws=dict(box_width=10, whis_width=2, color=".65", solid_capstyle="round"),
        cut=0,
        linewidth=1,
        dodge=False,
        legend=False,
    )
    positions = list(range(len(order)))
    for collection in ax.collections:
        if not isinstance(collection, PolyCollection):
            continue
        for path in collection.get_paths():
            vertices = path.vertices
            if len(vertices) == 0:
                continue
            center = min(positions, key=lambda pos: abs(pos - np.median(vertices[:, 0])))
            vertices[:, 0] = np.maximum(vertices[:, 0], center)
    for line in ax.lines:
        x_data = np.asarray(line.get_xdata(), dtype=float)
        if len(x_data) == 0:
            continue
        center = min(positions, key=lambda pos: abs(pos - np.mean(x_data)))
        line.set_xdata(np.maximum(x_data, center))

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(
        order,
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    if y_lim is not None:
        ax.set_ylim(*y_lim)
    plt.tight_layout()

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            if tree_stability_col is not None:
                tree_source = _feature_stability_source_label(tree_stability_col).lower()
                model_name = f"{model_name}_{tree_source}"
            file_name = f"{model_name}_feature_stability_comparison.png"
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

    return plot_df


def _safe_filename_component(value: Any) -> str:
    value = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("._")
    return value or "model"


def _pairwise_feature_difference_percentages(
    values: pd.Series,
    difference_mode: str,
    pair_indices: tuple[np.ndarray, np.ndarray],
) -> np.ndarray:
    values = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    left_indices, right_indices = pair_indices

    if difference_mode in {"tree_normalized", "gp_normalized"}:
        if difference_mode == "tree_normalized" and (values < 0).any():
            raise ValueError(
                "Tree feature importances must be non-negative when pairwise "
                "differences are plotted."
            )
        if difference_mode == "gp_normalized" and (values <= 0).any():
            raise ValueError(
                "GP lengthscales must be positive when pairwise differences "
                "are plotted."
            )
        total_value = values.sum()
        normalized_values = (
            values / total_value
            if total_value > 0
            else np.zeros_like(values)
        )
        return (
            np.abs(
                normalized_values[left_indices]
                - normalized_values[right_indices]
            )
            * 100.0
        )

    raise ValueError(
        "difference_mode must be either 'tree_normalized' or 'gp_normalized'."
    )


def plot_feature_importance_difference_distribution(
    df: pd.DataFrame,
    model: Any = None,
    kernel_triples: Any = None,
    tree_feature_importance: str = "MDI",
    include_kernel_config: bool = True,
    kind: str = "ecdf",
    bins: int = 100,
    max_pairs_per_run: Optional[int] = 10_000,
    max_ecdf_points: int = 10_000,
    random_state: Optional[int] = 0,
    reference_tolerances: Any = None,
    figsize: tuple = (7, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Pairwise feature-importance difference (%)",
    y_label: Optional[str] = None,
    x_lim: Optional[tuple] = None,
    log_x: bool = False,
    log_linthresh: float = 1e-4,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
) -> None:
    """
    Plot pairwise feature-importance difference distributions by model.

    Differences use the same definitions as percentage-tolerance ranking.
    For both tree and GP runs, values are normalized to sum to one and the
    plotted difference is ``100 * |normalized_i - normalized_j|``.

    Pairwise differences are calculated independently inside every seed/fold
    run and then pooled for each displayed model configuration. By default, a
    reproducible sample of at most 10,000 feature pairs per run is plotted to
    control memory use; pass ``max_pairs_per_run=None`` to use every pair.
    ``kind`` may be ``"ecdf"`` or ``"histogram"``. Separate figures are saved
    with each model/configuration name when ``file_name`` is omitted.
    Set ``log_x=True`` to use a symmetric-log x-axis; its small linear region
    preserves zero differences, which a standard logarithmic axis cannot show.
    """
    kind = str(kind).strip().lower()
    if kind not in {"ecdf", "histogram"}:
        raise ValueError("kind must be either 'ecdf' or 'histogram'.")
    if not isinstance(bins, int) or bins < 1:
        raise ValueError("bins must be a positive integer.")
    if max_pairs_per_run is not None and (
        not isinstance(max_pairs_per_run, int) or max_pairs_per_run < 1
    ):
        raise ValueError("max_pairs_per_run must be a positive integer or None.")
    if not isinstance(max_ecdf_points, int) or max_ecdf_points < 2:
        raise ValueError("max_ecdf_points must be an integer of at least 2.")
    if not np.isfinite(log_linthresh) or log_linthresh <= 0:
        raise ValueError("log_linthresh must be a positive number.")

    if reference_tolerances is None:
        tolerance_lines = []
    elif np.isscalar(reference_tolerances):
        tolerance_lines = [float(reference_tolerances)]
    else:
        tolerance_lines = [float(value) for value in reference_tolerances]
    if any(not np.isfinite(value) or value < 0 for value in tolerance_lines):
        raise ValueError("reference_tolerances must contain non-negative numbers.")

    tree_stability_col = _tree_feature_stability_column(tree_feature_importance)
    tree_feature_col = tree_stability_col.removesuffix("_kendalls_w")
    required_columns = {
        "paper",
        "target",
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
    }
    missing_columns = required_columns.difference(df.columns)
    if missing_columns:
        raise ValueError(
            "df is missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    filtered_df = _filter_kernel_triples(df, kernel_triples, keep_missing=True)
    filtered_df = _filter_selection(filtered_df, "model", model)
    if filtered_df.empty:
        raise ValueError(
            f"No rows found for model={model} and kernel_triples={kernel_triples}."
        )

    required_feature_columns = set()
    if filtered_df["model"].apply(_is_tree_model).any():
        required_feature_columns.add(tree_feature_col)
    if (~filtered_df["model"].apply(_is_tree_model)).any():
        required_feature_columns.add("lengthscale")
    missing_feature_columns = required_feature_columns.difference(df.columns)
    if missing_feature_columns:
        raise ValueError(
            "df is missing required feature columns: "
            + ", ".join(sorted(missing_feature_columns))
        )

    config_col = "model configuration"
    filtered_df = filtered_df.copy()
    filtered_df[config_col] = filtered_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )
    configurations = filtered_df[config_col].drop_duplicates().tolist()
    if file_name is not None and len(configurations) > 1:
        raise ValueError(
            "file_name can only be provided when one model configuration is plotted. "
            "Omit it to create an automatically named file for each configuration."
        )

    rng = np.random.default_rng(random_state)
    pair_indices_cache = {}
    plotted_any = False

    for configuration in configurations:
        config_df = filtered_df[filtered_df[config_col] == configuration]
        raw_model = str(config_df["model"].iloc[0])
        is_tree = _is_tree_model(raw_model)
        feature_col = tree_feature_col if is_tree else "lengthscale"
        difference_mode = (
            "tree_normalized" if is_tree else "gp_normalized"
        )
        difference_source = (
            _feature_stability_source_label(tree_stability_col)
            if is_tree
            else "Lengthscale"
        )

        sampled_differences = []
        for _, row in config_df.iterrows():
            records_df = _feature_records_dataframe(row[feature_col])
            records_df = records_df.dropna(axis=1, how="any")
            n_features = len(records_df.columns)
            if n_features < 2:
                continue

            if n_features not in pair_indices_cache:
                pair_indices_cache[n_features] = np.triu_indices(n_features, k=1)
            all_pair_indices = pair_indices_cache[n_features]
            n_pairs = len(all_pair_indices[0])

            for _, run_values in records_df.iterrows():
                if max_pairs_per_run is not None and n_pairs > max_pairs_per_run:
                    selected_positions = rng.choice(
                        n_pairs,
                        size=max_pairs_per_run,
                        replace=False,
                    )
                    pair_indices = (
                        all_pair_indices[0][selected_positions],
                        all_pair_indices[1][selected_positions],
                    )
                else:
                    pair_indices = all_pair_indices

                differences = _pairwise_feature_difference_percentages(
                    run_values,
                    difference_mode,
                    pair_indices,
                )
                differences = differences[np.isfinite(differences)]
                if len(differences) == 0:
                    continue
                sampled_differences.append(differences)

        if not sampled_differences:
            continue
        plotted_any = True

        # Pairwise differences are magnitudes; enforce non-negativity before
        # plotting even if upstream floating-point calculations introduce a
        # tiny signed value.
        difference_values = np.abs(np.concatenate(sampled_differences))
        sorted_values = np.sort(difference_values)
        color = INDIVIDUAL_MODEL_COLORS.get(
            configuration,
            INDIVIDUAL_MODEL_COLORS.get(raw_model, _model_type_color(raw_model)),
        )

        fig, ax = plt.subplots(figsize=figsize)
        if kind == "ecdf":
            if len(sorted_values) > max_ecdf_points:
                plot_indices = np.linspace(
                    0,
                    len(sorted_values) - 1,
                    max_ecdf_points,
                    dtype=int,
                )
                x_values = sorted_values[plot_indices]
                y_values = 100.0 * (plot_indices + 1) / len(sorted_values)
            else:
                x_values = sorted_values
                y_values = 100.0 * (
                    np.arange(1, len(sorted_values) + 1) / len(sorted_values)
                )
            ax.plot(x_values, y_values, color=color, linewidth=2.2)
            effective_y_label = y_label or "Cumulative feature pairs (%)"
        else:
            sns.histplot(
                difference_values,
                bins=bins,
                stat="percent",
                color=color,
                alpha=0.72,
                edgecolor="white",
                linewidth=0.4,
                ax=ax,
            )
            effective_y_label = y_label or "Feature pairs per bin (%)"

        tolerance_colors = sns.color_palette(
            "colorblind",
            n_colors=len(tolerance_lines),
        )
        for tolerance_value, tolerance_color in zip(
            tolerance_lines,
            tolerance_colors,
        ):
            ax.axvline(
                tolerance_value,
                color=tolerance_color,
                linestyle="--",
                linewidth=1.2,
                alpha=0.9,
                label=f"Tolerance = {tolerance_value:g}%",
            )
        if tolerance_lines:
            ax.legend(fontsize=fontsize - 2, frameon=False)

        plot_title = configuration if title is None else title
        if title is not None and len(configurations) > 1:
            plot_title = f"{title}: {configuration}"
        ax.set_title(plot_title, fontsize=fontsize + 2)
        ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
        ax.set_ylabel(effective_y_label, fontsize=fontsize, fontweight="bold")
        ax.tick_params(axis="both", labelsize=fontsize - 2)
        if log_x:
            ax.set_xscale("symlog", linthresh=log_linthresh)
        if x_lim is not None:
            ax.set_xlim(*x_lim)
        if kind == "ecdf":
            ax.set_ylim(0, 100.5)
        plt.tight_layout()

        if save_dir is not None:
            save_path = ensure_long_path(Path(save_dir))
            os.makedirs(save_path, exist_ok=True)
            output_name = file_name
            if output_name is None:
                output_name = (
                    f"{_safe_filename_component(configuration)}_"
                    f"{difference_source.lower()}_"
                    "feature_importance_difference_distribution.png"
                )
            fig.savefig(
                ensure_long_path(save_path / output_name),
                bbox_inches="tight",
                format="png",
                dpi=900 if high_quality else 100,
            )

        if show:
            plt.show()
        else:
            plt.close(fig)

    if not plotted_any:
        raise ValueError(
            "No pairwise feature-importance differences could be calculated for "
            f"model={model} and kernel_triples={kernel_triples}."
        )


def plot_hybridization_method_distribution_comparison(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    dataset_as_experiment_points: bool = False,
    figsize: tuple = (6, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Hybridization method",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 0,
    y_lim: Optional[tuple] = None,
    log_y: bool = False,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
) -> pd.DataFrame:
    """
    Make a violin plot comparing GP kernel hybridization methods.

    Hybridization is stored in ``result_df`` as ``mixing method``. Score
    metrics use ``<metric>_seed_fold_scores`` when available; scalar columns
    such as ``Running time (CPU)`` are plotted directly. Use ``fp_kernels`` and
    ``count_kernels`` to compare methods within a kernel family, or
    ``kernel_triples`` to select exact ``(fp, count, mixing)`` combinations.
    """
    df = _filter_kernel_triples(df, kernel_triples, keep_missing=False)
    is_scalar_metric = metric in df.columns and f"{metric}_seed_fold_scores" not in df.columns
    plot_df = _expand_master_scores_for_profile(
        df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
    )
    plot_df = plot_df.dropna(subset=["mixing method"]).copy()
    if plot_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} with "
            f"fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
            f"mixing_methods={mixing_methods}, and kernel_triples={kernel_triples}."
        )

    plot_df["hybridization method"] = plot_df["mixing method"].map(_mixing_method_label)
    selected_models = _selection_values(model)
    include_model = selected_models is None or len(selected_models) > 1
    x_col = "model hybridization method" if include_model else "hybridization method"
    if include_model:
        plot_df[x_col] = (
            plot_df["model"].map(_display_model_name)
            + "\n"
            + plot_df["hybridization method"].astype(str)
        )

    if dataset_as_experiment_points:
        group_cols = [
            "dataset",
            "target",
            x_col,
            "hybridization method",
            "model",
            "mixing method",
        ]
        group_cols = list(dict.fromkeys(group_cols))
        plot_df = (
            plot_df.groupby(group_cols, dropna=False, as_index=False)[metric]
            .mean()
            .copy()
        )

    selected_mixes = _selection_values(mixing_methods) or globals()["mixing_methods"]
    selected_models = selected_models or plot_df["model"].drop_duplicates().tolist()
    method_order = {str(method).lower(): idx for idx, method in enumerate(selected_mixes)}
    model_order = {str(model_name).lower(): idx for idx, model_name in enumerate(selected_models)}

    config_order = plot_df[[x_col, "model", "mixing method"]].drop_duplicates(subset=[x_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: (
            *_model_order_sort_key(row["model"], model_order),
            method_order.get(str(row["mixing method"]).lower(), len(method_order)),
            str(row["mixing method"]),
        ),
        axis=1,
    )
    config_order = config_order.sort_values("sort_key", kind="mergesort")
    order = config_order[x_col].tolist()
    order.extend(label for label in plot_df[x_col].drop_duplicates() if label not in order)

    fallback_colors = sns.color_palette("Set2", n_colors=max(len(order), 1))
    violin_palette = {}
    for idx, (_, row) in enumerate(config_order.iterrows()):
        method = str(row["mixing method"])
        violin_palette[row[x_col]] = HYBRIDIZATION_METHOD_COLORS.get(
            method,
            fallback_colors[idx % len(fallback_colors)],
        )

    fig, ax = plt.subplots(figsize=figsize)
    sns.violinplot(
        data=plot_df,
        x=x_col,
        y=metric,
        hue=x_col,
        order=order,
        hue_order=order,
        ax=ax,
        width=0.65,
        palette=violin_palette,
        inner_kws=dict(box_width=10, whis_width=2, color=".65", solid_capstyle="round"),
        cut=0,
        linewidth=1,
        dodge=False,
        legend=False,
    )
    positions = list(range(len(order)))
    for collection in ax.collections:
        if not isinstance(collection, PolyCollection):
            continue
        for path in collection.get_paths():
            vertices = path.vertices
            if len(vertices) == 0:
                continue
            center = min(positions, key=lambda pos: abs(pos - np.median(vertices[:, 0])))
            vertices[:, 0] = np.maximum(vertices[:, 0], center)
    for line in ax.lines:
        x_data = np.asarray(line.get_xdata(), dtype=float)
        if len(x_data) == 0:
            continue
        center = min(positions, key=lambda pos: abs(pos - np.mean(x_data)))
        line.set_xdata(np.maximum(x_data, center))

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label or metric.capitalize(), fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(
        order,
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    if log_y:
        positive_values = pd.to_numeric(plot_df[metric], errors="coerce")
        if (positive_values.dropna() <= 0).any():
            raise ValueError("log_y=True requires all plotted values to be positive.")
        ax.set_yscale("log")

    if y_lim is not None:
        ax.set_ylim(*y_lim)
    elif log_y:
        ax.set_ylim(bottom=pd.to_numeric(plot_df[metric], errors="coerce").min() * 0.8)
    elif metric == "r2":
        ax.set_ylim(0, 1.05)
    elif is_scalar_metric or not _metric_higher_is_better(metric):
        ax.set_ylim(bottom=0)
    plt.tight_layout()

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            file_name = f"{model_name}_{metric}_hybridization_method_comparison.png"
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

    return plot_df


def _profile_auc_from_master_data(
    df: pd.DataFrame,
    metric: str,
    model: Any,
    fp_kernels: Any,
    count_kernels: Any,
    mixing_methods: Any,
    kernel_triples: Any,
    tree_feature_importance: str,
    plot_profile: bool,
    profile_options: Optional[Dict[str, Any]],
    tolerance_percent: Optional[float] = None,
    p_statistics: bool = False,
    top_n: bool = False,
) -> pd.DataFrame:
    """Calculate AUC rows and optionally render the corresponding profile."""
    options = dict(profile_options or {})
    reserved_options = {
        "df",
        "metric",
        "model",
        "fp_kernels",
        "count_kernels",
        "mixing_methods",
        "kernel_triples",
        "tree_feature_importance",
        "tolerance_percent",
        "p_statistics",
        "top_n",
        "plot_profile",
    }
    overlapping_options = reserved_options.intersection(options)
    if overlapping_options:
        raise ValueError(
            "profile_options cannot override selection arguments: "
            + ", ".join(sorted(overlapping_options))
        )

    selection = {
        "df": df,
        "metric": metric,
        "model": model,
        "fp_kernels": fp_kernels,
        "count_kernels": count_kernels,
        "mixing_methods": mixing_methods,
        "kernel_triples": kernel_triples,
        "tree_feature_importance": tree_feature_importance,
        "tolerance_percent": tolerance_percent,
        "p_statistics": p_statistics,
        "top_n": top_n,
    }
    if plot_profile:
        options.setdefault("file_name", None)
        return performance_plot_with_ranks(
            **selection,
            plot_profile=True,
            **options,
        )

    calculation_options = {
        key: options[key]
        for key in [
            "dataset_as_experiment_points",
            "show_error_band",
            "error_band_stat",
        ]
        if key in options
    }
    return calculate_performance_profile_auc(
        **selection,
        **calculation_options,
    )


def plot_model_profile_comparison(
    df: pd.DataFrame,
    model: Any = None,
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    metric: str = "r2",
    auc_column: str = "auc",
    tree_feature_importance: str = "MDI",
    plot_profile: bool = False,
    profile_options: Optional[Dict[str, Any]] = None,
    include_kernel_config: bool = True,
    figsize: tuple = (7, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Model",
    y_label: str = "Performance profile AUC",
    x_tick_rotation: int = 35,
    y_lim: tuple = (0, 1.05),
    show_values: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
    tolerance: Any = None,
    runtime_devices: Any = None,
    save_pairwise_statistics: bool = False,
    plot_pairwise_heatmap: bool = False,
    p_value_bins: tuple[float, ...] = DEFAULT_PAIRWISE_P_VALUE_BINS,
    median_diff_limit: Optional[float] = None,
) -> pd.DataFrame:
    """
    Calculate profile AUCs from master results and draw a model barplot.

    Pass ``kernel_triples`` as one triple, a list of
    ``(fp_kernel, count_kernel, mixing_method)`` triples, or a dictionary
    mapping each model name to its own triple selection. Dictionary keys may
    use raw names such as ``GPytorchMAP`` or display names such as ``GP-MAP``.
    Tree models are kept when their kernel columns are empty.

    Set ``plot_profile=True`` to also draw the performance-profile curves.
    ``profile_options`` is forwarded to ``performance_plot_with_ranks`` and
    can customize that optional profile plot.

    Set ``save_pairwise_statistics=True`` to write one CSV beside the PNG,
    using the same filename stem. The CSV compares each pair of bars on the
    underlying metric. Match scores by dataset, target, and seed/fold repeat.
    If a bar represents multiple kernel configurations, use their median score
    at each matched point. A metric with saved seed/fold scores, such as
    ``r2``, contributes one paired difference per matched seed and fold for
    each dataset-target pair. A scalar metric, such as ``OOF_R2``, contributes
    one per dataset-target pair. Report the median difference (A minus B)
    and the two-sided Wilcoxon p-value with Holm correction across the
    figure's testable pairs. For NLL, also report the predictive density
    ratio and percentage change for B relative to A at the median gap.

    Set ``plot_pairwise_heatmap=True`` to draw the same statistics in one
    figure and save it with a ``_pairwise_heatmap.png`` suffix. The left panel
    shows Holm-adjusted p-values in the lower triangle, with colors set by
    the increasing ``p_value_bins`` edges from 0 to 1. The right panel shows
    the median difference (row model minus column model). For NLL, it shows
    the predictive density percentage change for the row relative to the
    column at the median gap. The scale is symmetric about zero. Set
    ``median_diff_limit`` to fix its half-range in the displayed units.

    For a mixed CPU/GPU running-time comparison, pass one ``runtime_devices``
    entry for every selected model.

    For ``metric="feature_stability"``, pass ``tolerance`` as a percentage to
    recalculate stability with practical ties. For example, ``tolerance=1``
    means a maximum difference of 0.01 after normalizing each run's feature
    values to sum to one. Alternatively, pass
    ``tolerance="p-statistics"`` to use paired tests across seed/fold runs;
    pairs with p >= 0.05 are eligible to be tied. Pass ``tolerance="top n"``
    to count the feature lengthscales in the selected SK separately for every
    dataset/target. Every seed/fold then retains its own top n tree features or
    bitwise GP features before exact, no-tolerance Kendall's W is calculated.
    The SK GP value stays unchanged. If omitted, the existing exact-tie
    stability values are used unchanged.
    """
    df, metric, _ = _select_runtime_metric_by_model(
        df,
        metric,
        model,
        runtime_devices,
    )

    p_statistics = False
    top_n = False
    if isinstance(tolerance, str):
        tolerance_method = re.sub(r"[-_]+", " ", tolerance.strip().lower())
        if tolerance_method == "p statistics":
            p_statistics = True
        elif tolerance_method == "top n":
            top_n = True
        else:
            raise ValueError(
                "String tolerance must be either 'p-statistics' or 'top n'."
            )
        tolerance_percent = None
    else:
        tolerance_percent = _validate_tolerance_percent(tolerance)

    if (
        tolerance_percent is not None or p_statistics or top_n
    ) and not _is_feature_stability_metric(metric):
        raise ValueError(
            "tolerance can only be used with metric='feature_stability'."
        )

    calculated_auc_df = _profile_auc_from_master_data(
        df=df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        kernel_triples=kernel_triples,
        tree_feature_importance=tree_feature_importance,
        tolerance_percent=tolerance_percent,
        p_statistics=p_statistics,
        top_n=top_n,
        plot_profile=plot_profile,
        profile_options={
            "show": show,
            "high_quality": high_quality,
            "save_dir": save_dir,
            **dict(profile_options or {}),
        },
    )
    required_columns = {
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
        auc_column,
    }
    missing_columns = required_columns.difference(calculated_auc_df.columns)
    if missing_columns:
        raise ValueError(
            "Calculated profile results are missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    plot_df = calculated_auc_df.copy()
    plot_df = _filter_selection(plot_df, "model", model)
    plot_df = _filter_kernel_triples(plot_df, kernel_triples, keep_missing=True)
    plot_df = _filter_metric_selection(plot_df, metric)
    if tree_feature_importance is not None:
        tree_feature_source = _feature_stability_source_label(
            _tree_feature_stability_column(tree_feature_importance)
        )
        if "tree feature importance" in plot_df.columns:
            plot_df = _filter_selection(
                plot_df,
                "tree feature importance",
                tree_feature_source,
            )

    plot_df[auc_column] = pd.to_numeric(plot_df[auc_column], errors="coerce")
    plot_df = plot_df.dropna(subset=[auc_column])
    if plot_df.empty:
        raise ValueError(
            f"No profile AUC rows found for model={model} "
            f"with kernel_triples={kernel_triples}."
        )

    x_col = "model configuration"
    plot_df[x_col] = plot_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )
    selected_models = _selection_values(model) or plot_df["model"].drop_duplicates().tolist()
    model_order = {str(model_name).lower(): idx for idx, model_name in enumerate(selected_models)}
    config_order = plot_df[
        [x_col, "model", "fp kernel", "count kernel", "mixing method"]
    ].drop_duplicates(subset=[x_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: _model_config_sort_key(row, model_order),
        axis=1,
    )
    order = config_order.sort_values("sort_key", kind="mergesort")[x_col].tolist()
    order.extend(label for label in plot_df[x_col].drop_duplicates() if label not in order)

    comparisons = None
    if plot_pairwise_heatmap or (save_pairwise_statistics and save_dir is not None):
        scores = _profile_scores_from_master_data(
            df=df,
            metric=metric,
            model=model,
            fp_kernels=fp_kernels,
            count_kernels=count_kernels,
            mixing_methods=mixing_methods,
            kernel_triples=kernel_triples,
            tree_feature_importance=tree_feature_importance,
            tolerance_percent=tolerance_percent,
            p_statistics=p_statistics,
            top_n=top_n,
        )
        comparisons = _profile_pairwise_statistics(
            scores,
            plot_df,
            x_col,
            order,
            metric,
            test_repeats_separately=f"{metric}_seed_fold_scores" in df.columns,
        )

    order_lookup = {label: idx for idx, label in enumerate(order)}
    plot_df["_plot_order"] = plot_df[x_col].map(order_lookup)
    plot_df = (
        plot_df.sort_values("_plot_order", kind="stable")
        .drop(columns="_plot_order")
        .copy()
    )
    bar_palette = {
        label: _model_type_color(plot_df.loc[plot_df[x_col] == label, "model"].iloc[0])
        for label in order
    }

    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(
        data=plot_df,
        x=x_col,
        y=auc_column,
        hue=x_col,
        order=order,
        hue_order=order,
        palette=bar_palette,
        saturation=1,
        width=0.67,
        dodge=False,
        legend=False,
        errorbar=None,
        ax=ax,
    )
    apply_vertical_bar_gradients(
        ax,
        edge_linewidth=0,
    )

    if show_values:
        for patch in ax.patches:
            height = patch.get_height()
            if np.isnan(height):
                continue
            ax.text(
                patch.get_x() + patch.get_width() / 2,
                height + 0.01,
                f"{height:.2f}",
                ha="center",
                va="bottom",
                fontsize=fontsize - 2,
            )

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=fontsize-2, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(
        order,
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    ax.set_ylim(*y_lim)
    plt.tight_layout()

    heatmap = None
    if plot_pairwise_heatmap:
        heatmap = _plot_pairwise_heatmap(
            comparisons, order, metric, fontsize, show_values, p_value_bins, median_diff_limit,
            show_density_change=metric.lower() in {"nll", "oof_nll"},
        )

    if save_dir is not None:
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            file_name = f"{model_name}_profile_auc_barplot"
        _save_profile_comparison(
            fig, save_dir, file_name, high_quality,
            comparisons if save_pairwise_statistics else None,
            heatmap=heatmap,
        )

    if show:
        plt.show()
    else:
        plt.close(fig)
        if heatmap is not None:
            plt.close(heatmap)

    return plot_df


def _prepare_model_feature_importance_stability_data(
    df: pd.DataFrame,
    model_importance_metrics: Mapping[str, str],
    score_column: str = "lengthscale_kendalls_w",
) -> tuple[pd.DataFrame, Dict[str, str]]:
    """Select one Kendall's W source per model in a working data frame."""
    if (
        not isinstance(model_importance_metrics, Mapping)
        or not model_importance_metrics
    ):
        raise ValueError("model_importance_metrics must be a non-empty mapping.")
    if "model" not in df.columns:
        raise ValueError("df is missing required column: model")

    df = filter_analysis_targets(df)
    available_models = df["model"].dropna().astype(str).drop_duplicates().tolist()
    model_aliases = {}
    for raw_model in available_models:
        for alias in {raw_model, _display_model_name(raw_model)}:
            key = str(alias).strip().lower()
            previous = model_aliases.get(key)
            if previous is not None and previous != raw_model:
                raise ValueError(f"Ambiguous model alias: {alias}")
            model_aliases[key] = raw_model

    resolved_metrics = {}
    for requested_model, requested_metric in model_importance_metrics.items():
        model_key = str(requested_model).strip().lower()
        if model_key not in model_aliases:
            raise ValueError(
                f"Unknown model in model_importance_metrics: {requested_model}"
            )
        raw_model = model_aliases[model_key]
        if raw_model in resolved_metrics:
            raise ValueError(
                f"Multiple metric assignments were provided for model {raw_model}."
            )
        metric_column = _feature_importance_stability_metric_column(
            requested_metric
        )
        if metric_column not in df.columns:
            raise ValueError(f"df is missing required column: {metric_column}")
        model_values = pd.to_numeric(
            df.loc[df["model"] == raw_model, metric_column],
            errors="coerce",
        )
        if not model_values.notna().any():
            raise ValueError(
                f"Model {raw_model} has no values for {metric_column}."
            )
        resolved_metrics[raw_model] = metric_column

    # Reuse the generic scalar-metric paths in the existing profile and
    # mean/std functions. The caller's data frame is never mutated.
    comparison_df = df.copy()
    comparison_df[score_column] = np.nan
    for raw_model, metric_column in resolved_metrics.items():
        model_mask = comparison_df["model"] == raw_model
        comparison_df.loc[model_mask, score_column] = pd.to_numeric(
            df.loc[model_mask, metric_column],
            errors="coerce",
        )
    return comparison_df, resolved_metrics


def plot_model_feature_importance_stability_profile_comparison(
    df: pd.DataFrame,
    model_importance_metrics: Mapping[str, str],
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    plot_profile: bool = False,
    profile_options: Optional[Dict[str, Any]] = None,
    include_kernel_config: bool = True,
    figsize: tuple = (7, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Model",
    y_label: str = "Feature-stability profile AUC",
    x_tick_rotation: int = 35,
    y_lim: tuple = (0, 1.05),
    show_values: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
    save_pairwise_statistics: bool = False,
    plot_pairwise_heatmap: bool = False,
    p_value_bins: tuple[float, ...] = DEFAULT_PAIRWISE_P_VALUE_BINS,
    median_diff_limit: Optional[float] = None,
) -> pd.DataFrame:
    """Compare models using a caller-selected stability metric per model.

    ``model_importance_metrics`` both selects the models and assigns the
    Kendall's W column used for each one. Model keys may use raw names (for
    example, ``GPytorchMAP``) or display names (``GP-MAP``). Metric values may
    be friendly names -- ``lengthscale``, ``MDI``, ``SHAP``, ``GP-SHAP``, or
    ``IG``, ``EG`` -- or their full master-table column names.

    The selected scalar for every dataset/target/configuration is passed to
    the same profile-ranking and AUC implementation as
    :func:`plot_model_profile_comparison`. Higher Kendall's W is always
    treated as better. Set ``plot_profile=True`` to also draw the underlying
    profile curves.

    Set ``save_pairwise_statistics=True`` to export median paired Kendall's W
    differences and Holm-adjusted Wilcoxon p-values. Set
    ``plot_pairwise_heatmap=True`` to plot both in a companion figure. Each
    matched dataset and target contributes one paired stability difference.
    The p-value bins and symmetric median scale use the same options as
    :func:`plot_model_profile_comparison`.
    """
    working_metric = "kendalls_w"
    profile_input, resolved_metrics = (
        _prepare_model_feature_importance_stability_data(
            df,
            model_importance_metrics,
            score_column=working_metric,
        )
    )

    plot_df = plot_model_profile_comparison(
        df=profile_input,
        model=list(resolved_metrics),
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        kernel_triples=kernel_triples,
        metric=working_metric,
        tree_feature_importance=None,
        plot_profile=plot_profile,
        profile_options=profile_options,
        include_kernel_config=include_kernel_config,
        figsize=figsize,
        fontsize=fontsize,
        title=title,
        x_label=x_label,
        y_label=y_label,
        x_tick_rotation=x_tick_rotation,
        y_lim=y_lim,
        show_values=show_values,
        show=show,
        high_quality=high_quality,
        save_dir=save_dir,
        file_name=file_name,
        save_pairwise_statistics=save_pairwise_statistics,
        plot_pairwise_heatmap=plot_pairwise_heatmap,
        p_value_bins=p_value_bins,
        median_diff_limit=median_diff_limit,
    )

    plot_df["metric"] = "feature_importance_stability"
    plot_df["feature stability source"] = plot_df["model"].map(
        {
            model_name: _feature_stability_source_label(metric_column)
            for model_name, metric_column in resolved_metrics.items()
        }
    )
    plot_df["feature stability column"] = plot_df["model"].map(
        resolved_metrics
    )
    return plot_df


def plot_model_feature_importance_stability_mean_std_comparison(
    df: pd.DataFrame,
    model_importance_metrics: Mapping[str, str],
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    include_kernel_config: bool = True,
    figsize: tuple = (7, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Model",
    y_label: str = "Kendall's W (mean ± SD across tasks)",
    x_tick_rotation: int = 35,
    y_lim: Optional[tuple] = (0, 1.05),
    show_values: bool = True,
    values_inside_bars: bool = True,
    inside_bar_min_height: Optional[float] = 0.4,
    gradient_bars: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
) -> pd.DataFrame:
    """Plot task-level mean +/- SD for a selected stability metric per model.

    The model and metric mapping follows
    :func:`plot_model_feature_importance_stability_profile_comparison`.
    Every dataset/target contributes one Kendall's W value to the mean and
    sample standard deviation for each model configuration.
    """
    working_metric = "lengthscale_kendalls_w"
    comparison_df, resolved_metrics = (
        _prepare_model_feature_importance_stability_data(
            df,
            model_importance_metrics,
        )
    )
    summary_df = plot_model_mean_std_comparison(
        df=comparison_df,
        model=list(resolved_metrics),
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        kernel_triples=kernel_triples,
        metric=working_metric,
        include_kernel_config=include_kernel_config,
        figsize=figsize,
        fontsize=fontsize,
        title=title,
        x_label=x_label,
        y_label=y_label,
        x_tick_rotation=x_tick_rotation,
        y_lim=y_lim,
        show_values=show_values,
        values_inside_bars=values_inside_bars,
        inside_bar_min_height=inside_bar_min_height,
        gradient_bars=gradient_bars,
        show=show,
        high_quality=high_quality,
        save_dir=save_dir,
        file_name=file_name,
    )
    summary_df["metric"] = "feature_importance_stability"
    summary_df["feature stability source"] = summary_df["model"].map(
        {
            model_name: _feature_stability_source_label(metric_column)
            for model_name, metric_column in resolved_metrics.items()
        }
    )
    summary_df["feature stability column"] = summary_df["model"].map(
        resolved_metrics
    )
    return summary_df


def plot_model_mean_std_comparison(
    df: pd.DataFrame,
    model: Any = None,
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    metric: str = "OOF_R2",
    include_kernel_config: bool = True,
    figsize: tuple = (7, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Model",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 35,
    y_lim: Optional[tuple] = None,
    show_values: bool = True,
    value_fontsize: Optional[float] = None,
    values_inside_bars: bool = False,
    inside_bar_min_height: Optional[float] = None,
    gradient_bars: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
    runtime_devices: Any = None,
    log_y: bool = False,
    runtime_folds: int = 1,
    *,
    exclude_rf_conversion_outliers: bool = False,
) -> pd.DataFrame:
    """Compare model configurations using task-level mean +/- std.

    Stored repeats are first averaged within each dataset-target and model
    configuration. The bars and error bars are then calculated as the mean
    and sample standard deviation across those equally weighted tasks.

    Pass ``kernel_triples`` as one triple, a list of
    ``(fp_kernel, count_kernel, mixing_method)`` triples, or a dictionary
    mapping each model name to its own triple selection. Dictionary keys may
    use raw names such as ``GpyroHMC`` or display names such as ``GP-HMC``.
    Models without kernel settings, such as tree and deep-learning models, are
    retained.
    For a mixed CPU/GPU running-time comparison, pass one ``runtime_devices``
    entry for every selected model.
    Set ``runtime_folds`` to the number of cross-validation folds represented
    by each stored runtime to plot average runtime per fold.
    Set ``log_y=True`` when values span multiple orders of magnitude.
    Set ``values_inside_bars=True`` to place the value annotations inside
    their bars. If ``inside_bar_min_height`` is set, shorter bars retain the
    original annotation position above their error bars.
    Use ``value_fontsize`` to size the bar annotations independently of the
    axis labels and tick labels.
    Set ``exclude_rf_conversion_outliers=True`` with ``metric="OOF_nll"``
    to omit the two RF conversion predictions from seed 42, fold 3.
    The saved filename then ends in ``_excluded_highest`` before its extension.
    """
    if exclude_rf_conversion_outliers:
        if metric != "OOF_nll":
            raise ValueError("exclude_rf_conversion_outliers requires metric='OOF_nll'.")
        df = _exclude_rf_conversion_nll_outliers(df)

    df, metric, _ = _select_runtime_metric_by_model(
        df,
        metric,
        model,
        runtime_devices,
        runtime_folds,
    )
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

    x_col = "model configuration"
    score_df[x_col] = score_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )
    configuration_columns = [
        x_col,
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
    ]
    task_values = (
        score_df.groupby(
            ["dataset", "target", *configuration_columns],
            dropna=False,
            as_index=False,
        )[metric]
        .mean()
    )
    summary_df = (
        task_values.groupby(
            configuration_columns,
            dropna=False,
            as_index=False,
        )[metric]
        .agg(mean="mean", std="std", n_tasks="count")
    )
    summary_df["std"] = summary_df["std"].fillna(0.0)

    selected_models = (
        _selection_values(model)
        or summary_df["model"].drop_duplicates().tolist()
    )
    model_order = {
        str(model_name).lower(): index
        for index, model_name in enumerate(selected_models)
    }
    summary_df["sort_key"] = summary_df.apply(
        lambda row: _model_config_sort_key(row, model_order),
        axis=1,
    )
    summary_df = (
        summary_df.sort_values("sort_key", kind="mergesort")
        .drop(columns="sort_key")
        .reset_index(drop=True)
    )

    x_positions = np.arange(len(summary_df))
    colors = [
        _model_type_color(model_name)
        for model_name in summary_df["model"]
    ]
    fig, ax = plt.subplots(figsize=figsize)
    mean_values = summary_df["mean"].to_numpy(dtype=float)
    std_values = summary_df["std"].to_numpy(dtype=float)
    if log_y:
        if (mean_values <= 0).any():
            raise ValueError("log_y=True requires all mean values to be positive.")
        positive_floor = float(np.min(mean_values)) * 0.1
        lower_errors = np.minimum(
            std_values,
            np.maximum(mean_values - positive_floor, 0),
        )
        error_values = np.vstack([lower_errors, std_values])
    else:
        error_values = std_values

    bars = ax.bar(
        x_positions,
        mean_values,
        width=0.67,
        yerr=error_values,
        capsize=5,
        color=colors,
        edgecolor="none",
        linewidth=0,
        error_kw={"elinewidth": 1.2, "capthick": 1.2},
    )
    if gradient_bars:
        apply_vertical_bar_gradients(
            ax,
            list(bars),
            colors,
            edge_linewidth=0,
        )

    ax.set_xticks(x_positions)
    ax.set_xticklabels(
        summary_df[x_col],
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(
        y_label or f"Mean {metric}",
        fontsize=fontsize,
        fontweight="bold",
    )
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    if y_lim is not None:
        ax.set_ylim(*y_lim)
    if log_y:
        ax.set_yscale("log")

    if show_values:
        if value_fontsize is not None and value_fontsize <= 0:
            raise ValueError("value_fontsize must be positive.")
        if inside_bar_min_height is not None:
            inside_bar_min_height = float(inside_bar_min_height)
            if inside_bar_min_height < 0:
                raise ValueError("inside_bar_min_height cannot be negative.")
        lower, upper = ax.get_ylim()
        label_start_offset = 0.02 * (upper - lower)
        error_bar_label_gap = 0.015 * (upper - lower)
        metric_key = str(metric).strip().lower()
        annotate_std = metric_key not in {"nll", "oof_nll"}
        annotate_inside_bar = metric_key in {"r2", "oof_r2"}
        for bar, row in zip(bars, summary_df.itertuples(index=False)):
            value_label = (
                f"{row.mean:.2f} ± {row.std:.2f}"
                if annotate_std
                else f"{row.mean:.2f}"
            )
            place_inside_bar = values_inside_bars and (
                inside_bar_min_height is None
                or bar.get_height() >= inside_bar_min_height
            )
            if place_inside_bar:
                label_start = bar.get_y() + label_start_offset
                horizontal_alignment = "left" if annotate_std else "center"
                vertical_alignment = "center" if annotate_std else "bottom"
                text_rotation = 90 if annotate_std else 0
                annotation_fontsize = (
                    value_fontsize
                    if value_fontsize is not None
                    else max(fontsize - 4, 7)
                )
            else:
                label_start = (
                    bar.get_y() + label_start_offset
                    if annotate_inside_bar
                    else row.mean + row.std + error_bar_label_gap
                )
                horizontal_alignment = "left" if annotate_std else "center"
                vertical_alignment = "center" if annotate_std else "bottom"
                text_rotation = 90 if annotate_std else 0
                annotation_fontsize = (
                    value_fontsize
                    if value_fontsize is not None
                    else max(fontsize - 3, 7)
                )
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                label_start,
                value_label,
                ha=horizontal_alignment,
                va=vertical_alignment,
                color="black",
                fontsize=annotation_fontsize,
                fontweight="bold",
                rotation=text_rotation,
                rotation_mode="anchor",
            )

    plt.tight_layout()
    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(
                str(value)
                for value in (_selection_values(model) or ["all"])
            )
            file_name = f"{model_name}_{metric}_mean_std_comparison.png"
        if exclude_rf_conversion_outliers:
            file_path = Path(file_name)
            file_name = file_path.with_stem(f"{file_path.stem}_excluded_highest")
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


def _save_profile_comparison(
    fig: plt.Figure,
    save_dir: Path,
    file_name: str,
    high_quality: bool,
    comparisons: Optional[pd.DataFrame],
    heatmap: Optional[plt.Figure] = None,
) -> None:
    save_dir = ensure_long_path(Path(save_dir))
    os.makedirs(save_dir, exist_ok=True)
    png_path = save_dir / file_name
    if png_path.suffix.lower() != ".png":
        png_path = Path(f"{png_path}.png")
    fig.savefig(
        ensure_long_path(png_path),
        bbox_inches="tight",
        format="png",
        dpi=900 if high_quality else 100,
    )
    if comparisons is not None:
        comparisons.to_csv(ensure_long_path(png_path.with_suffix(".csv")), index=False)
    if heatmap is not None:
        heatmap_path = png_path.with_name(f"{png_path.stem}_pairwise_heatmap.png")
        heatmap.savefig(
            ensure_long_path(heatmap_path),
            bbox_inches="tight",
            format="png",
            dpi=900 if high_quality else 100,
        )


def _profile_pairwise_statistics(
    scores: pd.DataFrame,
    plotted_configurations: pd.DataFrame,
    label_column: str,
    method_order: List[str],
    metric: str,
    match_kernel_configuration: bool = False,
    test_repeats_separately: bool = False,
    include_mean_difference: bool = False,
) -> pd.DataFrame:
    """Compare underlying metric scores for each pair of bars."""
    scores = scores.loc[np.isfinite(scores[metric])]

    config_columns = ["model", "fp kernel", "count kernel", "mixing method"]
    scores = scores.merge(
        plotted_configurations[config_columns + [label_column]].drop_duplicates(),
        on=config_columns,
        how="inner",
        validate="many_to_one",
    )
    if match_kernel_configuration:
        index_columns = _hybridization_profile_index_columns(scores, include_repeat=True)
        matched_scores = scores.groupby(
            index_columns + [label_column], dropna=False, observed=True
        )[metric].first()
    else:
        index_columns = _profile_index_columns(scores, include_repeat=True)
        scores = scores.drop_duplicates(subset=index_columns + config_columns)
        matched_scores = scores.groupby(
            index_columns + [label_column], dropna=False, observed=True
        )[metric].median()
    score_matrix = matched_scores.unstack(label_column).reindex(columns=method_order)
    test_levels = [column for column in index_columns if column != "repeat"]
    rows = []
    p_values = []
    mean_differences = []
    for method_a, method_b in combinations(method_order, 2):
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
            differences.index.get_level_values("dataset").nunique(),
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


def _plot_pairwise_heatmap(
    comparisons: pd.DataFrame,
    method_order: List[str],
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
            "Kendall’s W" if metric == "kendalls_w" else label_conversion_source.get(metric, metric)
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


def plot_hybridization_profile_comparison(
    df: pd.DataFrame,
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    metric: str = "r2",
    auc_column: str = "auc",
    tree_feature_importance: str = "MDI",
    plot_profile: bool = False,
    profile_options: Optional[Dict[str, Any]] = None,
    figsize: tuple = (5, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Hybridization method",
    y_label: str = "Performance profile AUC",
    x_tick_rotation: int = 30,
    y_lim: tuple = (0, 1.05),
    show_values: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
    save_pairwise_statistics: bool = False,
    plot_pairwise_heatmap: bool = False,
    p_value_bins: tuple[float, ...] = DEFAULT_PAIRWISE_P_VALUE_BINS,
    mean_diff_limit: Optional[float] = None,
    heatmap_difference_statistic: Optional[Literal["median", "mean"]] = None,
    median_diff_limit: Optional[float] = None,
) -> pd.DataFrame:
    """
    Calculate profile AUCs from master results and compare hybridizations.

    Hybridization is stored as ``mixing method``. Use ``fp_kernels`` and
    ``count_kernels`` to compare methods within a kernel family, or
    ``kernel_triples`` to select exact combinations. AUC is calculated for
    every selected kernel configuration and bars summarize mean +/- std across
    those configurations. Set ``plot_profile=True`` to also draw the curves;
    ``profile_options`` customizes that optional profile plot.

    Set ``save_pairwise_statistics=True`` to write one CSV beside the PNG
    with a row for each pair of bars. Both files share the same filename stem.
    Scores are matched by dataset, target, fingerprint kernel, count kernel,
    and seed/fold repeat. Each matched dataset, target, and kernel
    configuration contributes one paired difference (A minus B) to the
    reported median and the two-sided Wilcoxon test. When a case has multiple
    matched repeats, use the median of those differences within that case.
    The test treats the cases as independent. The CSV lists the number of
    cases, and Holm correction covers the figure's testable comparisons.
    For NLL, the CSV also reports the predictive density ratio and percentage
    change for B relative to A at the median gap.

    Set ``plot_pairwise_heatmap=True`` to draw Holm-adjusted p-values and
    paired differences (row method minus column method) on the original
    metric scale. The effect panel defaults to the mean except for NLL,
    which shows the row's predictive density percentage change relative
    to the column at the median paired NLL gap. Use
    ``heatmap_difference_statistic`` to select the mean or median. Both
    statistics use the matched cases from the Wilcoxon test. The
    figure uses the ``_pairwise_heatmap.png`` suffix. With a heatmap enabled,
    the CSV export also includes the mean difference. Use ``p_value_bins``
    to set the p-value color bins and ``mean_diff_limit`` or
    ``median_diff_limit`` to fix the corresponding symmetric color scale
    in the displayed units.
    """
    calculated_auc_df = _profile_auc_from_master_data(
        df=df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        kernel_triples=kernel_triples,
        tree_feature_importance=tree_feature_importance,
        plot_profile=plot_profile,
        profile_options={
            "show": show,
            "high_quality": high_quality,
            "save_dir": save_dir,
            **dict(profile_options or {}),
        },
    )
    required_columns = {
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
        auc_column,
    }
    missing_columns = required_columns.difference(calculated_auc_df.columns)
    if missing_columns:
        raise ValueError(
            "Calculated profile results are missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    plot_df = calculated_auc_df.copy()
    plot_df = _filter_selection(plot_df, "model", model)
    plot_df = _filter_selection(plot_df, "fp kernel", fp_kernels, keep_missing=True)
    plot_df = _filter_selection(plot_df, "count kernel", count_kernels, keep_missing=True)
    plot_df = _filter_selection(plot_df, "mixing method", mixing_methods)
    plot_df = _filter_kernel_triples(plot_df, kernel_triples, keep_missing=True)
    if metric is not None and "metric" in plot_df.columns:
        plot_df = _filter_selection(plot_df, "metric", metric)

    plot_df[auc_column] = pd.to_numeric(plot_df[auc_column], errors="coerce")
    plot_df = plot_df.dropna(subset=["mixing method", auc_column]).copy()
    if plot_df.empty:
        raise ValueError(
            f"No profile AUC rows found for model={model} with "
            f"fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
            f"mixing_methods={mixing_methods}, and kernel_triples={kernel_triples}."
        )

    plot_df["hybridization method"] = plot_df.apply(
        lambda row: _hybridization_comparison_label(
            row["mixing method"],
            row["fp kernel"],
        ),
        axis=1,
    )
    selected_models = _selection_values(model)
    include_model = selected_models is None or len(selected_models) > 1
    x_col = "model hybridization method" if include_model else "hybridization method"
    if include_model:
        plot_df[x_col] = (
            plot_df["model"].map(_display_model_name)
            + "\n"
            + plot_df["hybridization method"].astype(str)
        )

    selected_mixes = _selection_values(mixing_methods) or globals()["mixing_methods"]
    selected_models = selected_models or plot_df["model"].drop_duplicates().tolist()
    method_order = {str(method).lower(): idx for idx, method in enumerate(selected_mixes)}
    model_order = {str(model_name).lower(): idx for idx, model_name in enumerate(selected_models)}

    config_order = plot_df[[x_col, "model", "mixing method"]].drop_duplicates(subset=[x_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: (
            *_model_order_sort_key(row["model"], model_order),
            method_order.get(str(row["mixing method"]).lower(), len(method_order)),
            str(row["mixing method"]),
        ),
        axis=1,
    )
    config_order = config_order.sort_values("sort_key", kind="mergesort")
    order = config_order[x_col].tolist()
    order.extend(label for label in plot_df[x_col].drop_duplicates() if label not in order)

    comparisons = None
    if plot_pairwise_heatmap or (save_pairwise_statistics and save_dir is not None):
        scores = _profile_scores_from_master_data(
            df=df,
            metric=metric,
            model=model,
            fp_kernels=fp_kernels,
            count_kernels=count_kernels,
            mixing_methods=mixing_methods,
            kernel_triples=kernel_triples,
            tree_feature_importance=tree_feature_importance,
        )
        comparisons = _profile_pairwise_statistics(
            scores,
            plot_df,
            x_col,
            order,
            metric,
            match_kernel_configuration=True,
            include_mean_difference=plot_pairwise_heatmap,
        )

    order_lookup = {label: idx for idx, label in enumerate(order)}
    plot_df["_plot_order"] = plot_df[x_col].map(order_lookup)
    plot_df = (
        plot_df.sort_values("_plot_order", kind="stable")
        .drop(columns="_plot_order")
        .copy()
    )

    direct_profile_auc = (
        (
            "profile grouping" in plot_df.columns
            and plot_df["profile grouping"].eq("hybridization method").all()
        )
        or plot_df.groupby(x_col, dropna=False)[auc_column].size().max() == 1
    )
    if direct_profile_auc:
        summary_df = plot_df.drop_duplicates(subset=[x_col]).copy()
        summary_df[f"{auc_column}_mean"] = summary_df[auc_column]
        if f"{auc_column}_std" not in summary_df.columns:
            summary_df[f"{auc_column}_std"] = 0.0
        if f"{auc_column}_count" not in summary_df.columns:
            summary_df[f"{auc_column}_count"] = 1
    else:
        summary_group_cols = list(dict.fromkeys([
            x_col,
            "hybridization method",
            "model",
            "mixing method",
        ]))
        summary_df = (
            plot_df.groupby(summary_group_cols, dropna=False)[auc_column]
            .agg(["mean", "std", "count"])
            .reset_index()
            .rename(columns={
                "mean": f"{auc_column}_mean",
                "std": f"{auc_column}_std",
                "count": f"{auc_column}_count",
            })
        )
    summary_df[f"{auc_column}_std"] = summary_df[f"{auc_column}_std"].fillna(0.0)
    summary_df["_plot_order"] = summary_df[x_col].map(order_lookup)
    summary_df = (
        summary_df.sort_values("_plot_order", kind="stable")
        .drop(columns="_plot_order")
        .copy()
    )
    summary_lookup = summary_df.set_index(x_col)[
        [f"{auc_column}_mean", f"{auc_column}_std", f"{auc_column}_count"]
    ]
    plot_df = plot_df.join(summary_lookup, on=x_col)

    fallback_colors = sns.color_palette("Set2", n_colors=max(len(order), 1))
    bar_palette = {}
    for idx, (_, row) in enumerate(config_order.iterrows()):
        method = str(row["mixing method"])
        bar_palette[row[x_col]] = HYBRIDIZATION_METHOD_COLORS.get(
            method,
            fallback_colors[idx % len(fallback_colors)],
        )

    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(
        data=summary_df,
        x=x_col,
        y=f"{auc_column}_mean",
        hue=x_col,
        order=order,
        hue_order=order,
        palette=bar_palette,
        width=0.67,
        dodge=False,
        legend=False,
        errorbar=None,
        ax=ax,
    )

    summary_by_label = summary_df.set_index(x_col)
    max_label_y = None
    for patch, label in zip(ax.patches, order):
        if label not in summary_by_label.index:
            continue
        mean_value = float(summary_by_label.loc[label, f"{auc_column}_mean"])
        std_value = float(summary_by_label.loc[label, f"{auc_column}_std"])
        x_position = patch.get_x() + patch.get_width() / 2
        if not direct_profile_auc:
            ax.errorbar(
                x_position,
                mean_value,
                yerr=std_value,
                fmt="none",
                ecolor="black",
                elinewidth=1.4,
                capsize=4,
                capthick=1.4,
                zorder=4,
            )
        label_y = mean_value + (0 if direct_profile_auc else std_value) + 0.015
        max_label_y = label_y if max_label_y is None else max(max_label_y, label_y)

    if show_values:
        for patch, label in zip(ax.patches, order):
            if label not in summary_by_label.index:
                continue
            mean_value = float(summary_by_label.loc[label, f"{auc_column}_mean"])
            std_value = float(summary_by_label.loc[label, f"{auc_column}_std"])
            label_text = (
                f"{mean_value:.2f}"
                if direct_profile_auc
                else f"{mean_value:.2f} ± {std_value:.2f}"
            )
            ax.text(
                patch.get_x() + patch.get_width() / 2,
                mean_value + (0 if direct_profile_auc else std_value) + 0.015,
                label_text,
                ha="center",
                va="bottom",
                fontsize=fontsize - 2,
            )

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(
        order,
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    ax.set_ylim(*y_lim)
    if max_label_y is not None:
        bottom, top = ax.get_ylim()
        ax.set_ylim(bottom, max(top, max_label_y + 0.08))
    plt.tight_layout()

    heatmap = None
    if plot_pairwise_heatmap:
        is_nll = metric.lower() in {"nll", "oof_nll"}
        statistic = heatmap_difference_statistic or ("median" if is_nll else "mean")
        diff_limit = (
            median_diff_limit if statistic == "median" else mean_diff_limit
        )
        heatmap = _plot_pairwise_heatmap(
            comparisons, order, metric, fontsize, show_values, p_value_bins, diff_limit,
            difference_statistic=statistic, compact=True, show_oof_suffix=False,
            show_density_change=is_nll and statistic == "median",
        )

    if save_dir is not None:
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            file_name = f"{model_name}_hybridization_profile_auc_barplot"
        _save_profile_comparison(
            fig, save_dir, file_name, high_quality,
            comparisons if save_pairwise_statistics else None,
            heatmap=heatmap,
        )

    if show:
        plt.show()
    else:
        plt.close(fig)
        if heatmap is not None:
            plt.close(heatmap)

    return plot_df


def _permutation_metric_file_label(metric: str) -> str:
    metric = metric.upper()
    return f"{metric.removeprefix('OOF_')}OOF" if metric.startswith("OOF_") else metric


def plot_hybridization_permutation_delta_profile(
    baseline_df: pd.DataFrame,
    permuted_df: pd.DataFrame,
    metric: str = "OOF_R2",
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    tree_feature_importance: str = "MDI",
    save_pairwise_statistics: bool = True,
    change: str = "difference",
    **plot_options: Any,
) -> pd.DataFrame:
    """Compare hybridization methods by their change after permutation.

    Use ``change="difference"`` for the signed change. For higher-is-better
    metrics, subtract the baseline from the permuted score. For lower-is-
    better metrics, subtract the permuted score from the baseline. Negative
    changes indicate a loss in performance.

    Use ``change="ratio"`` for ``r2`` or ``OOF_R2`` to plot (baseline R²
    minus permuted R²) divided by baseline R². Smaller fractions are better.
    Ratio mode uses positive baseline R² scores. Output filenames start
    with ``Δ`` for differences or ``relative_loss_`` for ratios.

    Match the baseline and permutation by dataset, target, model, kernels,
    and mixing method. For regular metrics, shared seed/fold splits must
    occupy the same positions in the two stored score lists.
    OOF metrics use the pooled scores as stored in the two tables.
    The CSV and returned AUC rows use the selected change measure.
    """
    if change not in {"difference", "ratio"}:
        raise ValueError("change must be 'difference' or 'ratio'.")
    if change == "ratio" and metric.lower() not in {"r2", "oof_r2"}:
        raise ValueError("Relative permutation loss is supported for r2 and OOF_R2.")

    selection = {
        "model": model,
        "fp_kernels": fp_kernels,
        "count_kernels": count_kernels,
        "mixing_methods": mixing_methods,
        "kernel_triples": kernel_triples,
        "tree_feature_importance": tree_feature_importance,
    }
    fold_column = f"{metric}_seed_fold_scores"
    use_fold_scores = fold_column in baseline_df.columns
    if use_fold_scores != (fold_column in permuted_df.columns):
        raise ValueError(f"Both tables must use the same score format for {metric!r}.")

    baseline_scores = _profile_scores_from_master_data(baseline_df, metric, **selection)
    permuted_scores = _profile_scores_from_master_data(permuted_df, metric, **selection)
    if baseline_scores.empty or permuted_scores.empty:
        raise ValueError(f"No baseline or permuted scores available for {metric!r}.")

    case_columns = ["dataset", "target", "model", "fp kernel", "count kernel", "mixing method"]
    match_columns = case_columns + ["repeat"]
    score_columns = match_columns + [metric]
    matches = baseline_scores[score_columns].merge(
        permuted_scores[score_columns],
        on=match_columns,
        how="inner",
        suffixes=("_baseline", "_permuted"),
        validate="one_to_one",
    )
    metric_label = label_conversion_source.get(metric, metric)
    if metric.startswith("OOF_"):
        metric_label = f"{metric_label} (OOF)"

    baseline = matches[f"{metric}_baseline"]
    permuted = matches[f"{metric}_permuted"]
    if change == "ratio":
        plot_metric = f"relative_{metric}_loss"
        matches[plot_metric] = (baseline - permuted) / baseline.where(baseline > 0)
        if metric.lower() == "oof_r2":
            y_label = (
                r"Profile AUC of $\mathbf{\frac{R^2_{OOF,base}"
                r"-R^2_{OOF,perm}}{R^2_{OOF,base}}}$"
            )
        else:
            y_label = f"Profile AUC of relative {metric_label} loss"
    else:
        plot_metric = f"delta_{metric}"
        delta = permuted - baseline
        matches[plot_metric] = delta if _metric_higher_is_better(metric) else -delta
        y_label = f"Profile AUC of Δ{metric_label}"

    matches = matches.loc[np.isfinite(matches[plot_metric])]
    if matches.empty:
        raise ValueError(f"No finite matched scores for {metric!r} with change={change!r}.")

    if use_fold_scores:
        repeats = matches.pivot(index=case_columns, columns="repeat", values=plot_metric)
        # Preserve repeat positions when a score is missing from either table.
        repeats = repeats.reindex(columns=range(int(repeats.columns.max()) + 1))
        plot_df = (
            repeats.apply(list, axis=1)
            .rename(f"{plot_metric}_seed_fold_scores")
            .reset_index()
        )
    else:
        plot_df = matches[case_columns + [plot_metric]]

    file_prefix = "relative_loss_" if change == "ratio" else "Δ"
    metric_file_label = _permutation_metric_file_label(metric)
    file_name = Path(
        plot_options.get("file_name")
        or f"{metric_file_label}_permutation_hybridization_profile"
    )
    name = file_name.name.removeprefix("relative_loss_").removeprefix("Δ")
    legacy_prefix = f"delta_{metric}_"
    if name.startswith(legacy_prefix):
        name = f"{metric_file_label}_{name.removeprefix(legacy_prefix)}"
    plot_options["file_name"] = file_name.with_name(f"{file_prefix}{name}")

    if plot_options.get("plot_profile"):
        profile_options = dict(plot_options.get("profile_options") or {})
        curve_path = Path(
            profile_options.get("file_name") or f"{Path(name).stem}_performance_profile.png"
        )
        curve_stem = curve_path.stem.removeprefix("relative_loss_").removeprefix("Δ")
        profile_options["file_name"] = curve_path.with_name(f"{file_prefix}{curve_stem}.png")
        plot_options["profile_options"] = profile_options

    plot_options.setdefault("y_label", y_label)
    return plot_hybridization_profile_comparison(
        df=plot_df.rename(columns={"dataset": "paper"}),
        metric=plot_metric,
        save_pairwise_statistics=save_pairwise_statistics,
        **selection,
        **plot_options,
    )


def plot_hybridization_mean_std_comparison(
    df: pd.DataFrame,
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    metric: str = "OOF_R2",
    dataset_as_experiment_points: bool = False,
    figsize: tuple = (5, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Hybridization method",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 30,
    y_lim: Optional[tuple] = None,
    y_max_iqr_factor: Optional[float] = None,
    show_values: bool = True,
    gradient_bars: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
    log_y: bool = False,
    runtime_folds: int = 1,
    runtime_unit: str = "seconds",
    exclude_pce_nll_outlier_folds: bool = False,
) -> pd.DataFrame:
    """Compare hybridization methods using task-level mean +/- std.

    Every selected dataset, target, model, fingerprint kernel, and count
    kernel configuration contributes a task value to its hybridization method.
    OOF metrics provide one pooled value per task. Non-OOF metrics use every
    stored seed/fold value as a task by default. Set
    ``dataset_as_experiment_points=True`` to first average those repeats within
    each dataset-target-model-kernel configuration.
    Set ``runtime_folds`` to divide stored runtimes by their fold count and
    ``runtime_unit="minutes"`` (or ``"min"``) to convert seconds to minutes.
    Both conversions occur before aggregation. Set ``log_y=True`` for positive
    means on a logarithmic axis. Set ``y_max_iqr_factor`` to limit the visible
    upper range to Q3 + factor * IQR of the task values. Bars or error bars
    above that range are clipped and annotated with their actual mean.
    For ``metric="OOF_nll"``, set ``exclude_pce_nll_outlier_folds=True`` to
    recompute calculated PCE scores for GPytorchMAP similarity kernels after
    excluding seed/fold NLL values above 100. The adjusted filename ends in
    ``_excluded_highest`` before its extension.
    """
    if exclude_pce_nll_outlier_folds and metric != "OOF_nll":
        raise ValueError("exclude_pce_nll_outlier_folds requires metric='OOF_nll'.")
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

    runtime_unit = {"s": "seconds", "sec": "seconds", "min": "minutes"}.get(
        runtime_unit, runtime_unit
    )
    df, metric, _ = _select_runtime_metric_by_model(
        df,
        metric,
        model,
        runtime_devices=None,
        runtime_folds=runtime_folds,
        runtime_unit=runtime_unit,
    )
    if y_label is None and (runtime_folds > 1 or runtime_unit == "minutes"):
        runtime_scope = " per fold" if runtime_folds > 1 else ""
        unit_label = "min" if runtime_unit == "minutes" else "s"
        y_label = f"Running time{runtime_scope} ({unit_label})"
    filtered_df = _filter_kernel_triples(
        df,
        kernel_triples,
        keep_missing=False,
    )
    if exclude_pce_nll_outlier_folds:
        filtered_df = _exclude_pce_nll_outlier_folds(filtered_df)
    task_df = _expand_master_scores_for_profile(
        filtered_df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
    )
    task_df = task_df.dropna(subset=["mixing method"]).copy()
    if task_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} with "
            f"fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
            f"mixing_methods={mixing_methods}, and "
            f"kernel_triples={kernel_triples}."
        )

    task_df["hybridization method"] = task_df.apply(
        lambda row: _hybridization_comparison_label(
            row["mixing method"],
            row["fp kernel"],
        ),
        axis=1,
    )
    selected_models = _selection_values(model)
    include_model = selected_models is None or len(selected_models) > 1
    x_col = (
        "model hybridization method"
        if include_model
        else "hybridization method"
    )
    if include_model:
        task_df[x_col] = (
            task_df["model"].map(_display_model_name)
            + "\n"
            + task_df["hybridization method"].astype(str)
        )

    task_columns = [
        "dataset",
        "target",
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
        x_col,
        "hybridization method",
    ]
    task_columns = list(dict.fromkeys(task_columns))
    if not dataset_as_experiment_points:
        task_columns.append("repeat")
    task_values = (
        task_df.groupby(task_columns, dropna=False, as_index=False)[metric]
        .mean()
    )

    summary_group_columns = list(
        dict.fromkeys(
            [
                x_col,
                "hybridization method",
                "model",
                "mixing method",
            ]
        )
    )
    summary_df = (
        task_values.groupby(
            summary_group_columns,
            dropna=False,
            as_index=False,
        )[metric]
        .agg(mean="mean", std="std", n_tasks="count")
    )
    summary_df["std"] = summary_df["std"].fillna(0.0)

    selected_mixes = (
        _selection_values(mixing_methods) or globals()["mixing_methods"]
    )
    selected_models = (
        selected_models or task_df["model"].drop_duplicates().tolist()
    )
    method_order = {
        str(method).lower(): index
        for index, method in enumerate(selected_mixes)
    }
    model_order = {
        str(model_name).lower(): index
        for index, model_name in enumerate(selected_models)
    }
    config_order = summary_df[
        [x_col, "model", "mixing method"]
    ].drop_duplicates(subset=[x_col])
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
    order = config_order[x_col].tolist()
    order_lookup = {label: index for index, label in enumerate(order)}
    summary_df["_plot_order"] = summary_df[x_col].map(order_lookup)
    summary_df = (
        summary_df.sort_values("_plot_order", kind="stable")
        .drop(columns="_plot_order")
        .reset_index(drop=True)
    )

    fallback_colors = sns.color_palette("Set2", n_colors=max(len(order), 1))
    bar_palette = {}
    for index, (_, row) in enumerate(config_order.iterrows()):
        method = str(row["mixing method"])
        bar_palette[row[x_col]] = HYBRIDIZATION_METHOD_COLORS.get(
            method,
            fallback_colors[index % len(fallback_colors)],
        )

    x_positions = np.arange(len(summary_df))
    colors = [bar_palette[label] for label in summary_df[x_col]]
    mean_values = summary_df["mean"].to_numpy(dtype=float)
    std_values = summary_df["std"].to_numpy(dtype=float)
    bar_bottom = 0.0
    error_values = std_values
    if log_y:
        if not np.all(np.isfinite(mean_values) & (mean_values > 0)):
            raise ValueError("log_y=True requires all mean values to be finite and positive.")
        if y_lim is not None and not all(np.isfinite(limit) and limit > 0 for limit in y_lim):
            raise ValueError("log_y=True requires positive, finite y-axis limits.")
        positive_floor = float(mean_values.min()) * 0.1
        bar_bottom = positive_floor if y_lim is None else min(positive_floor, *y_lim)
        lower_errors = np.minimum(std_values, mean_values - bar_bottom)
        error_values = np.vstack([lower_errors, std_values])

    fig, ax = plt.subplots(figsize=figsize)
    if log_y:
        ax.set_yscale("log")
    bars = ax.bar(
        x_positions,
        mean_values - bar_bottom,
        bottom=bar_bottom,
        width=0.67,
        yerr=error_values,
        capsize=5,
        color=colors,
        edgecolor="none",
        linewidth=0,
        error_kw={"elinewidth": 1.2, "capthick": 1.2},
    )
    if gradient_bars:
        apply_vertical_bar_gradients(
            ax,
            list(bars),
            colors,
            gradient_fraction=0.35,
            edge_linewidth=0,
        )

    if log_y and y_lim is None:
        # Bars on a logarithmic axis cannot start at zero.  Use the same
        # positive floor that bounds the lower error bars as the visible axis
        # baseline; otherwise Matplotlib's bar autoscaling can extend several
        # decades below the bars and make them appear truncated or floating.
        error_top = float(np.max(mean_values + std_values))
        log_span = np.log10(error_top / bar_bottom)
        upper_padding = 10.0 ** max(0.05 * log_span, 0.05)
        ax.set_ylim(bar_bottom, error_top * upper_padding)

    ax.set_xticks(x_positions)
    ax.set_xticklabels(
        summary_df[x_col],
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(
        y_label or f"Mean {metric}",
        fontsize=fontsize,
        fontweight="bold",
    )
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    if y_lim is not None:
        ax.set_ylim(*y_lim)
    elif y_max_iqr_factor is not None:
        finite_task_values = pd.to_numeric(
            task_values[metric],
            errors="coerce",
        ).to_numpy(dtype=float)
        finite_task_values = finite_task_values[
            np.isfinite(finite_task_values)
        ]
        first_quartile, third_quartile = np.percentile(
            finite_task_values,
            [25, 75],
        )
        upper_fence = third_quartile + y_max_iqr_factor * (
            third_quartile - first_quartile
        )
        upper_extents = mean_values + std_values
        robust_upper = max(
            0.0,
            min(float(np.max(upper_extents)), float(upper_fence)),
        )
        lower_limit = min(0.0, float(np.min(finite_task_values)))
        data_span = robust_upper - lower_limit
        if data_span <= 0:
            data_span = max(abs(robust_upper), abs(lower_limit), 1.0)
        padding = 0.06 * data_span
        displayed_lower = (
            lower_limit - padding if lower_limit < 0 else 0.0
        )
        ax.set_ylim(displayed_lower, robust_upper + padding)

    _, upper = ax.get_ylim()
    error_tops = mean_values + std_values
    has_clipped_upper_range = (
        y_lim is not None or y_max_iqr_factor is not None
    )
    if has_clipped_upper_range:
        for bar, row, error_top in zip(
            bars,
            summary_df.itertuples(index=False),
            error_tops,
        ):
            if error_top <= upper:
                continue
            ax.annotate(
                f"↑ {row.mean:.3g}",
                xy=(bar.get_x() + bar.get_width() / 2, upper),
                xytext=(0, -3),
                textcoords="offset points",
                ha="center",
                va="top",
                fontsize=fontsize - 2,
                fontweight="bold",
                clip_on=True,
            )

    value_labels = []
    if show_values:
        for bar, row, error_top in zip(
            bars, summary_df.itertuples(index=False), error_tops
        ):
            if has_clipped_upper_range and error_top > upper:
                continue
            label = ax.annotate(
                f"{row.mean:.2f} ± {row.std:.2f}",
                xy=(bar.get_x() + bar.get_width() / 2, error_top),
                xytext=(0, 4),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=fontsize - 2,
                clip_on=has_clipped_upper_range,
            )
            value_labels.append(label)

    plt.tight_layout()
    if value_labels:
        fig.draw_without_rendering()
        border_padding = 3 * fig.dpi / 72
        for label in value_labels:
            label_top = label.get_window_extent().y1
            if label_top + border_padding <= ax.bbox.y1:
                continue
            if has_clipped_upper_range:
                label.set_position((0, -4))
                label.set_verticalalignment("top")
                continue

            anchor_x, anchor_y = ax.transData.transform(label.xy)
            label_height_fraction = (label_top - anchor_y + border_padding) / ax.bbox.height
            if label_height_fraction < 1:
                # Expand the scale so the anchor leaves room for the label in pixels.
                top_y = ax.bbox.y0 + (anchor_y - ax.bbox.y0) / (1 - label_height_fraction)
                required_upper = ax.transData.inverted().transform((anchor_x, top_y))[1]
                ax.set_ylim(top=required_upper)

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(
                str(value)
                for value in (_selection_values(model) or ["all"])
            )
            file_name = (
                f"{model_name}_{metric}_hybridization_mean_std_comparison.png"
            )
        if exclude_pce_nll_outlier_folds:
            file_path = Path(file_name)
            file_name = file_path.with_stem(f"{file_path.stem}_excluded_highest")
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


def plot_model_performance_TOPSIS(
    df: pd.DataFrame,
    metrics: List[str],
    criteria_weights: Optional[List[float]] = None,
    criteria_types: Optional[List[int]] = None,
    model: Any = None,
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    tree_feature_importance: str = "MDI",
    include_kernel_config: bool = True,
    dataset_as_experiment_points: bool = True,
    figsize: tuple = (7, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Model",
    y_label: str = "TOPSIS score",
    x_tick_rotation: int = 35,
    y_lim: tuple = (0, 1.05),
    show_values: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
) -> pd.DataFrame:
    """
    Compare model configurations with TOPSIS using one or more metrics.

    ``df`` should be the master ``result_df`` produced by
    ``generate_master_results.build_master_performance_data``. Each metric is
    averaged before TOPSIS by exact model/FP/count/mixing configuration. Tree
    models, which have no kernel columns, remain one row per model. TOPSIS is
    then run on that mean table, with model configurations as alternatives and
    ``metrics`` as criteria. ``include_kernel_config`` is kept only for
    backward-compatible calls and does not collapse selected configurations.
    """
    if not metrics:
        raise ValueError("metrics must contain at least one metric name.")

    metrics = list(dict.fromkeys(metrics))
    if criteria_weights is None:
        criteria_weights = [1.0] * len(metrics)
    if len(criteria_weights) != len(metrics):
        raise ValueError("criteria_weights must have the same length as metrics.")

    if criteria_types is None:
        criteria_types = [
            1 if _metric_higher_is_better(metric) else -1
            for metric in metrics
        ]
    if len(criteria_types) != len(metrics):
        raise ValueError("criteria_types must have the same length as metrics.")
    if any(criteria_type not in {-1, 1} for criteria_type in criteria_types):
        raise ValueError("criteria_types values must be 1 or -1.")

    filtered_df = _filter_kernel_triples(df, kernel_triples, keep_missing=True)
    config_group_cols = ["model", "fp kernel", "count kernel", "mixing method"]

    metric_frames = []
    for metric in metrics:
        metric_df = _expand_master_scores_for_profile(
            filtered_df,
            metric=metric,
            model=model,
            fp_kernels=fp_kernels,
            count_kernels=count_kernels,
            mixing_methods=mixing_methods,
            tree_feature_importance=tree_feature_importance,
        )
        if metric_df.empty:
            raise ValueError(
                f"No {metric} values found for model={model} with "
                f"fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
                f"mixing_methods={mixing_methods}, and "
                f"kernel_triples={kernel_triples}."
            )

        group_cols = [
            column for column in config_group_cols if column in metric_df.columns
        ]
        if dataset_as_experiment_points:
            dataset_group_cols = [
                column
                for column in ["dataset", "target"] + group_cols
                if column in metric_df.columns
            ]
            metric_df = (
                metric_df.groupby(dataset_group_cols, dropna=False, as_index=False)[metric]
                .mean()
                .copy()
            )
        metric_df = (
            metric_df.groupby(group_cols, dropna=False, as_index=False)[metric]
            .mean()
            .copy()
        )
        metric_df["metric"] = metric
        metric_df["metric value"] = metric_df[metric]
        metric_frames.append(metric_df[group_cols + ["metric", "metric value"]])

    combined_df = pd.concat(metric_frames, ignore_index=True)
    index_cols = [
        column
        for column in config_group_cols
        if column in combined_df.columns
    ]
    missing_index_value = "__missing_kernel_config__"
    pivot_df = combined_df.copy()
    for column in index_cols:
        pivot_df[column] = pivot_df[column].where(
            pivot_df[column].notna(),
            missing_index_value,
        )
    plot_df = (
        pivot_df.pivot_table(
            index=index_cols,
            columns="metric",
            values="metric value",
            aggfunc="mean",
        )
        .reset_index()
    )
    plot_df = plot_df.replace(missing_index_value, np.nan)
    missing_metrics = [metric for metric in metrics if metric not in plot_df.columns]
    if missing_metrics:
        raise ValueError(
            "No TOPSIS values could be assembled for metrics: "
            + ", ".join(missing_metrics)
        )

    plot_df = plot_df.dropna(subset=metrics).copy()
    if len(plot_df) < 2:
        raise ValueError(
            "TOPSIS needs at least two model configurations with complete "
            "mean metric values."
        )

    plot_df["TOPSIS alternative"] = plot_df.apply(
        lambda row: _kernel_label(row, include_model=True),
        axis=1,
    )
    plot_df["model configuration"] = plot_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )

    topsis_input = plot_df.set_index("TOPSIS alternative")[metrics].astype(float)
    topsis_scores = run_topsis(
        topsis_input,
        criteria_weights=criteria_weights,
        criteria_types=criteria_types,
    )
    plot_df["TOPSIS_Score"] = plot_df["TOPSIS alternative"].map(topsis_scores)

    selected_models = _selection_values(model) or plot_df["model"].drop_duplicates().tolist()
    model_order = {str(model_name).lower(): idx for idx, model_name in enumerate(selected_models)}
    config_order_cols = [
        "model configuration",
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
    ]
    config_order = plot_df[config_order_cols].drop_duplicates(
        subset=["model configuration"]
    )
    config_order["sort_key"] = config_order.apply(
        lambda row: (
            *_model_config_sort_key(row, model_order),
            str(row.get("fp kernel", "")),
            str(row.get("count kernel", "")),
            str(row.get("mixing method", "")),
        ),
        axis=1,
    )
    order = (
        config_order.sort_values("sort_key", kind="mergesort")["model configuration"]
        .tolist()
    )
    order.extend(
        label
        for label in plot_df["model configuration"].drop_duplicates()
        if label not in order
    )

    order_lookup = {label: idx for idx, label in enumerate(order)}
    plot_df["_plot_order"] = plot_df["model configuration"].map(order_lookup)
    plot_df = (
        plot_df.sort_values("_plot_order", kind="stable")
        .drop(columns="_plot_order")
        .copy()
    )
    bar_palette = {
        label: _model_type_color(
            plot_df.loc[plot_df["model configuration"] == label, "model"].iloc[0]
        )
        for label in order
    }

    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(
        data=plot_df,
        x="model configuration",
        y="TOPSIS_Score",
        hue="model configuration",
        order=order,
        hue_order=order,
        palette=bar_palette,
        width=0.67,
        dodge=False,
        legend=False,
        errorbar=None,
        ax=ax,
    )

    if show_values:
        for patch in ax.patches:
            height = patch.get_height()
            if np.isnan(height):
                continue
            ax.text(
                patch.get_x() + patch.get_width() / 2,
                height + 0.01,
                f"{height:.2f}",
                ha="center",
                va="bottom",
                fontsize=fontsize - 2,
            )

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(
        order,
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    ax.set_ylim(*y_lim)
    plt.tight_layout()

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            metric_name = "_".join(metrics)
            file_name = f"{model_name}_{metric_name}_model_performance_TOPSIS.png"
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

    return plot_df


def plot_hybridization_topsis_comparison(
    df: pd.DataFrame,
    metrics: List[str],
    criteria_weights: Optional[List[float]] = None,
    criteria_types: Optional[List[int]] = None,
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    tree_feature_importance: str = "MDI",
    dataset_as_experiment_points: bool = True,
    figsize: tuple = (5, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Hybridization method",
    y_label: str = "TOPSIS score",
    x_tick_rotation: int = 0,
    y_lim: tuple = (0, 1.05),
    show_values: bool = True,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
) -> pd.DataFrame:
    """
    Compare hybridization methods with TOPSIS using one or more metrics.

    ``df`` should be the master ``result_df`` produced by
    ``generate_master_results.build_master_performance_data``. Each metric is
    averaged for every exact model/FP/count/mixing configuration first. TOPSIS
    is then run on that configuration-mean table, with configurations as
    alternatives and ``metrics`` as the criteria. The bar plot summarizes
    those configuration TOPSIS scores by hybridization method.

    ``criteria_weights`` must match ``metrics``; equal weights are used when it
    is omitted. ``criteria_types`` uses 1 for benefit criteria and -1 for cost
    criteria. When omitted, directions are inferred from
    ``_metric_higher_is_better``.
    """
    if not metrics:
        raise ValueError("metrics must contain at least one metric name.")

    metrics = list(dict.fromkeys(metrics))
    if criteria_weights is None:
        criteria_weights = [1.0] * len(metrics)
    if len(criteria_weights) != len(metrics):
        raise ValueError("criteria_weights must have the same length as metrics.")

    if criteria_types is None:
        criteria_types = [
            1 if _metric_higher_is_better(metric) else -1
            for metric in metrics
        ]
    if len(criteria_types) != len(metrics):
        raise ValueError("criteria_types must have the same length as metrics.")
    if any(criteria_type not in {-1, 1} for criteria_type in criteria_types):
        raise ValueError("criteria_types values must be 1 or -1.")

    filtered_df = _filter_kernel_triples(df, kernel_triples, keep_missing=False)
    metric_frames = []
    config_group_cols = [
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
    ]

    for metric in metrics:
        metric_df = _expand_master_scores_for_profile(
            filtered_df,
            metric=metric,
            model=model,
            fp_kernels=fp_kernels,
            count_kernels=count_kernels,
            mixing_methods=mixing_methods,
            tree_feature_importance=tree_feature_importance,
        )
        metric_df = metric_df.dropna(
            subset=["fp kernel", "count kernel", "mixing method"]
        ).copy()
        if metric_df.empty:
            raise ValueError(
                f"No {metric} values found for model={model} with "
                f"fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
                f"mixing_methods={mixing_methods}, and "
                f"kernel_triples={kernel_triples}."
            )

        group_cols = [
            column for column in config_group_cols if column in metric_df.columns
        ]
        if dataset_as_experiment_points:
            dataset_group_cols = [
                column
                for column in ["dataset", "target"] + group_cols
                if column in metric_df.columns
            ]
            metric_df = (
                metric_df.groupby(dataset_group_cols, dropna=False, as_index=False)[metric]
                .mean()
                .copy()
            )
        metric_df = (
            metric_df.groupby(group_cols, dropna=False, as_index=False)[metric]
            .mean()
            .copy()
        )
        metric_df["metric"] = metric
        metric_df["metric value"] = metric_df[metric]
        metric_frames.append(metric_df[group_cols + ["metric", "metric value"]])

    combined_df = pd.concat(metric_frames, ignore_index=True)
    index_cols = [
        column
        for column in config_group_cols
        if column in combined_df.columns
    ]
    metric_matrix_df = (
        combined_df.pivot_table(
            index=index_cols,
            columns="metric",
            values="metric value",
            aggfunc="mean",
        )
        .reset_index()
    )
    missing_metrics = [metric for metric in metrics if metric not in metric_matrix_df.columns]
    if missing_metrics:
        raise ValueError(
            "No TOPSIS values could be assembled for metrics: "
            + ", ".join(missing_metrics)
        )

    plot_df = metric_matrix_df.dropna(subset=metrics).copy()
    if plot_df.empty or plot_df["mixing method"].nunique(dropna=True) < 2:
        raise ValueError(
            "TOPSIS needs at least two hybridization methods with complete "
            "configuration-mean metric values."
        )
    plot_df["configuration"] = plot_df.apply(
        lambda row: _kernel_label(row, include_model=True),
        axis=1,
    )
    topsis_input = plot_df.set_index("configuration")[metrics].astype(float)
    topsis_scores = run_topsis(
        topsis_input,
        criteria_weights=criteria_weights,
        criteria_types=criteria_types,
    )
    plot_df["TOPSIS_Score"] = plot_df["configuration"].map(topsis_scores)
    plot_df["hybridization method"] = plot_df["mixing method"].map(
        _mixing_method_label
    )

    selected_models = _selection_values(model)
    include_model = selected_models is None or len(selected_models) > 1
    x_col = "model hybridization method" if include_model else "hybridization method"
    if include_model:
        plot_df[x_col] = (
            plot_df["model"].map(_display_model_name)
            + "\n"
            + plot_df["hybridization method"].astype(str)
        )

    selected_mixes = _selection_values(mixing_methods) or globals()["mixing_methods"]
    selected_models = selected_models or plot_df["model"].drop_duplicates().tolist()
    method_order = {str(method).lower(): idx for idx, method in enumerate(selected_mixes)}
    model_order = {str(model_name).lower(): idx for idx, model_name in enumerate(selected_models)}

    config_order = plot_df[[x_col, "model", "mixing method"]].drop_duplicates(subset=[x_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: (
            *_model_order_sort_key(row["model"], model_order),
            method_order.get(str(row["mixing method"]).lower(), len(method_order)),
            str(row["mixing method"]),
        ),
        axis=1,
    )
    config_order = config_order.sort_values("sort_key", kind="mergesort")
    order = config_order[x_col].tolist()
    order.extend(label for label in plot_df[x_col].drop_duplicates() if label not in order)

    summary_group_cols = list(dict.fromkeys([
        x_col,
        "hybridization method",
        "model",
        "mixing method",
    ]))
    summary_df = (
        plot_df.groupby(summary_group_cols, dropna=False)["TOPSIS_Score"]
        .agg(["mean", "std", "count"])
        .reset_index()
        .rename(columns={
            "mean": "TOPSIS_Score_mean",
            "std": "TOPSIS_Score_std",
            "count": "TOPSIS_Score_count",
        })
    )
    summary_df["TOPSIS_Score_std"] = summary_df["TOPSIS_Score_std"].fillna(0.0)

    order_lookup = {label: idx for idx, label in enumerate(order)}
    summary_df["_plot_order"] = summary_df[x_col].map(order_lookup)
    summary_df = (
        summary_df.sort_values("_plot_order", kind="stable")
        .drop(columns="_plot_order")
        .copy()
    )
    plot_df = plot_df.join(
        summary_df.set_index(x_col)[
            ["TOPSIS_Score_mean", "TOPSIS_Score_std", "TOPSIS_Score_count"]
        ],
        on=x_col,
    )

    fallback_colors = sns.color_palette("Set2", n_colors=max(len(order), 1))
    bar_palette = {}
    for idx, (_, row) in enumerate(config_order.iterrows()):
        method = str(row["mixing method"])
        bar_palette[row[x_col]] = HYBRIDIZATION_METHOD_COLORS.get(
            method,
            fallback_colors[idx % len(fallback_colors)],
        )

    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(
        data=summary_df,
        x=x_col,
        y="TOPSIS_Score_mean",
        hue=x_col,
        order=order,
        hue_order=order,
        palette=bar_palette,
        width=0.67,
        dodge=False,
        legend=False,
        errorbar=None,
        ax=ax,
    )

    summary_by_label = summary_df.set_index(x_col)
    max_label_y = None
    for patch, label in zip(ax.patches, order):
        if label not in summary_by_label.index:
            continue
        mean_value = float(summary_by_label.loc[label, "TOPSIS_Score_mean"])
        std_value = float(summary_by_label.loc[label, "TOPSIS_Score_std"])
        x_position = patch.get_x() + patch.get_width() / 2
        ax.errorbar(
            x_position,
            mean_value,
            yerr=std_value,
            fmt="none",
            ecolor="black",
            elinewidth=1.4,
            capsize=4,
            capthick=1.4,
            zorder=4,
        )
        label_y = mean_value + std_value + 0.015
        max_label_y = label_y if max_label_y is None else max(max_label_y, label_y)

    if show_values:
        for patch, label in zip(ax.patches, order):
            if label not in summary_by_label.index:
                continue
            mean_value = float(summary_by_label.loc[label, "TOPSIS_Score_mean"])
            std_value = float(summary_by_label.loc[label, "TOPSIS_Score_std"])
            ax.text(
                patch.get_x() + patch.get_width() / 2,
                mean_value + std_value + 0.015,
                f"{mean_value:.2f} +/- {std_value:.2f}",
                ha="center",
                va="bottom",
                fontsize=fontsize - 2,
            )

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(
        order,
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    ax.set_ylim(*y_lim)
    if max_label_y is not None:
        bottom, top = ax.get_ylim()
        ax.set_ylim(bottom, max(top, max_label_y + 0.08))
    plt.tight_layout()

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            metric_name = "_".join(metrics)
            file_name = f"{model_name}_{metric_name}_hybridization_topsis_barplot.png"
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


def _rank_percentile_matrix(
    score_matrix: pd.DataFrame,
    higher_is_better: bool,
) -> pd.DataFrame:
    rank_matrix = score_matrix.rank(
        axis=1,
        ascending=not higher_is_better,
        method="min",
    )
    valid_counts = score_matrix.notna().sum(axis=1).replace(0, np.nan)
    return rank_matrix.div(valid_counts, axis=0)


def _profile_task_columns(profile_df: pd.DataFrame) -> List[str]:
    task_cols = [column for column in ["dataset", "target"] if column in profile_df.columns]
    if not task_cols:
        raise ValueError("profile_df must contain at least a dataset or target column.")
    return task_cols


def _profile_index_columns(
    profile_df: pd.DataFrame,
    include_repeat: bool,
) -> List[str]:
    index_cols = _profile_task_columns(profile_df)
    if include_repeat and "repeat" in profile_df.columns:
        index_cols = index_cols + ["repeat"]
    return index_cols


def _hybridization_profile_index_columns(
    profile_df: pd.DataFrame,
    include_repeat: bool,
) -> List[str]:
    index_cols = _profile_index_columns(profile_df, include_repeat=include_repeat)
    for column in ["fp kernel", "count kernel"]:
        if column in profile_df.columns and column not in index_cols:
            index_cols.append(column)
    return index_cols


def _aggregate_profile_repeats(
    profile_df: pd.DataFrame,
    metric: str,
) -> pd.DataFrame:
    group_cols = [
        column
        for column in [
            "dataset",
            "target",
            "kernel",
            "model",
            "fp kernel",
            "count kernel",
            "mixing method",
        ]
        if column in profile_df.columns
    ]
    return (
        profile_df.groupby(group_cols, dropna=False, as_index=False)[metric]
        .mean()
        .copy()
    )


def _cat_gp_percentile_rank_matrix(
    profile_df: pd.DataFrame,
    metric: str,
    higher_is_better: bool,
    index_cols: List[str],
) -> pd.DataFrame:
    ranked_df = profile_df.copy()
    task_cols = _profile_task_columns(ranked_df)
    ranked_df["rank_repeat"] = ranked_df.groupby(
        task_cols,
        dropna=False,
    )[metric].rank(
        ascending=not higher_is_better,
        method="min",
    )
    max_rank = ranked_df.groupby(
        task_cols,
        dropna=False,
    )["rank_repeat"].transform("max")
    ranked_df["percentile_rank_repeat"] = ranked_df["rank_repeat"].div(
        max_rank.replace(0, np.nan)
    )

    return ranked_df.pivot_table(
        index=index_cols,
        columns="kernel",
        values="percentile_rank_repeat",
        aggfunc="first",
    )


def _profile_score_matrix(
    profile_df: pd.DataFrame,
    metric: str,
    index_cols: List[str],
) -> pd.DataFrame:
    return profile_df.pivot_table(
        index=index_cols,
        columns="kernel",
        values=metric,
        aggfunc="first",
    )


def _profile_curve_from_percentiles(
    percentiles: pd.Series,
    tau_grid: np.ndarray,
) -> Optional[np.ndarray]:
    values = percentiles.dropna().to_numpy(dtype=float)
    if len(values) == 0:
        return None

    return np.array([(values <= tau).mean() for tau in tau_grid], dtype=float)


def _profile_curves(
    percentile_matrix: pd.DataFrame,
    tau_grid: np.ndarray,
) -> Dict[str, np.ndarray]:
    curves = {}
    for kernel_name in percentile_matrix.columns:
        curve = _profile_curve_from_percentiles(
            percentile_matrix[kernel_name],
            tau_grid,
        )
        if curve is not None:
            curves[kernel_name] = curve

    return curves


def _repeat_profile_error_bands(
    profile_df: pd.DataFrame,
    metric: str,
    higher_is_better: bool,
    tau_grid: np.ndarray,
    error_band_stat: str,
) -> Dict[str, np.ndarray]:
    error_band_stat = error_band_stat.lower()
    if error_band_stat not in {"std", "sem"}:
        raise ValueError("error_band_stat must be either 'std' or 'sem'.")

    curves_by_kernel = {}
    if "repeat" not in profile_df.columns:
        return curves_by_kernel

    index_cols = _profile_index_columns(profile_df, include_repeat=False)
    for _, repeat_df in profile_df.groupby("repeat", dropna=False):
        repeat_percentile_matrix = _cat_gp_percentile_rank_matrix(
            repeat_df,
            metric,
            higher_is_better,
            index_cols,
        )
        repeat_curves = _profile_curves(repeat_percentile_matrix, tau_grid)
        for kernel_name, curve in repeat_curves.items():
            curves_by_kernel.setdefault(kernel_name, []).append(curve)

    error_bands = {}
    for kernel_name, curves in curves_by_kernel.items():
        curve_matrix = np.vstack(curves)
        if curve_matrix.shape[0] <= 1:
            error_bands[kernel_name] = np.zeros(curve_matrix.shape[1])
            continue

        error = np.nanstd(curve_matrix, axis=0, ddof=1)
        if error_band_stat == "sem":
            error = error / np.sqrt(curve_matrix.shape[0])
        error_bands[kernel_name] = error

    return error_bands


def _hybridization_repeat_profile_error_bands(
    profile_df: pd.DataFrame,
    metric: str,
    higher_is_better: bool,
    tau_grid: np.ndarray,
    error_band_stat: str,
) -> Dict[str, np.ndarray]:
    error_band_stat = error_band_stat.lower()
    if error_band_stat not in {"std", "sem"}:
        raise ValueError("error_band_stat must be either 'std' or 'sem'.")

    curves_by_method = {}
    if "repeat" not in profile_df.columns:
        return curves_by_method

    index_cols = _hybridization_profile_index_columns(
        profile_df,
        include_repeat=False,
    )
    for _, repeat_df in profile_df.groupby("repeat", dropna=False):
        repeat_percentile_matrix = _cat_gp_percentile_rank_matrix(
            repeat_df,
            metric,
            higher_is_better,
            index_cols,
        )
        repeat_curves = _profile_curves(repeat_percentile_matrix, tau_grid)
        for method_name, curve in repeat_curves.items():
            curves_by_method.setdefault(method_name, []).append(curve)

    error_bands = {}
    for method_name, curves in curves_by_method.items():
        curve_matrix = np.vstack(curves)
        if curve_matrix.shape[0] <= 1:
            error_bands[method_name] = np.zeros(curve_matrix.shape[1])
            continue

        error = np.nanstd(curve_matrix, axis=0, ddof=1)
        if error_band_stat == "sem":
            error = error / np.sqrt(curve_matrix.shape[0])
        error_bands[method_name] = error

    return error_bands


def _profile_auc_dataframe(
    profile_df: pd.DataFrame,
    aucs: Dict[str, float],
    sorted_names: List[str],
    metric: str,
) -> pd.DataFrame:
    metadata_cols = ["kernel", "model", "fp kernel", "count kernel", "mixing method"]
    optional_metadata_cols = ["feature stability source", "tree feature importance"]
    metadata_cols.extend(
        column for column in optional_metadata_cols if column in profile_df.columns
    )
    metadata = (
        profile_df[metadata_cols]
        .drop_duplicates(subset=["kernel"])
        .set_index("kernel")
    )
    rows = []

    for rank, kernel_name in enumerate(sorted_names, start=1):
        meta = metadata.loc[kernel_name]
        fp_kernel = meta["fp kernel"]
        count_kernel = meta["count kernel"]
        kernel_combination = (
            None
            if pd.isna(fp_kernel) or pd.isna(count_kernel)
            else f"{fp_kernel}-{count_kernel}"
        )

        row = {
            "rank": rank,
            "metric": metric,
            "model": meta["model"],
            "fp kernel": fp_kernel,
            "count kernel": count_kernel,
            "mixing method": meta["mixing method"],
            "auc": aucs[kernel_name],
        }
        for column in optional_metadata_cols:
            if column in metadata.columns:
                row[column] = meta[column]
        rows.append(row)

    return pd.DataFrame(rows)


def _hybridization_profile_auc_dataframe(
    profile_df: pd.DataFrame,
    aucs: Dict[str, float],
    sorted_names: List[str],
    metric: str,
) -> pd.DataFrame:
    metadata_cols = ["kernel", "model", "mixing method"]
    metadata = (
        profile_df[metadata_cols]
        .drop_duplicates(subset=["kernel"])
        .set_index("kernel")
    )
    fp_kernel_values = sorted(
        profile_df["fp kernel"].dropna().astype(str).unique().tolist()
    )
    count_kernel_values = sorted(
        profile_df["count kernel"].dropna().astype(str).unique().tolist()
    )
    rows = []

    for rank, method_name in enumerate(sorted_names, start=1):
        meta = metadata.loc[method_name]
        rows.append({
            "rank": rank,
            "metric": metric,
            "model": meta["model"],
            "fp kernel": np.nan,
            "count kernel": np.nan,
            "mixing method": meta["mixing method"],
            "hybridization method": method_name,
            "auc": aucs[method_name],
            "profile grouping": "hybridization method",
            "fp kernels": fp_kernel_values,
            "count kernels": count_kernel_values,
            "n_profile_points": profile_df.loc[
                profile_df["kernel"] == method_name
            ].shape[0],
        })

    return pd.DataFrame(rows)


def _profile_scores_from_master_data(
    df: pd.DataFrame,
    metric: str,
    model: Any,
    fp_kernels: Any,
    count_kernels: Any,
    mixing_methods: Any,
    kernel_triples: Any,
    tree_feature_importance: str,
    tolerance_percent: Optional[float] = None,
    p_statistics: bool = False,
    top_n: bool = False,
) -> pd.DataFrame:
    """Select and expand the underlying scores used in profile comparisons."""
    top_n_by_task = (
        _infer_top_n_by_task(df, kernel_triples=kernel_triples)
        if top_n
        else None
    )
    df = _filter_kernel_triples(df, kernel_triples, keep_missing=True)
    return _expand_master_scores_for_profile(
        df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        tree_feature_importance=tree_feature_importance,
        tolerance_percent=tolerance_percent,
        p_statistics=p_statistics,
        top_n_by_task=top_n_by_task,
    )


def _calculate_performance_profile_results(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    tree_feature_importance: str = "MDI",
    dataset_as_experiment_points: bool = False,
    show_error_band: bool = False,
    error_band_stat: str = "std",
    tolerance_percent: Optional[float] = None,
    p_statistics: bool = False,
    top_n: bool = False,
) -> Dict[str, Any]:
    """Calculate model/kernel profile curves and AUCs without plotting."""
    profile_df = _profile_scores_from_master_data(
        df=df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        kernel_triples=kernel_triples,
        tree_feature_importance=tree_feature_importance,
        tolerance_percent=tolerance_percent,
        p_statistics=p_statistics,
        top_n=top_n,
    )
    if profile_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} "
            f"with fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
            f"mixing_methods={mixing_methods}, and kernel_triples={kernel_triples}."
        )

    higher_is_better = _metric_higher_is_better(metric)
    if show_error_band:
        dataset_as_experiment_points = True

    profile_rank_df = profile_df
    if dataset_as_experiment_points:
        profile_rank_df = _aggregate_profile_repeats(profile_df, metric)

    include_repeat = not dataset_as_experiment_points
    profile_index_cols = _profile_index_columns(
        profile_rank_df,
        include_repeat=include_repeat,
    )
    profile_score_matrix = _profile_score_matrix(
        profile_rank_df,
        metric,
        profile_index_cols,
    )
    percentile_matrix = _cat_gp_percentile_rank_matrix(
        profile_rank_df,
        metric,
        higher_is_better,
        profile_index_cols,
    )

    tau_grid = np.linspace(0, 1, max(len(percentile_matrix), 2))
    curves = _profile_curves(percentile_matrix, tau_grid)
    error_bands = (
        _repeat_profile_error_bands(
            profile_df,
            metric,
            higher_is_better,
            tau_grid,
            error_band_stat,
        )
        if show_error_band
        else {}
    )
    aucs = {
        kernel_name: auc(tau_grid, percentages)
        for kernel_name, percentages in curves.items()
    }
    sorted_names = [
        kernel_name
        for kernel_name, _ in sorted(aucs.items(), key=lambda item: item[1], reverse=True)
    ]

    return {
        "auc_df": _profile_auc_dataframe(
            profile_df,
            aucs,
            sorted_names,
            metric,
        ),
        "profile_df": profile_df,
        "profile_score_matrix": profile_score_matrix,
        "higher_is_better": higher_is_better,
        "tau_grid": tau_grid,
        "curves": curves,
        "error_bands": error_bands,
        "aucs": aucs,
        "sorted_names": sorted_names,
    }


def calculate_performance_profile_auc(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    tree_feature_importance: str = "MDI",
    dataset_as_experiment_points: bool = False,
    show_error_band: bool = False,
    error_band_stat: str = "std",
    tolerance_percent: Optional[float] = None,
    p_statistics: bool = False,
    top_n: bool = False,
) -> pd.DataFrame:
    """
    Calculate profile AUC rows directly from master performance data.

    This is the non-plotting counterpart of ``performance_plot_with_ranks``.
    The model/kernel filters define the cases ranked against one another.
    """
    results = _calculate_performance_profile_results(
        df=df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        kernel_triples=kernel_triples,
        tree_feature_importance=tree_feature_importance,
        tolerance_percent=tolerance_percent,
        p_statistics=p_statistics,
        top_n=top_n,
        dataset_as_experiment_points=dataset_as_experiment_points,
        show_error_band=show_error_band,
        error_band_stat=error_band_stat,
    )
    return results["auc_df"].copy()


def performance_plot_with_ranks(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    tree_feature_importance: str = "MDI",
    p_threshold: float = 0.05,
    title: Optional[str] = None,
    show: bool = True,
    high_quality: bool = True,
    dataset_as_experiment_points: bool = False,
    show_error_band: bool = False,
    error_band_stat: str = "std",
    error_band_alpha: float = 0.18,
    fontsize: float = 12,
    figsize: tuple = (7, 5),
    legend_ncols: Optional[int] = None,
    legend_nrows: Optional[int] = None,
    plot_profile: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = "performance_profile.png",
    tolerance_percent: Optional[float] = None,
    p_statistics: bool = False,
    top_n: bool = False,
):
    """
    Plot model/kernel performance profiles from the master result dataset.

    Following the cat_gp profile code, each row is one
    ``dataset * target * seed/fold`` repeat for a model/kernel. Percentile
    ranks are computed within each ``dataset * target`` task using all selected
    model/kernel repeats, then the plotted profile is the CDF of those ranks.
    Returns a DataFrame with one AUC row per model/kernel combination.

    For exact GP kernel choices, pass ``kernel_triples`` as one triple, a list
    of ``(fp_kernel, count_kernel, mixing_method)`` triples, or a dictionary
    mapping each model name to its own triple selection. The older separate
    ``fp_kernels``, ``count_kernels``, and ``mixing_methods`` filters are still
    supported.

    If ``dataset_as_experiment_points`` is True, the main profile first averages
    seed/fold scores within each dataset/target so each target contributes one
    profile point. If ``show_error_band`` is True, this dataset-level mode is
    used and the shaded band is the std/sem across seed/fold repeat profiles.
    Set ``plot_profile=False`` to calculate and return AUC rows without creating
    a figure. For calculation-only callers, ``calculate_performance_profile_auc``
    is the clearer public entry point.
    ``legend_ncols`` and ``legend_nrows`` control the legend layout above the
    plot. If both are omitted, up to three columns are used.

    Use ``metric="feature_stability"`` to rank the mixed feature-stability
    metric used by ``plot_model_feature_importance_stability_comparison``:
    GP-style models use ``lengthscale_kendalls_w`` and tree models use MDI or
    SHAP stability according to ``tree_feature_importance``. When
    ``tolerance_percent`` is provided, stability is recalculated from the raw
    fold-level values using percentage-based practical ties. With
    ``p_statistics=True``, paired tests at p=0.05 are used instead.
    With ``top_n=True``, each task counts the feature lengthscales in its
    selected SK. Every seed/fold independently retains that many top-ranked
    tree or bitwise GP features before exact Kendall's W is calculated; SK GP
    stability stays unchanged.
    """
    profile_results = _calculate_performance_profile_results(
        df=df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        kernel_triples=kernel_triples,
        tree_feature_importance=tree_feature_importance,
        tolerance_percent=tolerance_percent,
        p_statistics=p_statistics,
        top_n=top_n,
        dataset_as_experiment_points=dataset_as_experiment_points,
        show_error_band=show_error_band,
        error_band_stat=error_band_stat,
    )
    auc_df = profile_results["auc_df"]
    if not plot_profile:
        return auc_df

    profile_score_matrix = profile_results["profile_score_matrix"]
    higher_is_better = profile_results["higher_is_better"]
    linn = profile_results["tau_grid"]
    all_percentages = profile_results["curves"]
    error_bands = profile_results["error_bands"]
    aucs = profile_results["aucs"]
    sorted_names = profile_results["sorted_names"]


    groups_of_same_ranks = []
    curr_l = [0]
    alternative = "greater" if higher_is_better else "less"
    for i in range(len(sorted_names)):
        if i == len(sorted_names) - 1:
            if len(curr_l) >= 2:
                groups_of_same_ranks.append(curr_l)
            continue

        paired_scores = profile_score_matrix[
            [sorted_names[i], sorted_names[i + 1]]
        ].dropna()
        if paired_scores.empty:
            continue

        try:
            _, p = wilcoxon(
                paired_scores[sorted_names[i]],
                paired_scores[sorted_names[i + 1]],
                alternative=alternative,
            )
        except ValueError:
            p = 1.0

        if p < p_threshold:
            if len(curr_l) >= 2:
                groups_of_same_ranks.append(curr_l)
            curr_l = [i + 1]
        else:
            curr_l.append(i + 1)

    fig, ax = plt.subplots(figsize=figsize)
    colors = sns.color_palette("tab20", n_colors=max(len(sorted_names), 1))

    for color, kernel_name in zip(colors, sorted_names):
        curve = np.asarray(all_percentages[kernel_name], dtype=float)
        ax.plot(
            linn,
            curve,
            color=color,
            label=f"{kernel_name}, {aucs[kernel_name]:.2f}",
        )
        if kernel_name in error_bands:
            error = np.asarray(error_bands[kernel_name], dtype=float)
            ax.fill_between(
                linn,
                np.clip(curve - error, 0, 1),
                np.clip(curve + error, 0, 1),
                color=color,
                alpha=error_band_alpha,
                linewidth=0,
            )

    if legend_ncols is not None and legend_ncols < 1:
        raise ValueError("legend_ncols must be at least 1.")
    if legend_nrows is not None and legend_nrows < 1:
        raise ValueError("legend_nrows must be at least 1.")

    if legend_ncols is None:
        if legend_nrows is None:
            legend_ncols = max(1, min(3, len(sorted_names)))
        else:
            legend_ncols = int(np.ceil(len(sorted_names) / legend_nrows))

    legend = ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=legend_ncols,
        borderaxespad=0,
        frameon=False,
        fontsize=fontsize,
    )

    fig.canvas.draw()

    ax.set_xlabel(r"$\tau$", fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(r"$p_i(\tau)$", fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(
            title or f"{model} {metric} performance profile",
            fontsize=fontsize+2,
            fontweight="bold"
        )
    ax.yaxis.set_tick_params(labelsize=fontsize-2)
    ax.xaxis.set_tick_params(labelsize=fontsize-2)

    fig.canvas.draw()
    for group_rank in groups_of_same_ranks:
        add_legend_box(group_rank, legend, linewidth=1.2, alpha=1.0, pad=3)

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            file_name = f"{model}_{metric}_performance_profile.png"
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

    return auc_df


def performance_plot_hybridization_with_ranks(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    p_threshold: float = 0.05,
    title: Optional[str] = None,
    show: bool = True,
    high_quality: bool = True,
    dataset_as_experiment_points: bool = False,
    show_error_band: bool = False,
    error_band_stat: str = "std",
    error_band_alpha: float = 0.18,
    fontsize: float = 12,
    figsize: tuple = (7, 5),
    legend_ncols: Optional[int] = None,
    legend_nrows: Optional[int] = None,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = "hybridization_performance_profile.png",
):
    """
    Plot performance profiles comparing hybridization methods.

    Unlike ``performance_plot_with_ranks``, this treats selected FP/count
    kernel combinations as experiment points together with datasets, targets,
    and seed/fold repeats. The returned DataFrame therefore contains one AUC
    row per hybridization method instead of one AUC per exact kernel
    combination.
    """
    df = _filter_kernel_triples(df, kernel_triples, keep_missing=False)
    profile_df = _expand_master_scores_for_profile(
        df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
    )
    profile_df = profile_df.dropna(
        subset=["fp kernel", "count kernel", "mixing method"]
    ).copy()
    if profile_df.empty:
        raise ValueError(
            f"No {metric} seed/fold scores found for model={model} "
            f"with fp_kernels={fp_kernels}, count_kernels={count_kernels}, "
            f"mixing_methods={mixing_methods}, and kernel_triples={kernel_triples}."
        )

    selected_models = _selection_values(model)
    include_model = selected_models is None or len(selected_models) > 1
    profile_df["hybridization method"] = profile_df["mixing method"].map(
        _mixing_method_label
    )
    if include_model:
        profile_df["kernel"] = (
            profile_df["model"].map(_display_model_name)
            + ": "
            + profile_df["hybridization method"].astype(str)
        )
    else:
        profile_df["kernel"] = profile_df["hybridization method"]

    higher_is_better = _metric_higher_is_better(metric)

    if show_error_band:
        dataset_as_experiment_points = True

    profile_rank_df = profile_df
    if dataset_as_experiment_points:
        profile_rank_df = _aggregate_profile_repeats(profile_df, metric)

    include_repeat = not dataset_as_experiment_points
    profile_index_cols = _hybridization_profile_index_columns(
        profile_rank_df,
        include_repeat=include_repeat,
    )
    profile_score_matrix = _profile_score_matrix(
        profile_rank_df,
        metric,
        profile_index_cols,
    )
    percentile_matrix = _cat_gp_percentile_rank_matrix(
        profile_rank_df,
        metric,
        higher_is_better,
        profile_index_cols,
    )

    linn = np.linspace(0, 1, max(len(percentile_matrix), 2))
    all_percentages = _profile_curves(percentile_matrix, linn)
    error_bands = (
        _hybridization_repeat_profile_error_bands(
            profile_df,
            metric,
            higher_is_better,
            linn,
            error_band_stat,
        )
        if show_error_band
        else {}
    )

    aucs = {
        method_name: auc(linn, percentages)
        for method_name, percentages in all_percentages.items()
    }
    sorted_names = [
        method_name
        for method_name, _ in sorted(aucs.items(), key=lambda x: x[1], reverse=True)
    ]
    auc_df = _hybridization_profile_auc_dataframe(
        profile_df,
        aucs,
        sorted_names,
        metric,
    )

    groups_of_same_ranks = []
    curr_l = [0]
    alternative = "greater" if higher_is_better else "less"
    for i in range(len(sorted_names)):
        if i == len(sorted_names) - 1:
            if len(curr_l) >= 2:
                groups_of_same_ranks.append(curr_l)
            continue

        paired_scores = profile_score_matrix[
            [sorted_names[i], sorted_names[i + 1]]
        ].dropna()
        if paired_scores.empty:
            continue

        try:
            _, p = wilcoxon(
                paired_scores[sorted_names[i]],
                paired_scores[sorted_names[i + 1]],
                alternative=alternative,
            )
        except ValueError:
            p = 1.0

        if p < p_threshold:
            if len(curr_l) >= 2:
                groups_of_same_ranks.append(curr_l)
            curr_l = [i + 1]
        else:
            curr_l.append(i + 1)

    method_lookup = (
        profile_df[["kernel", "mixing method"]]
        .drop_duplicates(subset=["kernel"])
        .set_index("kernel")["mixing method"]
        .to_dict()
    )

    fig, ax = plt.subplots(figsize=figsize)
    fallback_colors = sns.color_palette("Set2", n_colors=max(len(sorted_names), 1))
    for idx, method_name in enumerate(sorted_names):
        mix_method = str(method_lookup.get(method_name, method_name))
        color = HYBRIDIZATION_METHOD_COLORS.get(
            mix_method,
            fallback_colors[idx % len(fallback_colors)],
        )
        curve = np.asarray(all_percentages[method_name], dtype=float)
        ax.plot(
            linn,
            curve,
            color=color,
            label=f"{method_name}, {aucs[method_name]:.2f}",
        )
        if method_name in error_bands:
            error = np.asarray(error_bands[method_name], dtype=float)
            ax.fill_between(
                linn,
                np.clip(curve - error, 0, 1),
                np.clip(curve + error, 0, 1),
                color=color,
                alpha=error_band_alpha,
                linewidth=0,
            )

    if legend_ncols is not None and legend_ncols < 1:
        raise ValueError("legend_ncols must be at least 1.")
    if legend_nrows is not None and legend_nrows < 1:
        raise ValueError("legend_nrows must be at least 1.")

    if legend_ncols is None:
        if legend_nrows is None:
            legend_ncols = max(1, min(3, len(sorted_names)))
        else:
            legend_ncols = int(np.ceil(len(sorted_names) / legend_nrows))

    legend = ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=legend_ncols,
        borderaxespad=0,
        frameon=False,
        fontsize=fontsize,
    )

    fig.canvas.draw()

    ax.set_xlabel(r"$\tau$", fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(r"$p_i(\tau)$", fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2, fontweight="bold")
    ax.yaxis.set_tick_params(labelsize=fontsize - 2)
    ax.xaxis.set_tick_params(labelsize=fontsize - 2)

    fig.canvas.draw()
    for group_rank in groups_of_same_ranks:
        add_legend_box(group_rank, legend, linewidth=1.2, alpha=1.0, pad=3)

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            file_name = f"{model_name}_{metric}_hybridization_performance_profile.png"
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

    return auc_df


def plot_profile_auc_heatmap(
    df: pd.DataFrame,
    model: Any = None,
    fp_kernels: Any = None,
    count_kernels: Any = None,
    mixing_methods: Any = None,
    kernel_triples: Any = None,
    metric: str = "r2",
    auc_column: str = "auc",
    tree_feature_importance: str = "MDI",
    plot_profile: bool = False,
    profile_options: Optional[Dict[str, Any]] = None,
    figsize: tuple = (12, 4),
    title: Optional[str] = None,
    vmin: float = 0,
    vmax: float = 1,
    fontsize: int = 12,
    show: bool = True,
    high_quality: bool = True,
    plot_heatmap: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = "profile_auc_heatmap.png",
) -> pd.DataFrame:
    """
    Calculate profile AUCs from master results and draw a heatmap.

    Rows are hybridization methods and columns are FP/count kernel combinations.
    Set ``plot_profile=True`` to also draw the performance-profile curves;
    ``profile_options`` customizes that optional profile plot.
    """
    auc_df = _profile_auc_from_master_data(
        df=df,
        metric=metric,
        model=model,
        fp_kernels=fp_kernels,
        count_kernels=count_kernels,
        mixing_methods=mixing_methods,
        kernel_triples=kernel_triples,
        tree_feature_importance=tree_feature_importance,
        plot_profile=plot_profile,
        profile_options={
            "show": show,
            "high_quality": high_quality,
            "save_dir": save_dir,
            **dict(profile_options or {}),
        },
    )
    required_columns = {
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
        auc_column,
    }
    missing_columns = required_columns.difference(auc_df.columns)
    if missing_columns:
        raise ValueError(
            "Calculated profile results are missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    plot_df = auc_df.copy()
    plot_df = _filter_selection(plot_df, "model", model)
    plot_df = _filter_selection(plot_df, "fp kernel", fp_kernels)
    plot_df = _filter_selection(plot_df, "count kernel", count_kernels)
    plot_df = _filter_selection(plot_df, "mixing method", mixing_methods)
    plot_df = plot_df.dropna(
        subset=["fp kernel", "count kernel", "mixing method", auc_column]
    ).copy()

    if plot_df.empty:
        raise ValueError(
            "No profile-AUC rows available for the requested model/kernel filters."
        )

    plot_df[auc_column] = pd.to_numeric(plot_df[auc_column], errors="coerce")
    plot_df = plot_df.dropna(subset=[auc_column])
    if plot_df.empty:
        raise ValueError("No numeric profile-AUC values available to plot.")

    plot_df["hybridization method"] = plot_df["mixing method"].map(
        lambda value: mixing_labels.get(str(value), str(value))
    )
    plot_df["kernel combination"] = (
        plot_df["fp kernel"].astype(str)
        + "-"
        + plot_df["count kernel"].astype(str)
    )

    heatmap_matrix = plot_df.pivot_table(
        index="hybridization method",
        columns="kernel combination",
        values=auc_column,
        aggfunc="mean",
    )

    selected_mixes = _selection_values(mixing_methods) or globals()["mixing_methods"]
    row_order = [
        mixing_labels.get(str(method), str(method))
        for method in selected_mixes
        if mixing_labels.get(str(method), str(method)) in heatmap_matrix.index
    ]
    row_order.extend(row for row in heatmap_matrix.index if row not in row_order)
    heatmap_matrix = heatmap_matrix.reindex(row_order)

    selected_fp = _selection_values(fp_kernels) or (fp_sk_kernels + fp_bit_kernels)
    selected_count = _selection_values(count_kernels) or globals()["count_kernels"]
    column_order = [
        f"{fp_kernel}-{count_kernel}"
        for fp_kernel in selected_fp
        for count_kernel in selected_count
        if f"{fp_kernel}-{count_kernel}" in heatmap_matrix.columns
    ]
    column_order.extend(
        column for column in heatmap_matrix.columns if column not in column_order
    )
    heatmap_matrix = heatmap_matrix.reindex(columns=column_order)

    annotations = heatmap_matrix.copy().astype(object)
    for row_label in heatmap_matrix.index:
        for column_label in heatmap_matrix.columns:
            value = heatmap_matrix.loc[row_label, column_label]
            annotations.loc[row_label, column_label] = (
                "" if pd.isna(value) else f"{value:.2f}"
            )

    if not plot_heatmap:
        return heatmap_matrix

    x_tick_labels = [
        str(column).replace("-", ":\n", 1)
        for column in heatmap_matrix.columns
    ]

    fig, ax = plt.subplots(figsize=figsize)
    custom_cmap = sns.color_palette("viridis", as_cmap=True)
    custom_cmap.set_bad(color="lightgray")
    hmap = sns.heatmap(
        heatmap_matrix,
        annot=annotations,
        fmt="",
        cmap=custom_cmap,
        cbar=True,
        vmin=vmin,
        vmax=vmax,
        ax=ax,
        mask=heatmap_matrix.isnull(),
        linewidths=0.5,
        linecolor="black",
        xticklabels=x_tick_labels,
        yticklabels=heatmap_matrix.index.tolist(),
        annot_kws={"fontsize": fontsize},
    )

    cbar = hmap.collections[0].colorbar
    if cbar is not None:
        cbar.set_label(
            "Performance profile AUC",
            fontsize=fontsize,
            fontweight="bold",
        )
        cbar.ax.tick_params(labelsize=fontsize)

    ax.set_xlabel("Configuration: FP Kernel - Count Kernel", fontsize=fontsize + 2, fontweight="bold")
    ax.set_ylabel("Hybridization", fontsize=fontsize + 2, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 3, fontweight="bold")
    ax.set_xticklabels(
        x_tick_labels,
        rotation=45,
        ha="right",
        fontsize=fontsize,
    )
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=fontsize)

    plt.tight_layout()

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            file_name = "profile_auc_heatmap.png"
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

    return heatmap_matrix


def _datapoint_lookup() -> Dict[tuple[str, str], Any]:
    datapoint_lookup = {}
    # PAPER also supplies the target list for master-table generation.
    for paper_name, paper_info in PAPER.items():
        targets = paper_info.get("target", [])
        n_datapoints = paper_info.get("n_datapoints", [])
        if len(targets) != len(n_datapoints):
            raise ValueError(
                f"PAPER entry for {paper_name!r} has {len(targets)} targets "
                f"but {len(n_datapoints)} datapoint counts."
            )
        for target, n_data in zip(targets, n_datapoints):
            if target != EXCLUDED_ANALYSIS_TARGET:
                datapoint_lookup[(paper_name, target)] = n_data

    return datapoint_lookup


def _add_datapoint_counts(plot_df: pd.DataFrame) -> pd.DataFrame:
    datapoint_lookup = _datapoint_lookup()
    plot_df = plot_df.copy()
    plot_df["n datapoints"] = plot_df.apply(
        lambda row: datapoint_lookup.get((row["dataset"], row["target"])),
        axis=1,
    )
    missing_size = plot_df["n datapoints"].isna()
    if missing_size.any():
        missing_pairs = (
            plot_df.loc[missing_size, ["dataset", "target"]]
            .drop_duplicates()
            .apply(lambda row: f"{row['dataset']} / {row['target']}", axis=1)
            .tolist()
        )
        raise ValueError(
            "Missing datapoint counts in PAPER for: "
            + "; ".join(missing_pairs)
        )
    plot_df["n datapoints"] = pd.to_numeric(plot_df["n datapoints"])
    return plot_df


def plot_model_performance_vs_data_number(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    kernel_triples: Any = None,
    include_kernel_config: bool = True,
    dataset_as_experiment_points: bool = False,
    figsize: tuple = (10, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Number of datapoints",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 0,
    y_lim: Optional[tuple] = None,
    log_y: bool = False,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
) -> pd.DataFrame:
    """
    Make a box plot of model performance grouped by dataset-target size.

    Dataset sizes are read from ``PAPER[paper]["n_datapoints"]`` and matched
    to each target in ``PAPER[paper]["target"]``. Score metrics use
    ``<metric>_seed_fold_scores`` when available; scalar columns are plotted
    directly. For GP models, pass ``kernel_triples`` as one triple or a list of
    ``(fp_kernel, count_kernel, mixing_method)`` triples.
    """
    df = _filter_kernel_triples(df, kernel_triples, keep_missing=True)
    is_scalar_metric = metric in df.columns and f"{metric}_seed_fold_scores" not in df.columns
    plot_df = _expand_master_scores_for_profile(
        df,
        metric=metric,
        model=model,
    )
    if plot_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} "
            f"with kernel_triples={kernel_triples}."
        )

    plot_df = _add_datapoint_counts(plot_df)

    hue_col = "model configuration"
    plot_df[hue_col] = plot_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )

    if dataset_as_experiment_points:
        group_cols = [
            "dataset",
            "target",
            "n datapoints",
            hue_col,
            "model",
            "fp kernel",
            "count kernel",
            "mixing method",
        ]
        plot_df = (
            plot_df.groupby(group_cols, dropna=False, as_index=False)[metric]
            .mean()
            .copy()
        )

    selected_models = _selection_values(model) or MODELS
    model_order = {str(model_name).lower(): idx for idx, model_name in enumerate(selected_models)}
    config_order = plot_df[
        [hue_col, "model", "fp kernel", "count kernel", "mixing method"]
    ].drop_duplicates(subset=[hue_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: _model_config_sort_key(row, model_order),
        axis=1,
    )
    hue_order = config_order.sort_values("sort_key", kind="mergesort")[hue_col].tolist()
    data_number_order = sorted(plot_df["n datapoints"].dropna().unique())
    palette = {
        row[hue_col]: INDIVIDUAL_MODEL_COLORS.get(
            row[hue_col],
            INDIVIDUAL_MODEL_COLORS.get(
                str(row["model"]),
                _model_type_color(row["model"]),
            ),
        )
        for _, row in config_order.iterrows()
        if row[hue_col] in hue_order
    }

    fig, ax = plt.subplots(figsize=figsize)
    sns.boxplot(
        data=plot_df,
        x="n datapoints",
        y=metric,
        hue=hue_col,
        order=data_number_order,
        hue_order=hue_order,
        ax=ax,
        width=0.72,
        palette=palette,
        linewidth=1,
        fliersize=2.5,
    )

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label or metric.capitalize(), fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    ax.set_xticks(range(len(data_number_order)))
    ax.set_xticklabels(
        [
            f"{int(value)}" if float(value).is_integer() else f"{value:g}"
            for value in data_number_order
        ],
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    if log_y:
        positive_values = pd.to_numeric(plot_df[metric], errors="coerce")
        if (positive_values.dropna() <= 0).any():
            raise ValueError("log_y=True requires all plotted values to be positive.")
        ax.set_yscale("log")

    if y_lim is not None:
        ax.set_ylim(*y_lim)
    elif log_y:
        ax.set_ylim(bottom=pd.to_numeric(plot_df[metric], errors="coerce").min() * 0.8)
    elif metric == "r2":
        ax.set_ylim(0, 1.05)
    elif is_scalar_metric or not _metric_higher_is_better(metric):
        ax.set_ylim(bottom=0)

    legend = ax.get_legend()
    if legend is not None:
        legend.set_title(None)
        for text in legend.get_texts():
            text.set_fontsize(fontsize - 3)

    plt.tight_layout()

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            file_name = f"{model_name}_{metric}_performance_vs_data_number.png"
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

    return plot_df


def plot_model_average_performance_vs_data_number(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    kernel_triples: Any = None,
    include_kernel_config: bool = True,
    dataset_as_experiment_points: bool = True,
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
    """
    Make a bar plot of average model performance by dataset-target size.

    This follows ``plot_model_performance_vs_data_number`` for metric expansion,
    model/kernel filtering, and datapoint lookup, then averages the selected
    metric for each ``n datapoints`` and model configuration before plotting.
    """
    df = _filter_kernel_triples(df, kernel_triples, keep_missing=True)
    is_scalar_metric = metric in df.columns and f"{metric}_seed_fold_scores" not in df.columns
    plot_df = _expand_master_scores_for_profile(
        df,
        metric=metric,
        model=model,
    )
    if plot_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} "
            f"with kernel_triples={kernel_triples}."
        )

    plot_df = _add_datapoint_counts(plot_df)
    hue_col = "model configuration"
    plot_df[hue_col] = plot_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )

    if dataset_as_experiment_points:
        dataset_group_cols = [
            "dataset",
            "target",
            "n datapoints",
            hue_col,
            "model",
            "fp kernel",
            "count kernel",
            "mixing method",
        ]
        plot_df = (
            plot_df.groupby(dataset_group_cols, dropna=False, as_index=False)[metric]
            .mean()
            .copy()
        )

    summary_group_cols = [
        "n datapoints",
        hue_col,
        "model",
        "fp kernel",
        "count kernel",
        "mixing method",
    ]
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
    summary_df[f"{metric}_std"] = summary_df[f"{metric}_std"].fillna(0.0)

    selected_models = _selection_values(model) or MODELS
    model_order = {str(model_name).lower(): idx for idx, model_name in enumerate(selected_models)}
    config_order = summary_df[
        [hue_col, "model", "fp kernel", "count kernel", "mixing method"]
    ].drop_duplicates(subset=[hue_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: _model_config_sort_key(row, model_order),
        axis=1,
    )
    hue_order = config_order.sort_values("sort_key", kind="mergesort")[hue_col].tolist()
    data_number_order = sorted(summary_df["n datapoints"].dropna().unique())
    order_lookup = {label: idx for idx, label in enumerate(hue_order)}
    summary_df["_plot_order"] = summary_df[hue_col].map(order_lookup)
    summary_df = (
        summary_df.sort_values(["n datapoints", "_plot_order"], kind="stable")
        .drop(columns="_plot_order")
        .copy()
    )

    palette = {
        row[hue_col]: INDIVIDUAL_MODEL_COLORS.get(
            row[hue_col],
            INDIVIDUAL_MODEL_COLORS.get(
                str(row["model"]),
                _model_type_color(row["model"]),
            ),
        )
        for _, row in config_order.iterrows()
        if row[hue_col] in hue_order
    }

    fig, ax = plt.subplots(figsize=figsize)
    sns.barplot(
        data=summary_df,
        x="n datapoints",
        y=f"{metric}_mean",
        hue=hue_col,
        order=data_number_order,
        hue_order=hue_order,
        palette=palette,
        width=0.9,
        errorbar=None,
        ax=ax,
    )

    summary_lookup = (
        summary_df.groupby(["n datapoints", hue_col], dropna=False)
        .agg({
            f"{metric}_mean": "mean",
            f"{metric}_std": "mean",
        })
    )
    max_label_y = None
    for hue_idx, container in enumerate(ax.containers[:len(hue_order)]):
        if hue_idx >= len(hue_order):
            continue
        hue_value = hue_order[hue_idx]
        for data_idx, patch in enumerate(container.patches):
            if data_idx >= len(data_number_order):
                continue
            data_value = data_number_order[data_idx]
            if (data_value, hue_value) not in summary_lookup.index:
                continue

            mean_value = float(summary_lookup.loc[(data_value, hue_value), f"{metric}_mean"])
            std_value = float(summary_lookup.loc[(data_value, hue_value), f"{metric}_std"])
            if np.isnan(mean_value):
                continue

            x_position = patch.get_x() + patch.get_width() / 2
            if std_value > 0:
                ax.errorbar(
                    x_position,
                    mean_value,
                    yerr=std_value,
                    fmt="none",
                    ecolor="black",
                    elinewidth=1.1,
                    capsize=3,
                    capthick=1.1,
                    zorder=4,
                )

            label_y = mean_value + (std_value if std_value > 0 else 0) + 0.01
            max_label_y = label_y if max_label_y is None else max(max_label_y, label_y)
            if show_values:
                bottom, top = ax.get_ylim()
                value_y = bottom + 0.02 * (top - bottom)
                ax.text(
                    x_position,
                    value_y,
                    f"{mean_value:.2f}",
                    ha="center",
                    va="bottom",
                    fontsize=max(fontsize - 8, 4),
                    fontweight="bold",
                    color="black" if mean_value < 0.1 else "white",
                    rotation=90,
                )

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label or f"Mean {metric}", fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    ax.set_xticks(range(len(data_number_order)))
    ax.set_xticklabels(
        [
            f"{int(value)}" if float(value).is_integer() else f"{value:g}"
            for value in data_number_order
        ],
        rotation=x_tick_rotation,
        ha="right" if x_tick_rotation else "center",
    )
    if log_y:
        positive_values = pd.to_numeric(summary_df[f"{metric}_mean"], errors="coerce")
        if (positive_values.dropna() <= 0).any():
            raise ValueError("log_y=True requires all plotted values to be positive.")
        ax.set_yscale("log")

    if y_lim is not None:
        ax.set_ylim(*y_lim)
    elif log_y:
        ax.set_ylim(
            bottom=pd.to_numeric(summary_df[f"{metric}_mean"], errors="coerce").min() * 0.8
        )
    elif str(metric).strip().lower() in {"r2", "oof_r2"} or _is_feature_stability_metric(metric):
        ax.set_ylim(0, 1.05)
    elif is_scalar_metric or not _metric_higher_is_better(metric):
        ax.set_ylim(bottom=0)
    if max_label_y is not None:
        bottom, top = ax.get_ylim()
        ax.set_ylim(bottom, max(top, max_label_y + 0.05))

    legend = ax.get_legend()
    if legend is not None:
        handles, labels = ax.get_legend_handles_labels()
        legend.remove()
        legend = ax.legend(
            handles,
            labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 1.02),
            ncol=max(1, min(3, len(labels))),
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
            model_name = "_".join(str(value) for value in (_selection_values(model) or ["all"]))
            file_name = f"{model_name}_{metric}_average_performance_vs_data_number.png"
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


def plot_model_mean_std_trend_vs_data_number(
    df: pd.DataFrame,
    metric: str = "r2",
    model: Any = "GPytorchMAP",
    kernel_triples: Any = None,
    include_kernel_config: bool = True,
    dataset_as_experiment_points: bool = False,
    figsize: tuple = (10, 5),
    fontsize: int = 12,
    title: Optional[str] = None,
    x_label: str = "Number of datapoints",
    y_label: Optional[str] = None,
    x_tick_rotation: int = 0,
    y_lim: Optional[tuple] = None,
    log_x: bool = False,
    log_y: bool = False,
    show: bool = True,
    high_quality: bool = True,
    save_dir: Optional[Path] = HERE / "result_analysis",
    file_name: Optional[str] = None,
) -> pd.DataFrame:
    """Plot mean model performance and a +/- one-standard-deviation band.

    Each line represents a model configuration and each marker represents one
    dataset-target size. By default, the mean and standard deviation are
    calculated over the available seed/fold scores. Set
    ``dataset_as_experiment_points=True`` to first average the seed/fold scores
    within each dataset-target and then summarize across dataset-targets that
    have the same number of datapoints.
    """
    df = _filter_kernel_triples(df, kernel_triples, keep_missing=True)
    is_scalar_metric = (
        metric in df.columns
        and f"{metric}_seed_fold_scores" not in df.columns
    )
    plot_df = _expand_master_scores_for_profile(
        df,
        metric=metric,
        model=model,
    )
    if plot_df.empty:
        raise ValueError(
            f"No {metric} values found for model={model} "
            f"with kernel_triples={kernel_triples}."
        )

    plot_df = _add_datapoint_counts(plot_df)
    hue_col = "model configuration"
    plot_df[hue_col] = plot_df.apply(
        lambda row: _model_config_label(row, include_kernel_config),
        axis=1,
    )

    if dataset_as_experiment_points:
        dataset_group_cols = [
            "dataset",
            "target",
            "n datapoints",
            hue_col,
            "model",
            "fp kernel",
            "count kernel",
            "mixing method",
        ]
        plot_df = (
            plot_df.groupby(dataset_group_cols, dropna=False, as_index=False)[metric]
            .mean()
            .copy()
        )

    summary_group_cols = ["n datapoints", hue_col, "model"]
    mean_col = f"{metric}_mean"
    std_col = f"{metric}_std"
    count_col = f"{metric}_count"
    summary_df = (
        plot_df.groupby(summary_group_cols, dropna=False)[metric]
        .agg(["mean", "std", "count"])
        .reset_index()
        .rename(
            columns={
                "mean": mean_col,
                "std": std_col,
                "count": count_col,
            }
        )
    )
    # A single observation has undefined sample standard deviation. Displaying
    # a zero-width band is more useful than dropping that trend point.
    summary_df[std_col] = summary_df[std_col].fillna(0.0)

    selected_models = _selection_values(model) or MODELS
    model_order = {
        str(model_name).lower(): idx
        for idx, model_name in enumerate(selected_models)
    }
    config_order = plot_df[
        [hue_col, "model", "fp kernel", "count kernel", "mixing method"]
    ].drop_duplicates(subset=[hue_col])
    config_order["sort_key"] = config_order.apply(
        lambda row: _model_config_sort_key(row, model_order),
        axis=1,
    )
    hue_order = (
        config_order.sort_values("sort_key", kind="mergesort")[hue_col]
        .tolist()
    )
    config_order = config_order.set_index(hue_col)

    palette = {
        config: INDIVIDUAL_MODEL_COLORS.get(
            config,
            INDIVIDUAL_MODEL_COLORS.get(
                str(config_order.loc[config, "model"]),
                _model_type_color(config_order.loc[config, "model"]),
            ),
        )
        for config in hue_order
    }
    markers = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "h", "*"]
    linestyles = ["-", "--", "-.", ":"]

    fig, ax = plt.subplots(figsize=figsize)
    for config_idx, config in enumerate(hue_order):
        config_df = (
            summary_df.loc[summary_df[hue_col] == config]
            .sort_values("n datapoints", kind="stable")
            .copy()
        )
        x_values = config_df["n datapoints"].to_numpy(dtype=float)
        mean_values = config_df[mean_col].to_numpy(dtype=float)
        std_values = config_df[std_col].to_numpy(dtype=float)
        color = palette[config]

        ax.plot(
            x_values,
            mean_values,
            label=config,
            color=color,
            marker=markers[config_idx % len(markers)],
            linestyle=linestyles[(config_idx // len(markers)) % len(linestyles)],
            linewidth=1.8,
            markersize=5.5,
            zorder=3,
        )
        ax.fill_between(
            x_values,
            mean_values - std_values,
            mean_values + std_values,
            color=color,
            alpha=0.14,
            linewidth=0,
            zorder=2,
        )

    ax.set_xlabel(x_label, fontsize=fontsize, fontweight="bold")
    ax.set_ylabel(y_label or f"Mean {metric}", fontsize=fontsize, fontweight="bold")
    if title is not None:
        ax.set_title(title, fontsize=fontsize + 2)
    ax.tick_params(axis="both", labelsize=fontsize - 2)
    if x_tick_rotation:
        plt.setp(
            ax.get_xticklabels(),
            rotation=x_tick_rotation,
            ha="right",
        )

    if log_x:
        if (summary_df["n datapoints"] <= 0).any():
            raise ValueError("log_x=True requires all datapoint counts to be positive.")
        ax.set_xscale("log")
    if log_y:
        lower_band = summary_df[mean_col] - summary_df[std_col]
        if (lower_band <= 0).any():
            raise ValueError(
                "log_y=True requires every mean minus standard deviation "
                "to be positive."
            )
        if y_lim is not None and y_lim[0] <= 0:
            raise ValueError("A logarithmic y-axis requires a positive lower y-limit.")
        ax.set_yscale("log")

    if y_lim is not None:
        ax.set_ylim(*y_lim)
    elif log_y:
        ax.set_ylim(bottom=(summary_df[mean_col] - summary_df[std_col]).min() * 0.8)
    elif str(metric).strip().lower() in {"r2", "oof_r2"} or _is_feature_stability_metric(metric):
        ax.set_ylim(0, 1.05)
    elif is_scalar_metric or not _metric_higher_is_better(metric):
        ax.set_ylim(bottom=0)

    legend = ax.legend(
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        borderaxespad=0,
        frameon=False,
        title=None,
    )
    for text in legend.get_texts():
        text.set_fontsize(fontsize - 3)

    ax.grid(axis="both", alpha=0.25)
    fig.tight_layout()

    if save_dir is not None:
        save_dir = ensure_long_path(Path(save_dir))
        os.makedirs(save_dir, exist_ok=True)
        if file_name is None:
            model_name = "_".join(
                str(value) for value in (_selection_values(model) or ["all"])
            )
            file_name = f"{model_name}_{metric}_mean_std_trend_vs_data_number.png"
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


def load_overall_model_results(master_device: str = "GPU") -> pd.DataFrame:
    """Load compatible kernel and deep-model master tables for comparison."""
    if master_device not in {"CPU", "GPU"}:
        raise ValueError("master_device must be either 'CPU' or 'GPU'.")

    count_and_fingerprint_result = load_analysis_results(
        MASTER_DATA / f"Tree_and_GP_count_and_fingerprint_{master_device}.pkl"
    )
    deep_kernel_result = load_analysis_results(
        MASTER_DATA
        / f"MLP_GNN_GP_SNGP_count_and_graph_{master_device}.pkl"
    )

    unexpected_columns = set(deep_kernel_result.columns).difference(
        count_and_fingerprint_result.columns
    )
    if unexpected_columns:
        raise ValueError(
            "The count-and-graph master table contains columns absent from "
            "the count-and-fingerprint table: "
            + ", ".join(sorted(unexpected_columns))
        )

    return pd.concat(
        [
            count_and_fingerprint_result,
            deep_kernel_result.reindex(
                columns=count_and_fingerprint_result.columns
            ),
        ],
        ignore_index=True,
        sort=False,
    )


def _exclude_rf_conversion_nll_outliers(result_df: pd.DataFrame) -> pd.DataFrame:
    """Recompute the RF conversion task's pooled OOF NLL for the adjusted plot."""
    from utils_uncertainty_calibration import gaussian_nll

    paper = (
        "Miniaturization of Popular Reactions from the Medicinal Chemists Toolbox "
        "for Ultrahigh_Throughput Experimentation"
    )
    target = "Approx Conv (%)"
    target_dir = f"target_{target}"
    prediction_path = (
        RESULTS / paper / target_dir
        / "(ECFP3_count_512-COUNT)_RF_hypOFF_Standard_Standard_predictions.csv"
    )
    predictions = pd.read_csv(ensure_long_path(prediction_path))
    prediction_columns = predictions.filter(regex=r"^seed_.+_y_pred$").columns
    std_columns = prediction_columns.str.replace(r"_y_pred$", "_y_std", regex=True)
    y_pred = predictions[prediction_columns].to_numpy(dtype=float)
    y_std = predictions[std_columns].to_numpy(dtype=float)
    y_true = np.broadcast_to(predictions[target].to_numpy(dtype=float)[:, None], y_pred.shape)
    valid = np.isfinite(y_true) & np.isfinite(y_pred) & np.isfinite(y_std) & (y_std > 0)

    # These two zero-based CSV rows produced the extreme NLL in seed 42, fold 3.
    valid[[249, 633], prediction_columns.get_loc("seed_42_y_pred")] = False
    task = (
        result_df["paper"].eq(paper)
        & result_df["target"].eq(target_dir)
        & result_df["model"].eq("RF")
    )
    plot_df = result_df.copy()
    plot_df.loc[task, "OOF_nll"] = gaussian_nll(y_true[valid], y_pred[valid], y_std[valid])
    return plot_df


def _exclude_pce_nll_outlier_folds(result_df: pd.DataFrame) -> pd.DataFrame:
    """Recompute pooled PCE NLL using the retained folds for each SK configuration."""
    paper = (
        "Beyond molecular structure_ critically assessing machine learning for "
        "designing organic photovoltaic materials and devices"
    )
    task = (
        result_df["paper"].eq(paper)
        & result_df["target"].eq("target_calculated PCE (%)")
        & result_df["model"].eq("GPytorchMAP")
        & result_df["fp kernel"].isin(fp_sk_kernels)
    )
    if not task.any():
        return result_df

    # In the five-fold split, the first folds receive any extra observations.
    n_folds = 5
    fold_size, remainder = divmod(PAPER[paper]["n_datapoints"][0], n_folds)
    fold_sizes = fold_size + (np.arange(n_folds) < remainder)
    adjusted_scores = []
    columns = ["OOF_nll", "nll_seed_fold_scores"]
    for pooled_nll, fold_scores in result_df.loc[task, columns].itertuples(index=False, name=None):
        scores = np.asarray(_coerce_score_list(fold_scores), dtype=float)
        # The largest retained fold NLL is 16.21 and the smallest excluded is 653.39.
        outliers = scores > 100
        if not outliers.any():
            adjusted_scores.append(pooled_nll)
            continue

        weights = np.tile(fold_sizes, len(scores) // n_folds)
        if len(weights) != len(scores) or not np.isclose(
            np.average(scores, weights=weights), float(pooled_nll)
        ):
            raise ValueError("Stored PCE fold scores do not reproduce pooled OOF NLL.")
        keep = ~outliers
        if not keep.any():
            raise ValueError("PCE NLL exclusion would remove all folds in a configuration.")
        adjusted_scores.append(np.average(scores[keep], weights=weights[keep]))

    plot_df = result_df.copy()
    plot_df.loc[task, "OOF_nll"] = adjusted_scores
    return plot_df


if __name__ == "__main__":
    master_device = "GPU"
    result_df = load_overall_model_results(master_device)
    
    permuted_fp_result = load_analysis_results(
        MASTER_DATA / f"GP_random_fp_permutation_{master_device}.pkl"
    )

    permuted_count_result = load_analysis_results(
        MASTER_DATA / f"GP_random_count_permutation_{master_device}.pkl"
    )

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
    runtime_devices = [
        "CPU",
        "CPU",
        "CPU",
        "GPU",
        "GPU",
        # "GPU",
        # "GPU",
        # "GPU",
        # "GPU",
        # "GPU",
        "GPU",
        "GPU",
    ]
    selected_kernel_triples = MODEL_COMPARISON_KERNEL_TRIPLES


    # plot_model_profile_comparison(
    #     df=result_df,
    #     metric="OOF_nll",
    #     model=models,
    #     # runtime_devices=runtime_devices,
    #     kernel_triples=selected_kernel_triples,
    #     y_label="Profile AUC: NLL (OOF)",
    #     fontsize=17,
    #     figsize=(6.5, 5),
    #     show=True,
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "performance_profile"
    #         / "model_comparison"
    #         / "P1"
    #     ),
    #     file_name="NLLOOF",
    #     save_pairwise_statistics=True,
    #     plot_pairwise_heatmap=True,
    # )

    # plot_model_mean_std_comparison(
    #     df=result_df,
    #     metric="OOF_cvpp_ama",
    #     # exclude_rf_conversion_outliers=True,
    #     model=models,
    #     # runtime_devices=runtime_devices,
    #     # runtime_folds=5,
    #     kernel_triples=selected_kernel_triples,
    #     y_label="AMA (OOF)",
    #     fontsize=17,
    #     value_fontsize=10,
    #     figsize=(6.5, 5),
    #     y_lim=(0, .5),
    #     # log_y=True,
    #     show_values=True,
    #     gradient_bars=False,
    #     show=True,
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "average_performance"
    #         / "model_comparison"
    #         / "P1"
    #     ),
    #     file_name="AMAOOF.png",
    # )

    # plot_model_distribution_comparison(
    #     df=result_df,
    #     metric="running time",
    #     # exclude_rf_conversion_outliers=True,
    #     runtime_devices=runtime_devices,
    #     runtime_folds=5,
    #     model=models,
    #     kernel_triples=selected_kernel_triples,
    #     # dataset_as_experiment_points=True,
    #     y_label="Running Time (s)",
    #     fontsize=17,
    #     figsize=(6.5, 5),
    #     # y_lim=(-1, 12),
    #     show=True,
    #     log_y=True,
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "score_distribution"
    #         / "model_comparison"
    #         / "P1"
    #     ),
    #     file_name="running_time_cpu_gpu.png",
    # )

    # plot_hybridization_method_distribution_comparison(
    #     df=result_df,
    #     metric="OOF_R2",
    #     model="GPytorchMAP",
    #     fp_kernels=["RBF", "Matern32", "Matern52"],
    #     count_kernels=["RBF", "Matern32", "Matern52"],
    #     mixing_methods=[
    #         "sum",
    #         "product",
    #         "(count:+)x(fp:x)",
    #         "(count:x)+(fp:x)",
    #         ],
    #     y_lim=(0,1),
    #     figsize=(6, 5),
    #     fontsize=17,
    #     y_label="R² (OOF)",
    #     show=True,
    #     save_dir=HERE / "result_analysis"/"score_distribution"/"hybridization_comparison",
    #     file_name="R2OOF_GPyroMAP_Bitwise.png",
    # )
    
    model_kernel_groups = [
        (
            "GPytorchMAP",
            count_kernels,
            {
                "Bitwise": fp_bit_kernels,
                "SK": fp_sk_kernels,
            },
        ),
        (
            "GpyroHMC",
            ["Matern32"],
            {
                "Bitwise": ["Matern32"],
                "SK": ["TanimotoMatern32"],
            },
        ),
    ]
    comparison_mixing_methods = [
        "sum",
        "product",
        "(count:+)x(fp:x)",
        "(count:x)+(fp:x)",
    ]
    comparison_metric_prefixes = {
        "OOF_cvpp_ama": "AMAOOF",
        "OOF_R2": "R2OOF",
        "OOF_nll": "NLLOOF",
        "OOF_sharpness": "SHARPNESSOOF",
    }
    average_y_limits = {
        "OOF_cvpp_ama": (0, 0.5),
        "OOF_nll": (0, 5),
    }
    profile_dir = (
        HERE / "result_analysis" / "performance_profile" / "hybridization_comparison"
    )
    average_dir = (
        HERE
        / "result_analysis"
        / "average_performance"
        / "hybridization_comparison"
        / "overall"
    )

    for metric, file_prefix in comparison_metric_prefixes.items():
        metric_label = f"{label_conversion_source[metric]} (OOF)"
        profile_suffix = (
            "avg_over_config"
            if metric == "OOF_R2"
            else "hybridization_profile_comparison_avg_over_config"
        )
        for model, selected_count_kernels, fp_kernel_groups in model_kernel_groups:
            # Match the capitalization of the existing MAP plot filenames.
            file_model = (
                "GpytorchMAP" if model == "GPytorchMAP" and metric != "OOF_R2" else model
            )
            for representation, fp_kernels in fp_kernel_groups.items():
                file_stem = f"{file_prefix}_{file_model}_{representation}"
                plot_options = dict(
                    df=result_df,
                    model=model,
                    metric=metric,
                    fp_kernels=fp_kernels,
                    count_kernels=selected_count_kernels,
                    mixing_methods=comparison_mixing_methods,
                    fontsize=16,
                    figsize=(6, 5),
                    show=False,
                )
                plot_hybridization_profile_comparison(
                    **plot_options,
                    y_label=f"Profile AUC of {metric_label}",
                    save_dir=profile_dir,
                    file_name=f"{file_stem}_{profile_suffix}",
                    save_pairwise_statistics=True,
                    plot_pairwise_heatmap=metric in {"OOF_R2", "OOF_nll"},
                    heatmap_difference_statistic="median" if metric == "OOF_R2" else None,
                    median_diff_limit=0.1 if metric == "OOF_R2" else None,
                )

    #             if (metric, model, representation) == ("OOF_R2", "GPytorchMAP", "SK"):
    #                 plot_options["mixing_methods"] = [
    #                     "(count:+)x(fp:+)" if method == "(count:+)x(fp:x)" else method
    #                     for method in comparison_mixing_methods
    #                 ]

    #             average_options = dict(
    #                 plot_options,
    #                 y_label=metric_label,
    #                 y_lim=average_y_limits.get(metric),
    #                 save_dir=average_dir,
    #                 file_name=f"{file_stem}_hybridization.png",
    #             )
    #             plot_hybridization_mean_std_comparison(**average_options)
    #             if (metric, model, representation) == ("OOF_nll", "GPytorchMAP", "SK"):
    #                 plot_hybridization_mean_std_comparison(
    #                     **average_options,
    #                     exclude_pce_nll_outlier_folds=True,
    #                 )

    # permutation_mixing_methods = [
    #     "sum",
    #     "product",
    #     "(count:+)x(fp:+)",
    #     "(count:x)+(fp:x)",
    # ]
    # for permutation, data in [
    #     ("permuted_fp", permuted_fp_result),
    #     ("permuted_count", permuted_count_result),
    # ]:
    #     plot_hybridization_profile_comparison(
    #         df=data,
    #         model="GpytorchMAP",
    #         metric="OOF_cvpp_ama",
    #         fp_kernels=["TanimotoMatern32"],
    #         count_kernels=["Matern32"],
    #         mixing_methods=permutation_mixing_methods,
    #         y_label="Profile AUC of AMA (OOF)",
    #         fontsize=16,
    #         figsize=(6, 5),
    #         y_lim=(0, 1),
    #         save_dir=HERE / "result_analysis"/"performance_profile"/"hybridization_comparison",
    #         file_name=f"AMAOOF_GpytorchMAP_SK_{permutation}_hybridization_profile.png",
    #     )

    #     plot_hybridization_mean_std_comparison(
    #         df=data,
    #         model="GpytorchMAP",
    #         metric="OOF_cvpp_ama",
    #         fp_kernels=["TanimotoMatern32"],
    #         count_kernels=["Matern32"],
    #         mixing_methods=permutation_mixing_methods,
    #         fontsize=16,
    #         figsize=(6, 5),
    #         y_lim=(0, .5),
    #         y_label="AMA (OOF)",
    #         save_dir=(
    #             HERE
    #             / "result_analysis"
    #             / "average_performance"
    #             / "hybridization_comparison"
    #             / "overall"
    #         ),
    #         file_name=f"AMAOOF_GpytorchMAP_SK_{permutation}_hybridization.png",
    #     )

    # permutation_metric = "OOF_R2"
    # permutation_change = "ratio"
    # permutation_metric_label = _permutation_metric_file_label(permutation_metric)
    # for permutation, data in [
    #     ("permuted_fp", permuted_fp_result),
    #     ("permuted_count", permuted_count_result),
    # ]:
    #     plot_hybridization_permutation_delta_profile(
    #         baseline_df=result_df,
    #         permuted_df=data,
    #         metric=permutation_metric,
    #         fp_kernels=["TanimotoMatern32"],
    #         count_kernels=["Matern32"],
    #         mixing_methods=permutation_mixing_methods,
    #         change=permutation_change,
    #         fontsize=16,
    #         figsize=(6, 5),
    #         show=False,
    #         save_dir=HERE / "result_analysis" / "performance_profile" / "hybridization_comparison",
    #         file_name=f"{permutation_metric_label}_GpytorchMAP_SK_{permutation}_hybridization_profile",
    #     )


    # plot_hybridization_mean_std_comparison(
    #     df=result_df,
    #     model="GpytorchMAP",
    #     metric="OOF_sharpness",
    #     fp_kernels=["TanimotoMatern32", "TanimotoMatern52", "TanimotoRBF", "Tanimoto"],
    #     count_kernels=["Matern32", "Matern52", "RBF"],
    #     mixing_methods=[
    #         "sum",
    #         "product",
    #         "(count:+)x(fp:x)",
    #         "(count:x)+(fp:x)",
    #     ],
    #     # log_y=True,
    #     # show_values=False,
    #     # runtime_folds=5,
    #     # y_lim=(0, 5),
    #     fontsize=16,
    #     figsize=(6, 5),
    #     y_label="Sharpness (OOF)",
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "average_performance"
    #         / "hybridization_comparison"
    #         / "overall"
    #     ),
    #     file_name=(
    #         "SHARPNESSOOF_GpytorchMAP_SK_hybridization.png" ),
    # )




    # plot_profile_auc_heatmap(
    #     df=result_df,
    #     metric="OOF_R2",
    #     model="GPytorchMAP",
    #     fp_kernels=["RBF", "Matern32", "Matern52"],
    #     count_kernels=["RBF", "Matern32", "Matern52"],
    #     mixing_methods=[
    #     "sum",
    #     "product",
    #     "(count:+)x(fp:+)",
    #     "(count:x)+(fp:x)",
    #     ],
    #     figsize=(10, 3.5),
    #     save_dir=HERE / "result_analysis" /"performance_profile"/ "heatmap",
    #     file_name="R2OOF_GPytorchMAP_Bitwise_heatmap.png",
    # )

  

    # plot_model_mean_std_trend_vs_data_number(
    #     df=result_df,
    #     metric="OOF_R2",
    #     model=models,
    #     kernel_triples=selected_kernel_triples,
    #     y_label=label_conversion_source["OOF_R2"],
    #     x_label="# Datapoints",
    #     fontsize=18,
    #     y_lim=(0, 1.05),
    #     figsize=(9, 5),
    #     show=True,
    #     save_dir=HERE / "result_analysis",
    #     file_name="OOF_R2_model_mean_std_trend_vs_data_number.png",
    # )


    # plot_model_average_performance_vs_data_number(
    #     df=result_df,
    #     metric="OOF_R2",
    #     model=["RF", "XGBR", "NGB", "GPytorchMAP", "GpyroHMC", "MGK"],
    #     kernel_triples=[
    #         ("Matern32", "Matern32", "product"),
    #         ("TanimotoMatern32", "Matern32", "product"),
    #         ("Graph", "Matern32", "product"),
    #     ],
    #     y_label=label_conversion_source["OOF_R2"],
    #     x_label="# Datapoints",
    #     fontsize=18,
    #     y_lim=(0, 1.1),
    #     # log_y=True,
    #     figsize=(11, 7),
    #     show=True,
    #     save_dir=HERE / "result_analysis",
    #     file_name="OOF_R2_model_performance_vs_data_number.png",
    # )


    #### Feature importance stability comparison
    ### load pickle file of importance here
    # feature_importance_df = load_analysis_results(
    #     MASTER_DATA / "feature_importance_stability.pkl"
    # )

    # selected_kernel_triples = {
    #     "MGK": ("Graph", "Matern32", "(count:+)x(graph:x)"),
    #     "GP-MAP": [
    #         ("Matern32", "Matern32", "(count:x)+(fp:x)"),
    #         ("TanimotoMatern32", "Matern32", "(count:x)+(fp:x)"),
    #     ],
    #     "GP-HMC": [
    #         ("Matern32", "Matern32", "(count:+)x(fp:x)"),
    #         ("TanimotoMatern32", "Matern32", "(count:+)x(fp:x)"),
    #     ],
    # }

    model_importance_metrics = FEATURE_STABILITY_MODEL_METRICS

    # plot_model_feature_importance_stability_profile_comparison(
    #     df=feature_importance_df,
    #     model_importance_metrics=model_importance_metrics,
    #     kernel_triples=selected_kernel_triples,
    #     y_label="Profile AUC: Kendall's W",
    #     fontsize=17,
    #     figsize=(6.5, 5),
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "performance_profile"
    #         / "model_comparison"
    #         /"P1"
    #     ),
    #     file_name="feature_importance_stability.png",
    #     save_pairwise_statistics=True,
    #     plot_pairwise_heatmap=True,
    # )

    # plot_model_feature_importance_stability_mean_std_comparison(
    #     df=feature_importance_df,
    #     model_importance_metrics=model_importance_metrics,
    #     kernel_triples=selected_kernel_triples,
    #     y_label="Kendall's W",
    #     fontsize=17,
    #     figsize=(6.5, 5),
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "average_performance"
    #         / "model_comparison"
    #         /"P1"
    #     ),
    #     file_name="feature_importance_stability.png",
    # )

    # plot_model_feature_importance_stability_comparison(
    #     df=feature_importance_df,
    #     model_importance_metrics=model_importance_metrics,
    #     kernel_triples=selected_kernel_triples,
    #     dataset_as_experiment_points=True,
    #     y_label="Kendall's W",
    #     fontsize=17,
    #     figsize=(6.5, 5),
    #     save_dir=(
    #         HERE
    #         / "result_analysis"
    #         / "score_distribution"
    #         / "model_comparison"
    #         / "P1"
    #     ),
    #     file_name="feature_importance_stability.png",
    # )

    ##############TOPSIS #################

    # plot_hybridization_topsis_comparison(
    #     df=result_df,
    #     metrics=["OOF_R2"],
    #     criteria_weights=[1],
    #     model="GPytorchMAP",
    #     fp_kernels=["TanimotoRBF", "TanimotoMatern32", "TanimotoMatern52", "Tanimoto"],
    #     count_kernels=["RBF", "Matern32", "Matern52"],
    #     show=True,
    #     fontsize=17,
    #     figsize=(5, 6),
    #     save_dir=HERE / "result_analysis",
    #     file_name="OOF_R2_TOPSIS_GPytorchMAP_SK_hybridization_profile_comparison_avg_over_config.png",
    # )


    # plot_model_performance_TOPSIS(
    #     df=result_df,
    #     metrics=["OOF_cvpp_ama"],
    #     criteria_weights=[1],
    #     criteria_types=[-1],
    #     model=["RF", "XGBR", "NGB", "GPytorchMAP", "GpyroHMC", "MGK"],
    #     kernel_triples=[
    #         ("TanimotoMatern32", "Matern32", "product"),
    #         ("Matern32", "Matern32", "product"),
    #         ("Graph", "Matern32", "product"),
    #     ],
    #     show=True,
    #     fontsize=17,
    #     y_lim=(0, 1.1),
    #     figsize=(5, 5),
    #     save_dir=HERE / "result_analysis",
    #     file_name=f"OOF_AMA_TOPSIS_model_comparison.png",
    # )

    # plot_model_feature_importance_stability_comparison(
    #     result_df,
    #     model=["RF", "XGBR", "NGB", "GPytorchMAP", "GpyroHMC"],
    #     tree_feature_importance="SHAP",
    #     kernel_triples=[
    #         ("Matern32", "Matern32", "product"),
    #         ("TanimotoMatern32", "Matern32", "product"),
    #         ],
    #     y_label="Stability (Kendall's W)",
    #     fontsize=19,
    #     show=True,
    #     y_lim=(0,1.05),
    #     figsize=(6, 5),
    #     # log_y=True,
    #     save_dir=HERE / "result_analysis",
    #     file_name="feature_importance_stability_lengthscale_SHAP_comparison.png",
    # )


    # plot_model_performance_TOPSIS(
    #     df=result_df,
    #     metrics=["feature_stability"],
    #     tree_feature_importance="MDI",
    #     criteria_weights=[1],
    #     model=["RF", "XGBR", "NGB", "GPytorchMAP", "GpyroHMC"],
    #     kernel_triples=[
    #         ("TanimotoMatern32", "Matern32", "product"),
    #         ("Matern32", "Matern32", "product"),
    #     ],
    #     show=True,
    #     fontsize=17,
    #     y_lim=(0, 1.1),
    #     figsize=(6, 5),
    #     save_dir=HERE / "result_analysis",
    #     file_name=f"feature_importance_stability_lengthscale_MDI_TOPSIS_comparison.png",
    # )


    # plot_model_performance_TOPSIS(
    #     df=result_df,
    #     metrics=["OOF_R2", "feature_stability"],
    #     tree_feature_importance="MDI",
    #     criteria_weights=[.6, 0.4],
    #     criteria_types=[1, 1],
    #     model=["RF", "XGBR", "NGB", "GPytorchMAP", "GpyroHMC"],
    #     kernel_triples=[
    #         ("TanimotoMatern32", "Matern32", "averageProduct"),
    #         ("Matern32", "Matern32", "averageProduct"),
    #         # ("Graph", "Matern32", "product")
    #     ],
    #     show=True,
    #     fontsize=17,
    #     y_lim=(0, 1.1),
    #     figsize=(6, 5),
    #     save_dir=HERE / "result_analysis",
    #     file_name=f"R2_feature_stability_MDI_TOPSIS_comparison.png",
    # )
