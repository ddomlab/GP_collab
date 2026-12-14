"""Dataset configuration and loading for the polymer/membrane regression problems."""

from dataclasses import dataclass
import math
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator

from polykernels.paths_and_constants import Constants, Paths

_P = Paths()
_C = Constants()


@dataclass(frozen=True)
class DatasetSpec:
    """Configuration for one regression problem: SMILES columns, features, and targets.

    All column collections are tuples so a spec is genuinely immutable and hashable --
    several specs share the same underlying `Constants.x_cols` entry, and a mutable list
    would let one problem's edits leak into another's.
    """

    csv_path: Path
    smiles_cols: tuple[str, ...]
    x_cols: tuple[str, ...]
    y_cols: tuple[str, ...]
    impute_mean_cols: tuple[str, ...] = ()
    cluster_cols: tuple[str, ...] = ()
    # Smallest held-out cluster, as a fraction of the dataset's rows (the floor is always at
    # least 3 rows). dataset5 keeps 0.0, i.e. every cluster with 3+ members, as it was run;
    # the structural groupings added for the other datasets have long tails of tiny groups,
    # so they hold out only groups with at least 5% of rows.
    cluster_min_fraction: float = 0.0
    # Whether the GNN paths should embed real 3D conformers (default) or fall back to
    # fast, always-succeeding 2D coordinates. False for donor/acceptor-style problems
    # whose combined SMILES is two physically unrelated fragments -- 3D embedding has
    # no real joint geometry to solve for there and can be extremely slow or hang.
    use_3d: bool = True
    # The collaborator's name for each `smiles_cols` molecule (github.com/ddomlab/GP_collab
    # `DATASET_CONFIG[...]["polymer_unit"]`), in the same order. It names their ECFP columns:
    # the stored `{unit}_ECFP6_count_512bits` array and its unrolled `{unit}_ECFP6_count_bit{i}`.
    ecfp_units: tuple[str, ...] = ()


# Per-spec details, kept here rather than in Constants: they describe one dataset's
# quirks (which feature columns need imputing, which columns define OOD clusters)
# rather than anything global.
_DATASET3_IMPUTE_MEAN_COLS = (
    "P_MW",
    "surface tension (mN/m)",
    "pore maker molecular weight (Da)",
    "solubility parameter (MPa1/2)",
    "organic compound size (Da)",
)
# Primary column contributes one LOCO split per eligible cluster; the finer Side Chain
# column contributes one split for its rarest eligible cluster.
_DATASET5_CLUSTER_COLS = ("substructure cluster", "Side Chain Cluster")
# The remaining datasets have no precomputed clusters, so each is grouped by the identity of
# its molecule: donor polymer (dataset1 acceptors are all non-fullerene, leaving no coarser
# acceptor split), membrane polymer (datasets 2-4), or substrate (dataset6).
_STRUCTURAL_MIN_FRACTION = 0.05


REGRESSION_PROBLEMS: dict[str, DatasetSpec] = {
    "dataset1_pce": DatasetSpec(
        csv_path=_P.dataset1_csv,
        smiles_cols=(_C.dataset1_donor_smiles, _C.dataset1_acceptor_smiles),
        x_cols=tuple(_C.x_cols[1]),
        y_cols=tuple(_C.y_cols[1]),
        use_3d=False,
        cluster_cols=("Donor",),
        ecfp_units=("Donor", "Acceptor"),
        cluster_min_fraction=_STRUCTURAL_MIN_FRACTION,
    ),
    "dataset2_flux": DatasetSpec(
        csv_path=_P.dataset2_1_csv,
        smiles_cols=(_C.dataset2_smiles,),
        x_cols=tuple(_C.x_cols[2]),
        y_cols=("log (Total flux)",),
        cluster_cols=("Abbrevation",),
        ecfp_units=("polymers",),
        cluster_min_fraction=_STRUCTURAL_MIN_FRACTION,
    ),
    "dataset2_separation": DatasetSpec(
        csv_path=_P.dataset2_2_csv,
        smiles_cols=(_C.dataset2_smiles,),
        x_cols=tuple(_C.x_cols[2]),
        y_cols=("log (Separation factor)",),
        cluster_cols=("Abbrevation",),
        ecfp_units=("polymers",),
        cluster_min_fraction=_STRUCTURAL_MIN_FRACTION,
    ),
    "dataset3_membrane": DatasetSpec(
        csv_path=_P.dataset3_csv,
        smiles_cols=(_C.dataset3_smiles,),
        x_cols=tuple(_C.x_cols[3]),
        y_cols=tuple(_C.y_cols[3]),
        impute_mean_cols=_DATASET3_IMPUTE_MEAN_COLS,
        cluster_cols=("Polymer",),
        ecfp_units=("polymer",),
        cluster_min_fraction=_STRUCTURAL_MIN_FRACTION,
    ),
    "dataset4_pervaporation": DatasetSpec(
        csv_path=_P.dataset4_csv,
        smiles_cols=(_C.dataset4_smiles,),
        x_cols=tuple(_C.x_cols[4]),
        y_cols=tuple(_C.y_cols[4]),
        cluster_cols=("Polymer",),
        ecfp_units=("polymer",),
        cluster_min_fraction=_STRUCTURAL_MIN_FRACTION,
    ),
    "dataset5_rg": DatasetSpec(
        csv_path=_P.dataset5_csv,
        smiles_cols=(_C.dataset5_smiles,),
        x_cols=tuple(_C.x_cols[5]),
        y_cols=tuple(_C.y_cols[5]),
        cluster_cols=_DATASET5_CLUSTER_COLS,
        ecfp_units=("Monomer",),
    ),
    "dataset6_reaction": DatasetSpec(
        csv_path=_P.dataset6_csv,
        smiles_cols=(_C.dataset6_smiles,),
        x_cols=tuple(_C.x_cols[6]),
        y_cols=tuple(_C.y_cols[6]),
        # Substrates are single small molecules with real 3D geometry, unlike dataset1's
        # two-fragment donor.acceptor strings.
        use_3d=True,
        cluster_cols=("Building Block",),
        ecfp_units=("Substrate",),
        cluster_min_fraction=_STRUCTURAL_MIN_FRACTION,
    ),
}


# The collaborator's two OOD groupings (github.com/ddomlab/GP_collab), imported by
# scripts/import_collab_clusters.py: `structure_cluster` clusters each unique molecule's
# ECFP6 counts, `continuous_cluster` clusters rows by their standardized numeric features.
COLLAB_CLUSTER_COLUMNS = ("structure_cluster", "continuous_cluster")
COLLAB_CLUSTERS_DIR = _P.data_dir / "processed" / "collab_clusters"


def load_collab_clusters(problem: str, column: str, y: np.ndarray) -> np.ndarray:
    """One of the collaborator's cluster columns, one label per loaded row.

    The labels are positional -- row i belongs to row i of `load_regression_data` -- so
    the file also carries the targets they were imported against, and `y` (as loaded
    now) must still match them. A dataset CSV that gains, loses or reorders rows fails
    here instead of silently pairing rows with another row's cluster.
    """
    if column not in COLLAB_CLUSTER_COLUMNS:
        raise ValueError(f"Unknown cluster column {column!r}; expected one of {COLLAB_CLUSTER_COLUMNS}.")
    path = COLLAB_CLUSTERS_DIR / f"{problem}.csv"
    if not path.exists():
        raise FileNotFoundError(f"No {path}. Run scripts/import_collab_clusters.py first.")
    table = pd.read_csv(path)
    imported_y = table[list(REGRESSION_PROBLEMS[problem].y_cols)].to_numpy(dtype=np.float32)
    if imported_y.shape != y.shape or not np.allclose(imported_y, y, equal_nan=True):
        raise ValueError(
            f"{path.name} was imported against different rows than {problem} loads now. "
            f"Re-run scripts/import_collab_clusters.py."
        )
    # Native label type (int, or str for dataset5's named structure clusters), so sorting
    # the labels gives the collaborator's group order.
    return table[column].to_numpy()


def min_cluster_size(spec: DatasetSpec, n_rows: int) -> int:
    """Smallest cluster eligible to be held out: 3 rows, or `cluster_min_fraction` of the data."""
    return max(3, math.ceil(spec.cluster_min_fraction * n_rows))


def _read_rows(spec: DatasetSpec) -> pd.DataFrame:
    """The dataset's rows that have every SMILES and every target, renumbered from 0."""
    df = pd.read_csv(spec.csv_path)
    return df.dropna(
        subset=list(spec.smiles_cols) + list(spec.y_cols)
    ).reset_index(drop=True)


# The collaborator's structure representation (github.com/ddomlab/GP_collab): ECFP6 count
# fingerprints, i.e. RDKit Morgan counts at radius 3 folded to 512 bits, one block per
# molecule. Their pipeline feeds the counts raw (no scaling) and puts these columns before
# the scalar features.
ECFP_RADIUS = 3
ECFP_BITS = 512


def ecfp_column_names(spec: DatasetSpec) -> list[str]:
    """Their unrolled column names, `{unit}_ECFP6_count_bit{i}`, molecule by molecule."""
    return [
        f"{unit}_ECFP{2 * ECFP_RADIUS}_count_bit{i}"
        for unit in spec.ecfp_units
        for i in range(ECFP_BITS)
    ]


def load_ecfp_features(spec: DatasetSpec) -> tuple[np.ndarray, list[str]]:
    """Each row's ECFP6 count fingerprints, row for row with `load_regression_data`.

    Computed from the SMILES with RDKit, then checked against the collaborator's own
    `{unit}_ECFP6_count_512bits` column in the same CSV, so a different RDKit build or an
    edited SMILES fails here instead of quietly training on other fingerprints. (Only
    their 512-bit columns are usable as stored: the longer ones were saved as truncated
    numpy strings, `[0 1 0 ... 0 0 0]`.)

    Returns:
        fingerprints: [n, 512 * len(ecfp_units)] raw counts as float32, one block per
            molecule in `smiles_cols` order (dataset1: donor bits, then acceptor bits).
        names: `ecfp_column_names(spec)`.
    """
    if len(spec.ecfp_units) != len(spec.smiles_cols):
        raise ValueError(
            f"{spec.csv_path.name}: ecfp_units {spec.ecfp_units} must name each of "
            f"smiles_cols {spec.smiles_cols}."
        )
    df = _read_rows(spec)
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=ECFP_RADIUS, fpSize=ECFP_BITS
    )
    blocks = []
    for smiles_col, unit in zip(spec.smiles_cols, spec.ecfp_units):
        smiles = df[smiles_col].astype(str)
        unique = {}
        for s in smiles.unique():
            mol = Chem.MolFromSmiles(s)
            if mol is None:
                raise ValueError(f"{spec.csv_path.name}: RDKit cannot parse {smiles_col} {s!r}.")
            unique[s] = generator.GetCountFingerprintAsNumPy(mol).astype(np.int64)
        fingerprints = np.stack([unique[s] for s in smiles])

        stored_col = f"{unit}_ECFP{2 * ECFP_RADIUS}_count_{ECFP_BITS}bits"
        if stored_col not in df:
            raise ValueError(f"{spec.csv_path.name} has no {stored_col} column to check against.")
        stored = np.stack(
            [np.array(cell.strip("[]").split(), dtype=np.int64) for cell in df[stored_col]]
        )
        if stored.shape != fingerprints.shape or not np.array_equal(stored, fingerprints):
            n_bad = (
                int((stored != fingerprints).any(axis=1).sum())
                if stored.shape == fingerprints.shape
                else len(df)
            )
            raise ValueError(
                f"{spec.csv_path.name}: RDKit {rdBase.rdkitVersion} gives other ECFP6 counts "
                f"than the stored {stored_col} on {n_bad} of {len(df)} rows."
            )
        blocks.append(fingerprints)
    return np.concatenate(blocks, axis=1).astype(np.float32), ecfp_column_names(spec)


def has_ecfp_columns(x_cols: list[str]) -> bool:
    """Whether a model's saved `x_cols` include fingerprint columns (an `--ecfp` run)."""
    return any("_ECFP" in col and "_count_bit" in col for col in x_cols)


def model_features(spec: DatasetSpec, x_features: np.ndarray, x_cols: list[str]) -> np.ndarray:
    """A saved model's raw input matrix, column for column with its saved `x_cols`.

    `x_features` holds the scalar columns from `load_regression_data`. An `--ecfp` model
    also took the fingerprint blocks in front of them (`load_ecfp_features`), so they are
    recomputed and prepended; anything else about the column list must match exactly, or
    the attributions would be read against the wrong features.
    """
    expected = list(spec.x_cols)
    if has_ecfp_columns(x_cols):
        fingerprints, names = load_ecfp_features(spec)
        x_features = np.concatenate([fingerprints, x_features], axis=1)
        expected = names + expected
    if list(x_cols) != expected:
        raise ValueError(
            f"{spec.csv_path.name}: the model's saved x_cols do not match the dataset's "
            f"columns ({len(x_cols)} saved, {len(expected)} rebuilt)."
        )
    return x_features


def feature_groups(spec: DatasetSpec, x_cols: list[str]) -> list[tuple[str, np.ndarray]]:
    """Attribution players for a tabular model: each molecule's fingerprint, then each scalar.

    A fingerprint block counts as one player (`"<unit> fingerprint"`, dataset1 has a donor
    and an acceptor block); every scalar `x_col` is its own player. Returns
    `(name, column indices)` pairs in column order. Without fingerprint columns every
    player is a single scalar column.
    """
    groups: list[tuple[str, np.ndarray]] = []
    if has_ecfp_columns(x_cols):
        for unit in spec.ecfp_units:
            prefix = f"{unit}_ECFP{2 * ECFP_RADIUS}_count_bit"
            cols = np.array([i for i, c in enumerate(x_cols) if c.startswith(prefix)])
            if len(cols) != ECFP_BITS:
                raise ValueError(f"Expected {ECFP_BITS} {prefix}* columns, found {len(cols)}.")
            groups.append((f"{unit} fingerprint", cols))
    for i, col in enumerate(x_cols):
        if not ("_ECFP" in col and "_count_bit" in col):
            groups.append((col, np.array([i])))
    return groups


def unit_smiles(spec: DatasetSpec) -> dict[str, np.ndarray]:
    """Each molecule's own SMILES column, keyed by its `ecfp_units` name, row for row with
    `load_regression_data` (whose dataset1 SMILES joins donor and acceptor with ".")."""
    df = _read_rows(spec)
    return {
        unit: df[col].astype(str).to_numpy()
        for unit, col in zip(spec.ecfp_units, spec.smiles_cols, strict=True)
    }


def load_regression_data(
    spec: DatasetSpec,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str], dict[str, np.ndarray] | None]:
    """Load one regression problem's SMILES, tabular features, targets, and cluster labels.

    Rows missing any SMILES or target value are dropped (a row must have every target
    present, since multi-target problems train one shared model across their columns).
    `impute_mean_cols` are mean-imputed from the (already NaN-dropped) column itself.

    Returns:
        smiles: [n] array of SMILES strings (donor and acceptor joined by "." for dataset1).
        x_features: [n, len(x_cols)] tabular feature matrix.
        y: [n, len(y_cols)] target matrix.
        target_names: `spec.y_cols`, aligned with y's columns.
        cluster_labels: {cluster_col: [n] array of labels}, or None if spec has no cluster_cols.
    """
    df = _read_rows(spec)

    if len(spec.smiles_cols) == 2:
        donor, acceptor = spec.smiles_cols
        smiles = (df[donor].astype(str) + "." + df[acceptor].astype(str)).to_numpy()
    else:
        smiles = df[spec.smiles_cols[0]].to_numpy(dtype=str)

    x_df = df[list(spec.x_cols)].copy()
    for col in spec.impute_mean_cols:
        x_df[col] = x_df[col].fillna(x_df[col].mean())
    x_features = x_df.to_numpy(dtype=np.float32)

    # Fail loudly rather than let NaNs reach the model as a silent NaN loss: any feature
    # column that gains missing values must be added to `impute_mean_cols` deliberately.
    if np.isnan(x_features).any():
        bad = [c for c in spec.x_cols if x_df[c].isna().any()]
        raise ValueError(
            f"{spec.csv_path.name}: feature columns {bad} still contain missing values. "
            f"Add them to the spec's impute_mean_cols."
        )

    y = df[list(spec.y_cols)].to_numpy(dtype=np.float32)

    cluster_labels = (
        {col: df[col].astype(str).to_numpy() for col in spec.cluster_cols}
        if spec.cluster_cols
        else None
    )

    return smiles, x_features, y, list(spec.y_cols), cluster_labels
