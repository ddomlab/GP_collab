import json
from pathlib import Path
from typing import Callable, Optional, Union

import numpy as np
import pandas as pd
from sklearn.experimental import enable_iterative_imputer
from sklearn.impute import IterativeImputer, KNNImputer, SimpleImputer
from sklearn.impute._base import _BaseImputer
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import MinMaxScaler, OneHotEncoder, PowerTransformer, QuantileTransformer, StandardScaler
HERE: Path = Path(__file__).resolve().parent
DATASETS: Path = HERE.parent.parent / "datasets"

scaler_factory: dict[str, type] = {"MinMax": MinMaxScaler, "Standard": StandardScaler}
radius_to_bits: dict[int, int] = {3: 512, 4: 1024, 5: 2048, 6: 4096}


def unroll_lists_to_columns(df: pd.DataFrame, unroll_cols: list[str], new_col_names: list[str]) -> pd.DataFrame:
    """
    Unroll a list of lists into columns of a DataFrame.

    Args:
        df: DataFrame to unroll.
        unroll_cols: List of columns containing list to unroll.
        new_col_names: List of new column names.

    Returns:
        DataFrame with unrolled columns.
    """
    rolled_cols: pd.DataFrame = df[unroll_cols]
    # rolled_cols: pd.DataFrame = df
    unrolled_df: pd.DataFrame = pd.concat([rolled_cols[col].apply(pd.Series) for col in rolled_cols.columns], axis=1)
    unrolled_df.columns = new_col_names
    return unrolled_df


def unroll_ECFP(df: pd.DataFrame, col_names: list[str], unit_name:list[str],
                vector_type:str ,radius: int = 0, n_bits: int = 0,**kwargs) -> pd.DataFrame:
    new_ecfp_col_names = [
        f"{uni}_ECFP{2 * radius}_{vector_type}_bit{i}"
        for uni in unit_name
        for i in range(n_bits)
    ]
    new_df: pd.DataFrame = unroll_lists_to_columns(df, col_names, new_ecfp_col_names)
    return new_df



def unroll_Mordred_descriptors(df: pd.DataFrame, col_names: list[str], unit_name:str,
                        **kwargs) -> pd.DataFrame:
    
    descriptors: pd.Series = df[col_names].squeeze()
    mordred_descriptors_urolled: pd.DataFrame = pd.DataFrame.from_records(descriptors)
    mordred_descriptors: pd.DataFrame = mordred_descriptors_urolled.rename(columns=lambda x: f"{unit_name} Mordred {x}")
    return mordred_descriptors

def unroll_MACCS(df: pd.DataFrame, col_names: list[str], unit_name:str,
                        **kwargs):
    new_ecfp_col_names: list[str] = [f"{unit_name}_MACCS_bit{i}" for i in range(1,168)]
    new_df: pd.DataFrame = unroll_lists_to_columns(df, col_names, new_ecfp_col_names)
    new_df: pd.DataFrame = new_df.astype('uint32')
    return new_df


def unroll_OHE(
    df: pd.DataFrame, col_names: list[str], unit_name: str, **kwargs
) -> pd.DataFrame:
    """Expand one molecular unit's rolled one-hot vectors into columns."""
    if df.empty:
        return pd.DataFrame(index=df.index)

    vectors = np.stack(df[col_names[0]].to_numpy())
    columns = [f"{unit_name}_OHE_bit{i}" for i in range(vectors.shape[1])]
    return pd.DataFrame(vectors, index=df.index, columns=columns)


def replace_dummy_atoms_with_carbon(smiles: str) -> str:
    """Convert RDKit dummy/wildcard atoms (*) into carbon atoms."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")

    if not any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        return smiles

    rwmol = Chem.RWMol(mol)
    for atom in rwmol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomicNum(6)
            atom.SetIsotope(0)
            atom.SetAtomMapNum(0)
            atom.SetFormalCharge(0)
            atom.SetNoImplicit(False)

    converted_mol = rwmol.GetMol()
    Chem.SanitizeMol(converted_mol)
    return Chem.MolToSmiles(converted_mol, canonical=True)


def unroll_HDF(
        df: pd.DataFrame,
        SMILES_columns: list[str],
        unit_name: list[str],
        depth: int,
        n_bits: int,
        **kwargs,
        ) -> pd.DataFrame:
    """Encode SMILES columns with one dataset-derived HDF atom vocabulary."""
    from hyper_fingerprints import Encoder
    from rdkit import Chem

    if len(SMILES_columns) != len(unit_name):
        raise ValueError("SMILES_columns and unit_name must have the same length.")

    missing_columns = [
        column for column in SMILES_columns if column not in df.columns
    ]
    if missing_columns:
        raise ValueError(
            f"SMILES column(s) missing from the dataset: {missing_columns}."
        )

    # Parse each distinct molecule only once. All molecular-unit columns share
    # one atom vocabulary so their HDF feature blocks use the same codebook.
    unique_smiles = pd.unique(
        df.loc[:, SMILES_columns].to_numpy().reshape(-1)
    )
    converted_smiles: dict[str, str] = {}
    atom_type_set: set[str] = set()
    for value in unique_smiles:
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"Missing or invalid SMILES value: {value!r}")
        converted = replace_dummy_atoms_with_carbon(value)
        mol = Chem.MolFromSmiles(converted)
        if mol is None:
            raise ValueError(f"Invalid SMILES value: {value!r}")
        converted_smiles[value] = converted
        atom_type_set.update(atom.GetSymbol() for atom in mol.GetAtoms())

    if not atom_type_set:
        raise ValueError(
            "No atom types were found in the configured SMILES columns."
        )
    atom_types = sorted(atom_type_set)

    enc = Encoder(
                dimension=n_bits,      # hypervector size
                depth=depth,            # message-passing layers (structural context radius)
                seed=42,          # random seed for reproducible codebook generation
                normalize=True,   
                backend="auto",     # "auto" | "rust" | "numpy"
                atom_types=atom_types,
                )

    encoded_units: list[pd.DataFrame] = []
    for unit, smiles_col in zip(unit_name, SMILES_columns):
        smiles = df[smiles_col].map(converted_smiles).tolist()
        encoded_smiles = enc.encode(smiles)
        # Create column names for the encoded features
        column_names = [
            f"{unit}_HDF_depth{depth}_{n_bit}bit"
            for n_bit in range(n_bits)
        ]
        encoded_units.append(
            pd.DataFrame(encoded_smiles, index=df.index, columns=column_names)
        )

    return pd.concat(encoded_units, axis=1)


unrolling_factory: dict[str, Callable] = {
                                          "ECFP":                 unroll_ECFP,
                                          "Mordred":              unroll_Mordred_descriptors,
                                          "MACCS":                unroll_MACCS,
                                          "OHE":                  unroll_OHE,
                                          "HDF":                  unroll_HDF,
                                          }










