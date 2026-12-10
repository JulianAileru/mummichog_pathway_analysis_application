"""Read a peak list, convert neutral masses to ions, and write the mummichog input file.

The standardized feature table has one row per input feature:

    feature_id, mz, rt, p, t, mass, mass_type, dup_mz_rt, <carry columns>

``mz`` is rounded to 4 decimals, as written to the mummichog input; it is the key (with ``rt``) used to join
MetaboAnalystR's matches back to features.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

PROTON = 1.007276  # mass of a proton; [M+H]+ = M + PROTON, [M-H]- = M - PROTON
MZ_DECIMALS = 4

# Candidate source column names per role, tried in order (case-insensitive) when not mapped explicitly.
COLUMN_ALIASES: dict[str, tuple[str, ...]] = {
    "mass": ("mass", "m.z", "mz", "m/z", "mzmed", "query.mass"),
    "mass_type": ("mass_type", "masstype"),
    "rt": ("rt_min", "r.t", "rt", "retention_time", "rtmed", "retention.time"),
    "p": ("p", "p.value", "pvalue", "p_value", "pval"),
    "t": ("t", "t.stat", "t.score", "t_stat", "tstat", "statistic"),
    "feature_id": ("feature_name", "feature_id", "feature", "id"),
}
REQUIRED_ROLES = ("mass", "p")


@dataclass
class PreparedInput:
    features: pd.DataFrame
    mummichog_input: Path
    features_path: Path
    peak_format: str


def read_table(path: str | Path, sheet: str | None = None) -> pd.DataFrame:
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in (".xlsx", ".xlsm", ".xls"):
        return pd.read_excel(path, sheet_name=sheet if sheet is not None else 0)
    if sheet is not None:
        raise ValueError(f"sheet={sheet!r} given for non-Excel file {path}")
    if suffix == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep=None, engine="python")  # .tsv / .txt: sniff tab vs comma


def resolve_columns(df: pd.DataFrame, mapping: dict[str, str] | None = None) -> dict[str, str | None]:
    """Map each role to a column of ``df``: explicit mapping first, then aliases."""
    mapping = mapping or {}
    lower = {c.lower(): c for c in df.columns}
    out: dict[str, str | None] = {}
    for role, aliases in COLUMN_ALIASES.items():
        if role in mapping and mapping[role] is not None:
            if mapping[role] not in df.columns:
                raise KeyError(f"column {mapping[role]!r} (mapped to {role!r}) not in input; "
                               f"columns are {list(df.columns)}")
            out[role] = mapping[role]
        else:
            out[role] = next((lower[a] for a in aliases if a in lower), None)
    missing = [r for r in REQUIRED_ROLES if out[r] is None]
    if missing:
        raise KeyError(f"could not find column(s) for {missing}; columns are {list(df.columns)}. "
                       f"Map them with `columns:` in the config.")
    return out


def to_ion_mz(mass: pd.Series, mass_type: pd.Series | None, ion_mode: str,
              neutral_label: str = "neutral") -> pd.Series:
    """Convert neutral masses to [M+H]+ (positive) or [M-H]- (negative); other rows are already m/z."""
    if mass_type is None:
        return mass.astype(float)
    neutral = mass_type.astype(str).str.strip().str.lower() == neutral_label.lower()
    shift = PROTON if ion_mode == "positive" else -PROTON
    return mass.astype(float) + np.where(neutral, shift, 0.0)


def standardize(df: pd.DataFrame, columns: dict[str, str] | None = None, ion_mode: str = "positive",
                neutral_label: str = "neutral", carry_columns: list[str] | tuple[str, ...] = ()) -> pd.DataFrame:
    """Return the standardized feature table (see module docstring)."""
    cols = resolve_columns(df, columns)
    missing_carry = [c for c in carry_columns if c not in df.columns]
    if missing_carry:
        raise KeyError(f"carry_columns not in input: {missing_carry}")

    out = pd.DataFrame(index=df.index)
    if cols["feature_id"] is not None:
        out["feature_id"] = df[cols["feature_id"]].astype(str)
    else:
        out["feature_id"] = [f"F{i + 1:05d}" for i in range(len(df))]
    mass_type = df[cols["mass_type"]] if cols["mass_type"] else None
    out["mz"] = to_ion_mz(df[cols["mass"]], mass_type, ion_mode, neutral_label).round(MZ_DECIMALS)
    out["rt"] = pd.to_numeric(df[cols["rt"]], errors="coerce") if cols["rt"] else np.nan
    out["p"] = pd.to_numeric(df[cols["p"]], errors="coerce")
    out["t"] = pd.to_numeric(df[cols["t"]], errors="coerce") if cols["t"] else np.nan
    out["mass"] = pd.to_numeric(df[cols["mass"]], errors="coerce")
    out["mass_type"] = mass_type.astype(str) if mass_type is not None else "mz"
    for c in carry_columns:
        if c not in out.columns:
            out[c] = df[c]

    if out["feature_id"].duplicated().any():
        dups = out.loc[out["feature_id"].duplicated(), "feature_id"].unique()[:5]
        raise ValueError(f"feature IDs are not unique, e.g. {list(dups)}")
    bad = out["mz"].isna() | out["p"].isna()
    if bad.any():
        warnings.warn(f"dropping {int(bad.sum())} feature(s) with missing m/z or p-value", stacklevel=2)
        out = out[~bad]
    if ((out["p"] < 0) | (out["p"] > 1)).any():
        raise ValueError("p-values must be between 0 and 1")

    # A neutral mass + H can land exactly on another feature's measured m/z at the same RT; mummichog
    # cannot tell such features apart, so both are kept and flagged.
    key = ["mz", "rt"] if out["rt"].notna().any() else ["mz"]
    out["dup_mz_rt"] = out.duplicated(key, keep=False)
    if out["dup_mz_rt"].any():
        warnings.warn(f"{int(out['dup_mz_rt'].sum())} features share an m/z + RT with another feature "
                      f"(e.g. a converted neutral mass equal to a measured ion); they cannot be told apart "
                      f"in the pathway trace and are flagged in `dup_mz_rt`", stacklevel=2)
    return out.reset_index(drop=True)


def write_mummichog_input(features: pd.DataFrame, path: str | Path) -> str:
    """Write the tab-separated mummichog peak list; return the MetaboAnalystR peak format code."""
    has_rt = features["rt"].notna().all()
    if features["rt"].notna().any() and not has_rt:
        raise ValueError("some features have a retention time and some do not")
    out = pd.DataFrame({"m.z": features["mz"]})
    if has_rt:
        out["r.t"] = features["rt"]
    out["p.value"] = features["p"]
    if features["t"].notna().any():
        out["t.stat"] = features["t"]
    out.to_csv(path, sep="\t", index=False)
    return "rmp" if has_rt else "mp"


def prepare_input(path: str | Path, out_dir: str | Path, *, sheet: str | None = None,
                  columns: dict[str, str] | None = None, ion_mode: str = "positive",
                  neutral_label: str = "neutral", carry_columns: list[str] | tuple[str, ...] = ()) -> PreparedInput:
    """Read ``path``, standardize it, and write ``mummichog_input.txt`` + ``features.tsv`` to ``out_dir``."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    features = standardize(read_table(path, sheet), columns, ion_mode, neutral_label, carry_columns)
    mummi = out_dir / "mummichog_input.txt"
    peak_format = write_mummichog_input(features, mummi)
    features_path = out_dir / "features.tsv"
    features.to_csv(features_path, sep="\t", index=False)
    return PreparedInput(features, mummi, features_path, peak_format)
