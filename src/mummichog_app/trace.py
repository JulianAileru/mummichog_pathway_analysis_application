"""Trace mummichog pathway hits back to the compounds and input features behind them.

MetaboAnalystR reports, per pathway, only the significant *empirical compounds* (``cpd.hits``, e.g.
``EC0004;EC0005``). The chain back to features is:

    pathway --cpd.hits--> empirical compound IDs
            --matched_compound_all, keeping KEGG IDs that are members of the pathway--> (compound, adduct, m/z, RT)
            --join on (m/z rounded to 4 dp, RT)--> input feature (feature_id, p, t, ...)

The KEGG-membership filter matters because one empirical compound can hold several isomers of which only some
belong to the pathway. As a self-check, the number of distinct compounds recovered per pathway must equal
mummichog's own ``Hits.sig``.
"""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from .inputs import MZ_DECIMALS

RT_DECIMALS = 4

# Enrichment-table columns copied onto each traced row (missing ones, e.g. P(Gamma) in v1, become NaN).
PATHWAY_COLUMNS = {
    "Pathway Number": "pathway_number",
    "Pathway total": "pathway_size",
    "Hits.total": "hits_total",
    "Hits.sig": "hits_sig",
    "Expected": "expected",
    "P(Fisher)": "p_fisher",
    "P(Gamma)": "p_gamma",
    "AdjP.Fisher": "adjp_fisher",
    "AdjP.Gamma": "adjp_gamma",
}

SUMMARY_COLUMNS = ["pathway", "pathway_number", "P(Fisher)", "P(Gamma)", "hits sig/total", "pathway_size",
                   "n_compounds", "n_features", "n_sig_features", "sig_features",
                   "compounds (putative, mass-matched)"]


class TraceError(ValueError):
    """The trace could not reproduce mummichog's results (wrong library, features or outputs)."""


# --- readers ---------------------------------------------------------------------------------------------

def read_enrichment(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    first = df.columns[0]
    if first.startswith("Unnamed") or first == "":
        df = df.rename(columns={first: "pathway"})
    return df


def read_matches(path: str | Path) -> pd.DataFrame:
    return pd.read_csv(path)


def read_library(pathways_csv: str | Path, compounds_csv: str | Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Library exported by run_psea.R: pathways (pathway, kegg) and compounds (kegg, name, mw, hmdb)."""
    pw = pd.read_csv(pathways_csv, dtype=str)
    cpd = pd.read_csv(compounds_csv, dtype={"kegg": str, "name": str, "hmdb": str})
    return pw, cpd


# --- trace -----------------------------------------------------------------------------------------------

def _rt_key(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce").round(RT_DECIMALS)


def join_matches_to_features(matches: pd.DataFrame, features: pd.DataFrame, strict: bool = True) -> pd.DataFrame:
    """Attach input features to every m/z -> compound match (one row per match x feature)."""
    m = matches.rename(columns={"Matched.Compound": "kegg_id", "Matched.Form": "adduct",
                                "Empirical.Compound": "empirical_compound", "Mass.Diff": "mass_diff"}).copy()
    m["_mz"] = pd.to_numeric(m["Query.Mass"]).round(MZ_DECIMALS)
    f = features.copy()
    f["_mz"] = f["mz"].round(MZ_DECIMALS)
    use_rt = "Retention.Time" in m.columns and m["Retention.Time"].notna().any() and f["rt"].notna().any()
    keys = ["_mz"]
    if use_rt:
        m["_rt"] = _rt_key(m["Retention.Time"])
        f["_rt"] = _rt_key(f["rt"])
        keys.append("_rt")
    out = m.merge(f, on=keys, how="left")
    unmatched = out["feature_id"].isna()
    if unmatched.any():
        sample = out.loc[unmatched, "Query.Mass"].unique()[:5]
        msg = (f"{int(unmatched.sum())} matched m/z value(s) have no input feature (e.g. {list(sample)}); "
               f"were the features prepared from the same input as the MetaboAnalystR run?")
        if strict:
            raise TraceError(msg)
        warnings.warn(msg, stacklevel=2)
    return out.drop(columns=[c for c in ("_mz", "_rt") if c in out.columns])


def trace_pathways(enrichment: pd.DataFrame, matches: pd.DataFrame, features: pd.DataFrame,
                   lib_pathways: pd.DataFrame, lib_compounds: pd.DataFrame, *, pvalue: float = 0.05,
                   strict: bool = True) -> pd.DataFrame:
    """One row per (pathway, compound, feature) for every pathway with significant hits.

    ``feature_sig`` marks features with p < ``pvalue``: an empirical compound counts as significant if any of
    its features is, so non-significant features sharing that compound are listed too.
    """
    joined = join_matches_to_features(matches, features, strict=strict)
    members = lib_pathways.groupby("pathway")["kegg"].apply(set).to_dict()
    feature_cols = [c for c in features.columns if c not in ("mz", "rt")] + ["mz", "rt"]

    rows, problems = [], []
    for _, r in enrichment.dropna(subset=["cpd.hits"]).iterrows():
        ecs = set(str(r["cpd.hits"]).split(";"))
        if r["pathway"] not in members:
            problems.append(f"{r['pathway']}: not in the library")
            continue
        hit = joined[joined["empirical_compound"].isin(ecs) & joined["kegg_id"].isin(members[r["pathway"]])]
        n_cpd = hit["kegg_id"].nunique()
        if "Hits.sig" in r and n_cpd != int(r["Hits.sig"]):
            problems.append(f"{r['pathway']}: traced {n_cpd} compounds, mummichog Hits.sig = {int(r['Hits.sig'])}")
        hit = hit.assign(pathway=r["pathway"], **{new: r.get(old, np.nan) for old, new in PATHWAY_COLUMNS.items()})
        rows.append(hit)
    if problems:
        msg = "trace does not reproduce mummichog's hits:\n  " + "\n  ".join(problems[:20])
        if strict:
            raise TraceError(msg)
        warnings.warn(msg, stacklevel=2)

    cpd = lib_compounds.rename(columns={"kegg": "kegg_id", "name": "compound", "hmdb": "hmdb"})
    cpd = cpd[[c for c in ("kegg_id", "compound", "hmdb") if c in cpd.columns]]
    pathway_cols = ["pathway"] + list(PATHWAY_COLUMNS.values())
    match_cols = ["kegg_id", "compound", "hmdb", "empirical_compound", "adduct", "mass_diff"]
    if not rows:
        return pd.DataFrame(columns=pathway_cols + match_cols + feature_cols + ["feature_sig"])
    res = pd.concat(rows, ignore_index=True).merge(cpd, on="kegg_id", how="left")
    res["feature_sig"] = res["p"] < pvalue
    cols = pathway_cols + match_cols + feature_cols + ["feature_sig"]
    res = res[[c for c in cols if c in res.columns]]
    return res.sort_values(["p_fisher", "pathway", "compound", "p"], na_position="last").reset_index(drop=True)


def summarize(traced: pd.DataFrame, enrichment: pd.DataFrame, cutoff: float = 0.1,
              p_column: str = "P(Fisher)") -> pd.DataFrame:
    """One row per pathway with ``p_column`` < ``cutoff``, listing its compounds (sorted by best feature p)."""
    if p_column not in enrichment.columns:
        raise KeyError(f"{p_column!r} not in the enrichment table; columns are {list(enrichment.columns)}")
    sig = enrichment[enrichment[p_column] < cutoff].sort_values(p_column)
    out = []
    for _, r in sig.iterrows():
        t = traced[traced["pathway"] == r["pathway"]]
        comps = []
        for kegg, g in sorted(t.groupby("kegg_id"), key=lambda kv: kv[1]["p"].min()):
            best = g.loc[g["feature_sig"], "p"]
            label = f"{g['compound'].iat[0]} ({kegg})"
            comps.append(label + (f" [min p {best.min():.1e}]" if len(best) else ""))
        out.append({
            "pathway": r["pathway"],
            "pathway_number": r.get("Pathway Number", np.nan),
            "P(Fisher)": r.get("P(Fisher)", np.nan),
            "P(Gamma)": r.get("P(Gamma)", np.nan),
            "hits sig/total": f"{r.get('Hits.sig', '?')}/{r.get('Hits.total', '?')}",
            "pathway_size": r.get("Pathway total", np.nan),
            "n_compounds": t["kegg_id"].nunique(),
            "n_features": t["feature_id"].nunique(),
            "n_sig_features": t.loc[t["feature_sig"], "feature_id"].nunique(),
            "sig_features": ";".join(t.loc[t["feature_sig"]].sort_values("p")["feature_id"].astype(str).unique()),
            "compounds (putative, mass-matched)": "; ".join(comps),
        })
    return pd.DataFrame(out, columns=SUMMARY_COLUMNS)  # keeps the header when no pathway passes


def safe_name(text: str, maxlen: int = 80) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("_")[:maxlen] or "pathway"
