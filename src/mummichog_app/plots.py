"""Static figures (matplotlib): pathway enrichment overview and per-pathway feature plots."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from .trace import safe_name  # noqa: E402

# Categorical palette, assigned in fixed order (never cycled); a 9th+ compound folds into "other".
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
CONTEXT = "#c8c8c8"      # background (all features / non-significant pathways)
OTHER = "#7a7a7a"
TEXT = "#1f1f1f"
TEXT_2 = "#5c5c5c"
GRID = "#e6e6e6"


def _style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT_2)
    ax.tick_params(colors=TEXT_2, labelsize=8)
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def _label_points(ax, xs, ys, texts, *, fontsize=7.5, color=TEXT, min_gap_pt=11, dx_pt=8):
    """Label points to their right, spreading labels vertically so they do not overlap (leader lines)."""
    if not len(texts):
        return
    fig = ax.figure
    fig.canvas.draw()
    to_disp = ax.transData.transform
    pts = to_disp(np.column_stack([xs, ys]))
    gap = min_gap_pt * fig.dpi / 72
    order = np.argsort(-pts[:, 1])                    # top to bottom
    placed_y = []
    for i in order:
        y = pts[i, 1]
        if placed_y and placed_y[-1] - y < gap:
            y = placed_y[-1] - gap
        placed_y.append(y)
    inv = ax.transData.inverted()
    for i, y in zip(order, placed_y):
        tx, ty = inv.transform((pts[i, 0] + dx_pt * fig.dpi / 72, y))
        ax.annotate(texts[i], (xs[i], ys[i]), xytext=(tx, ty), textcoords="data", fontsize=fontsize,
                    color=color, va="center",
                    arrowprops=dict(arrowstyle="-", color=TEXT_2, linewidth=0.5, shrinkA=0, shrinkB=3))


def _neglog(p: pd.Series) -> pd.Series:
    return -np.log10(pd.to_numeric(p, errors="coerce").clip(lower=1e-300))


def _save(fig, path: Path, formats=("png", "svg")) -> list[Path]:
    path.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for fmt in formats:
        p = path.with_suffix(f".{fmt}")
        fig.savefig(p, dpi=200, bbox_inches="tight")
        out.append(p)
    plt.close(fig)
    return out


def significant_hits(enrichment: pd.DataFrame) -> pd.Series:
    """Significant hits per pathway in the unit of ``Expected`` and the pathway test.

    v2 tests empirical compounds (listed in ``cpd.hits``) while ``Hits.sig`` counts the KEGG compounds they match,
    isomers included. v1 tests compounds, so ``Hits.sig`` is already right.
    """
    ids = enrichment["cpd.hits"].fillna("").astype(str)
    return ids.str.split(";").str.len().where(ids.str.startswith("EC"), enrichment["Hits.sig"]).astype(float)


def plot_enrichment(enrichment: pd.DataFrame, out_path: str | Path, *, p_column: str = "P(Fisher)",
                    cutoff: float = 0.1, title: str | None = None, max_labels: int = 12) -> list[Path]:
    """Bubble plot: enrichment ratio (significant hits / Expected) vs -log10 p; size = significant hits.

    The ratio equals the "Enrichment Factor" of MetaboAnalystR's peaks-to-paths plot (see `significant_hits`).
    """
    df = enrichment.copy()
    df["hits"] = significant_hits(df)
    df["ratio"] = df["hits"] / df["Expected"].replace(0, np.nan)
    df["y"] = _neglog(df[p_column])
    df = df.dropna(subset=["ratio", "y"])
    sig = df[p_column] < cutoff

    fig, ax = plt.subplots(figsize=(7, 5))
    _style(ax)
    size = 25 + 30 * df["hits"]
    ax.scatter(df.loc[~sig, "ratio"], df.loc[~sig, "y"], s=size[~sig], color=CONTEXT,
               edgecolor="white", linewidth=1.5, label=f"{p_column} ≥ {cutoff}", zorder=2)
    ax.scatter(df.loc[sig, "ratio"], df.loc[sig, "y"], s=size[sig], color=SERIES[0], alpha=0.9,
               edgecolor="white", linewidth=1.5, label=f"{p_column} < {cutoff}", zorder=3)
    ax.axhline(-np.log10(cutoff), color=TEXT_2, linewidth=0.8, linestyle="--", zorder=1)
    lab = df[sig].nsmallest(max_labels, p_column)
    ax.set_xlim(right=max(df["ratio"].max(), 1) * 1.45)  # room for labels on the right
    _label_points(ax, lab["ratio"].to_numpy(), lab["y"].to_numpy(), lab["pathway"].tolist())
    ax.set_xlabel("Enrichment ratio (significant hits / expected)", color=TEXT, fontsize=9)
    ax.set_ylabel(f"−log10 {p_column}", color=TEXT, fontsize=9)
    ax.set_title(title or "Mummichog pathway enrichment", color=TEXT, fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="lower right", markerscale=0.6)
    ax.text(0, -0.13, "Bubble size = significant hits (empirical compounds in mummichog v2). "
            "Compound identities are putative (mass match only).",
            transform=ax.transAxes, fontsize=7, color=TEXT_2)
    return _save(fig, Path(out_path))


def plot_pathway_features(pathway: str, traced: pd.DataFrame, features: pd.DataFrame, out_path: str | Path, *,
                          pvalue: float = 0.05, title_suffix: str = "") -> list[Path]:
    """Volcano-style plot of all features (grey) with the pathway's features coloured by compound.

    x = t statistic (or m/z if the input has none), y = -log10 p.
    """
    t = traced[traced["pathway"] == pathway]
    use_t = features["t"].notna().any()
    xcol, xlabel = ("t", "t statistic") if use_t else ("mz", "m/z")

    fig, ax = plt.subplots(figsize=(7, 5))
    _style(ax)
    ax.scatter(features[xcol], _neglog(features["p"]), s=6, color=CONTEXT, linewidth=0, zorder=1,
               label="all features")
    ax.axhline(-np.log10(pvalue), color=TEXT_2, linewidth=0.8, linestyle="--", zorder=1)

    # one point per (compound, feature); compounds ordered by their best p, colours in fixed order
    order = t.groupby("kegg_id")["p"].min().sort_values().index.tolist()
    for i, kegg in enumerate(order):
        g = t[t["kegg_id"] == kegg].drop_duplicates("feature_id")
        if i < len(SERIES):
            color, label = SERIES[i], f"{g['compound'].iat[0]} ({kegg})"
        else:
            color, label = OTHER, f"other compounds ({len(order) - len(SERIES)})" if i == len(SERIES) else None
        ax.scatter(g[xcol], _neglog(g["p"]), s=50, color=color, edgecolor="white", linewidth=1.5, zorder=3,
                   label=label)
    # label the most significant pathway features with their feature id (selectively: at most 8)
    lab = t[t["feature_sig"]].drop_duplicates("feature_id").nsmallest(8, "p")
    _label_points(ax, lab[xcol].to_numpy(dtype=float), _neglog(lab["p"]).to_numpy(),
                  lab["feature_id"].astype(str).tolist(), fontsize=6.5, color=TEXT_2, min_gap_pt=9)
    if use_t:
        ax.axvline(0, color=TEXT_2, linewidth=0.6, zorder=1)
    ax.set_xlabel(xlabel, color=TEXT, fontsize=9)
    ax.set_ylabel("−log10 p (feature)", color=TEXT, fontsize=9)
    ax.set_title(f"{pathway}{title_suffix}: matched features", color=TEXT, fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.text(0, -0.13, f"Dashed line: p = {pvalue}. Compound identities are putative (mass match only).",
            transform=ax.transAxes, fontsize=7, color=TEXT_2)
    return _save(fig, Path(out_path))


def plot_all_pathways(summary: pd.DataFrame, traced: pd.DataFrame, features: pd.DataFrame, out_dir: str | Path,
                      *, pvalue: float = 0.05) -> list[Path]:
    out = []
    for i, pathway in enumerate(summary["pathway"], start=1):
        if (traced["pathway"] == pathway).any():
            out += plot_pathway_features(pathway, traced, features,
                                         Path(out_dir) / f"{i:02d}_{safe_name(pathway)}", pvalue=pvalue)
    return out
