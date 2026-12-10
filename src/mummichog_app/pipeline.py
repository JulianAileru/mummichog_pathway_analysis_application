"""End-to-end pipeline: prepare input -> MetaboAnalystR PSEA -> trace pathways to features -> plots.

Output layout per input (``<output_dir>/<run name>/``):

    mummichog_input.txt      peak list given to MetaboAnalystR (neutral masses converted to ions)
    features.tsv             standardized features (join key back to results)
    raw/                     MetaboAnalystR outputs, exported library, params.json, r_log.txt
    pathway_features.tsv     one row per (pathway, compound, feature)
    pathway_summary.tsv      one row per pathway below the cutoff
    plots/                   enrichment.png/svg, pathways/<nn>_<pathway>.png/svg

plus ``<output_dir>/all_pathway_summary.tsv`` across inputs.
"""

from __future__ import annotations

import re
import traceback
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from . import plots as _plots
from .config import Config, InputSpec
from .inputs import prepare_input
from .r_runner import run_psea
from .trace import read_enrichment, read_library, read_matches, summarize, trace_pathways


@dataclass
class RunResult:
    name: str
    out_dir: Path
    features: pd.DataFrame | None = None
    enrichment: pd.DataFrame | None = None
    pathway_features: pd.DataFrame | None = None
    summary: pd.DataFrame | None = None
    plots: list[Path] = field(default_factory=list)
    error: str | None = None

    @property
    def ok(self) -> bool:
        return self.error is None


def enhance(raw_dir: str | Path, features: pd.DataFrame, out_dir: str | Path, cfg: Config,
            *, enrichment_csv: str | Path | None = None, matches_csv: str | Path | None = None,
            library_dir: str | Path | None = None, title: str | None = None) -> RunResult:
    """Trace + summarize + plot from MetaboAnalystR outputs in ``raw_dir`` (works on old runs too)."""
    raw_dir, out_dir = Path(raw_dir), Path(out_dir)
    lib_dir = Path(library_dir) if library_dir else raw_dir
    enrichment = read_enrichment(enrichment_csv or _one(raw_dir, "*pathway_enrichment*.csv"))
    matches = read_matches(matches_csv or _one(raw_dir, "*matched_compound_all*.csv"))
    lib_pw, lib_cpd = read_library(_one(lib_dir, "*pathways.csv"), _one(lib_dir, "*compounds.csv"))

    traced = trace_pathways(enrichment, matches, features, lib_pw, lib_cpd,
                            pvalue=cfg.mummichog.pvalue, strict=cfg.trace.strict)
    summary = summarize(traced, enrichment, cfg.trace.pathway_p_cutoff, cfg.trace.pathway_p_column)
    out_dir.mkdir(parents=True, exist_ok=True)
    traced.to_csv(out_dir / "pathway_features.tsv", sep="\t", index=False)
    summary.to_csv(out_dir / "pathway_summary.tsv", sep="\t", index=False)

    figs: list[Path] = []
    if cfg.plots:
        figs += _plots.plot_enrichment(enrichment, out_dir / "plots" / "enrichment",
                                       p_column=cfg.trace.pathway_p_column, cutoff=cfg.trace.pathway_p_cutoff,
                                       title=title)
        figs += _plots.plot_all_pathways(summary, traced, features, out_dir / "plots" / "pathways",
                                         pvalue=cfg.mummichog.pvalue)
    return RunResult(out_dir.name, out_dir, features, enrichment, traced, summary, figs)


def run_one(spec: InputSpec, cfg: Config) -> RunResult:
    out_dir = Path(cfg.output_dir) / spec.run_name
    prep = prepare_input(spec.path, out_dir, sheet=spec.sheet, columns=cfg.columns,
                         ion_mode=cfg.mummichog.ion_mode, neutral_label=cfg.neutral_label,
                         carry_columns=cfg.carry_columns)
    run_psea(prep.mummichog_input, out_dir / "raw", cfg.mummichog, prep.peak_format, cfg.r)
    res = enhance(out_dir / "raw", prep.features, out_dir, cfg, title=f"{spec.run_name}: mummichog pathway enrichment")
    res.name = spec.run_name
    return res


def run_pipeline(cfg: Config, only: str | None = None, log=print) -> list[RunResult]:
    """Run every input in ``cfg`` (optionally those whose run name matches the regex ``only``).

    A failing input is reported and skipped; the others still run.
    """
    specs = [s for s in cfg.inputs if not only or re.search(only, s.run_name)]
    if not specs:
        raise ValueError("no inputs to run" + (f" matching {only!r}" if only else ""))
    results = []
    for spec in specs:
        try:
            res = run_one(spec, cfg)
            n = len(res.summary)
            log(f"done   {spec.run_name}: {n} pathway(s) below {cfg.trace.pathway_p_column} < "
                f"{cfg.trace.pathway_p_cutoff}, {len(res.pathway_features)} pathway-feature rows")
        except Exception as e:  # noqa: BLE001 - report and continue with the next input
            res = RunResult(spec.run_name, Path(cfg.output_dir) / spec.run_name, error=f"{type(e).__name__}: {e}")
            log(f"FAILED {spec.run_name}: {res.error}")
            if not isinstance(e, (RuntimeError, ValueError, KeyError)):
                log(traceback.format_exc())
        results.append(res)

    combined = [r.summary.assign(run=r.name) for r in results if r.ok and r.summary is not None]
    if combined:
        all_sum = pd.concat(combined, ignore_index=True)
        all_sum = all_sum[["run"] + [c for c in all_sum.columns if c != "run"]]
        all_sum.to_csv(Path(cfg.output_dir) / "all_pathway_summary.tsv", sep="\t", index=False)
    return results


def _one(folder: Path, pattern: str) -> Path:
    hits = sorted(Path(folder).glob(pattern))
    if len(hits) != 1:
        raise FileNotFoundError(f"expected exactly one {pattern} in {folder}, found {len(hits)}"
                                + (f": {[h.name for h in hits]}" if hits else ""))
    return hits[0]
