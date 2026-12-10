"""mummichog-app: run MetaboAnalystR mummichog PSEA and trace significant pathways to input features.

Commands:
  run CONFIG       prepare inputs, run PSEA in R, trace pathways -> features, plot
  prepare CONFIG   only write the mummichog input + features table for each input (no R)
  trace            enhance existing MetaboAnalystR outputs (e.g. from an earlier run)
  check-r          check that MetaboAnalystR loads in the renv

Inputs given with --input override those in the config; Excel sheets as PATH::SHEET.
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

from .config import Config, InputSpec, load_config
from .inputs import prepare_input, read_table, standardize
from .pipeline import enhance, run_pipeline
from .r_runner import RPipelineError, check_r


def _config(args) -> Config:
    cfg = load_config(args.config) if getattr(args, "config", None) else Config()
    if getattr(args, "input", None):
        cfg.inputs = [InputSpec.parse(s) for s in args.input]
    if getattr(args, "output_dir", None):
        cfg.output_dir = Path(args.output_dir)
    if getattr(args, "no_plots", False):
        cfg.plots = False
    return cfg


def cmd_run(args) -> int:
    cfg = _config(args)
    results = run_pipeline(cfg, only=args.only)
    failed = [r for r in results if not r.ok]
    print(f"\n{len(results) - len(failed)} of {len(results)} done. Results in {cfg.output_dir}")
    return 1 if failed else 0


def cmd_prepare(args) -> int:
    cfg = _config(args)
    for spec in cfg.inputs:
        prep = prepare_input(spec.path, Path(cfg.output_dir) / spec.run_name, sheet=spec.sheet,
                             columns=cfg.columns, ion_mode=cfg.mummichog.ion_mode,
                             neutral_label=cfg.neutral_label, carry_columns=cfg.carry_columns)
        n_neutral = int((prep.features["mass_type"].str.lower() == cfg.neutral_label.lower()).sum())
        print(f"{spec.run_name}: {len(prep.features)} features ({n_neutral} neutral -> ion), "
              f"format {prep.peak_format} -> {prep.mummichog_input}")
    return 0


def cmd_trace(args) -> int:
    cfg = _config(args)
    if len(cfg.inputs) != 1:
        raise SystemExit("trace needs exactly one --input (or one input in the config)")
    spec = cfg.inputs[0]
    features = standardize(read_table(spec.path, spec.sheet), cfg.columns, cfg.mummichog.ion_mode,
                           cfg.neutral_label, cfg.carry_columns)
    out = Path(args.out or Path(cfg.output_dir) / spec.run_name)
    res = enhance(args.raw_dir, features, out, cfg, enrichment_csv=args.enrichment, matches_csv=args.matches,
                  library_dir=args.library_dir, title=f"{spec.run_name}: mummichog pathway enrichment")
    print(f"{spec.run_name}: {len(res.summary)} pathway(s) in summary, {len(res.pathway_features)} "
          f"pathway-feature rows -> {out}")
    return 0


def cmd_check_r(args) -> int:
    cfg = _config(args)
    print(check_r(cfg.r))
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="mummichog-app", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)

    def common(p, config_required=True):
        if config_required:
            p.add_argument("config", help="YAML config file")
        else:
            p.add_argument("--config", help="YAML config file (column mapping, ion mode, ...)")
        p.add_argument("--input", action="append", metavar="PATH[::SHEET]", help="input table (repeatable)")
        p.add_argument("--output-dir", help="override output_dir")

    p = sub.add_parser("run", help="full pipeline")
    common(p)
    p.add_argument("--only", metavar="REGEX", help="only run inputs whose run name matches")
    p.add_argument("--no-plots", action="store_true")
    p.set_defaults(func=cmd_run)

    p = sub.add_parser("prepare", help="write mummichog inputs only")
    common(p)
    p.set_defaults(func=cmd_prepare)

    p = sub.add_parser("trace", help="enhance existing MetaboAnalystR outputs")
    common(p, config_required=False)
    p.add_argument("--raw-dir", required=True, help="folder with the enrichment + matched_compound_all CSVs")
    p.add_argument("--enrichment", help="enrichment CSV (if --raw-dir holds several)")
    p.add_argument("--matches", help="matched_compound_all CSV (if --raw-dir holds several)")
    p.add_argument("--library-dir", help="folder with *pathways.csv + *compounds.csv (default: --raw-dir)")
    p.add_argument("--out", help="output folder")
    p.add_argument("--no-plots", action="store_true")
    p.set_defaults(func=cmd_trace)

    p = sub.add_parser("check-r", help="check the R environment")
    p.add_argument("--config")
    p.set_defaults(func=cmd_check_r)
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    warnings.simplefilter("default")
    warnings.formatwarning = lambda msg, cat, *a, **k: f"warning: {msg}\n"
    try:
        return args.func(args)
    except (RPipelineError, FileNotFoundError, KeyError, ValueError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
