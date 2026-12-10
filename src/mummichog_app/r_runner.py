"""Run MetaboAnalystR's mummichog PSEA through ``Rscript`` inside the project's renv."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from .config import MummichogParams, RParams

R_SCRIPT = Path(str(files("mummichog_app") / "r" / "run_psea.R"))
DEFAULT_R_PROJECT = Path(__file__).resolve().parents[2] / "r-env"  # <repo>/r-env for an editable install

RAW_FILES = {
    "enrichment": "mummichog_pathway_enrichment_mummichog.csv",
    "matches": "mummichog_matched_compound_all.csv",
    "library_pathways": "library_pathways.csv",
    "library_compounds": "library_compounds.csv",
}


class RPipelineError(RuntimeError):
    """MetaboAnalystR (or Rscript) failed; the message carries the end of its output."""


def find_rscript(r: RParams | None = None) -> str:
    r = r or RParams()
    for cand in (r.rscript, os.environ.get("MUMMICHOG_RSCRIPT"), shutil.which("Rscript"),
                 "/usr/local/bin/Rscript", "/opt/homebrew/bin/Rscript"):
        if cand and Path(cand).exists():
            return str(cand)
    raise RPipelineError("Rscript not found; install R or set `r.rscript` in the config")


def find_r_project(r: RParams | None = None) -> Path:
    r = r or RParams()
    env = os.environ.get("MUMMICHOG_R_PROJECT")
    for cand in (r.project, Path(env) if env else None, DEFAULT_R_PROJECT):
        if cand is not None and (Path(cand) / "renv.lock").exists():
            return Path(cand).resolve()
    raise RPipelineError("no renv project found; set `r.project` in the config or $MUMMICHOG_R_PROJECT "
                         "to a folder with renv.lock (see r-env/setup.R)")


def _env() -> dict[str, str]:
    env = dict(os.environ)
    env.setdefault("RENV_CONFIG_SYNCHRONIZED_CHECK", "FALSE")
    return env


def _tail(text: str, n: int = 40) -> str:
    return "\n".join(text.strip().splitlines()[-n:])


def run_psea(mummichog_input: str | Path, raw_dir: str | Path, params: MummichogParams | None = None,
             peak_format: str = "rmp", r: RParams | None = None) -> dict[str, Path]:
    """Run PSEA on a prepared mummichog input; return paths of the raw outputs in ``raw_dir``."""
    params = params or MummichogParams()
    params.validate()
    raw_dir = Path(raw_dir).resolve()
    raw_dir.mkdir(parents=True, exist_ok=True)
    payload = {**asdict(params), "input": str(Path(mummichog_input).resolve()),
               "raw_dir": str(raw_dir), "peak_format": peak_format}
    params_path = raw_dir / "params.json"
    params_path.write_text(json.dumps(payload, indent=2))

    cmd = [find_rscript(r), str(R_SCRIPT), str(params_path)]
    try:
        proc = subprocess.run(cmd, cwd=find_r_project(r), capture_output=True, text=True, env=_env(),
                              timeout=(r.timeout if r else None))
    except subprocess.TimeoutExpired as e:
        raise RPipelineError(f"Rscript timed out after {e.timeout} s") from e
    (raw_dir / "r_log.txt").write_text(proc.stdout + "\n--- stderr ---\n" + proc.stderr)
    if proc.returncode != 0:
        raise RPipelineError(f"MetaboAnalystR failed (exit {proc.returncode}); log in {raw_dir / 'r_log.txt'}\n"
                             f"{_tail(proc.stderr) or _tail(proc.stdout)}")

    out = {k: raw_dir / v for k, v in RAW_FILES.items()}
    missing = [str(p) for p in out.values() if not p.exists()]
    if missing:
        raise RPipelineError(f"expected outputs missing: {missing}")
    plots = sorted(raw_dir.glob("peaks_to_paths_*.png"))
    if plots:
        out["peaks_to_paths"] = plots[0]
    return out


def check_r(r: RParams | None = None) -> str:
    """Return a one-line version report; raise RPipelineError if MetaboAnalystR does not load."""
    expr = ('suppressPackageStartupMessages({library(MetaboAnalystR); library(qs2)}); '
            'cat(sprintf("R %s | MetaboAnalystR %s | qs2 %s | renv %s", getRversion(), '
            'packageVersion("MetaboAnalystR"), packageVersion("qs2"), Sys.getenv("RENV_PROJECT")))')
    project = find_r_project(r)
    proc = subprocess.run([find_rscript(r), "-e", expr], cwd=project, capture_output=True, text=True,
                          env=_env())
    if proc.returncode != 0:
        raise RPipelineError(f"MetaboAnalystR does not load in {project}:\n{_tail(proc.stderr)}")
    return proc.stdout.strip().splitlines()[-1]
