"""Run configuration: dataclasses plus a YAML loader that rejects unknown keys."""

from __future__ import annotations

from dataclasses import dataclass, field, fields
from pathlib import Path
from typing import Any

import yaml

ION_MODES = ("positive", "negative")


@dataclass
class InputSpec:
    """One peak-list table. ``sheet`` selects an Excel sheet; ``name`` names the output subfolder."""

    path: Path
    sheet: str | None = None
    name: str | None = None

    @property
    def run_name(self) -> str:
        if self.name:
            return self.name
        return f"{self.path.stem}_{self.sheet}" if self.sheet else self.path.stem

    @classmethod
    def parse(cls, text: str) -> "InputSpec":
        """Parse ``path`` or ``path::sheet`` (command-line form)."""
        path, _, sheet = text.partition("::")
        return cls(Path(path), sheet or None)


@dataclass
class MummichogParams:
    """Settings passed to MetaboAnalystR. Defaults are those of the ST002118 runs."""

    ion_mode: str = "positive"
    ppm: float = 3.0
    pvalue: float = 0.05             # feature significance cutoff used by mummichog
    library: str = "hsa_kegg"
    version: str = "v2"
    force_primary_ion: bool = True   # only count empirical compounds that contain the primary ion
    rt_frac: float = 0.02            # RT window (fraction) for grouping adducts into empirical compounds
    min_lib_size: int = 3
    permutations: int = 100
    dpi: int = 150
    plot: bool = True                # MetaboAnalystR's own peaks-to-paths PNG

    def validate(self) -> None:
        if self.ion_mode not in ION_MODES:
            raise ValueError(f"mummichog.ion_mode must be one of {ION_MODES}, got {self.ion_mode!r}")
        if self.version not in ("v1", "v2"):
            raise ValueError(f"mummichog.version must be 'v1' or 'v2', got {self.version!r}")
        if not 0 < self.pvalue < 1:
            raise ValueError("mummichog.pvalue must be between 0 and 1")
        if self.ppm <= 0:
            raise ValueError("mummichog.ppm must be positive")


@dataclass
class TraceParams:
    pathway_p_cutoff: float = 0.1          # pathways reported in the summary and plotted
    pathway_p_column: str = "P(Fisher)"    # or "P(Gamma)", "P(EASE)", "AdjP.Fisher", ...
    strict: bool = True                    # raise (not warn) if the trace does not reproduce Hits.sig


@dataclass
class RParams:
    project: Path | None = None   # renv project folder; default: <repo>/r-env or $MUMMICHOG_R_PROJECT
    rscript: str | None = None    # Rscript executable; default: on PATH, then /usr/local/bin/Rscript
    timeout: int | None = None    # seconds per run


@dataclass
class Config:
    inputs: list[InputSpec] = field(default_factory=list)
    output_dir: Path = Path("mummichog_results")
    # role -> source column; roles: mass, mass_type, rt, p, t, feature_id. Missing roles are auto-detected.
    columns: dict[str, str] = field(default_factory=dict)
    neutral_label: str = "neutral"         # mass_type value marking neutral masses
    carry_columns: list[str] = field(default_factory=list)  # extra input columns kept in the outputs
    mummichog: MummichogParams = field(default_factory=MummichogParams)
    trace: TraceParams = field(default_factory=TraceParams)
    r: RParams = field(default_factory=RParams)
    plots: bool = True

    def validate(self) -> None:
        self.mummichog.validate()
        unknown = set(self.columns) - {"mass", "mass_type", "rt", "p", "t", "feature_id"}
        if unknown:
            raise ValueError(f"unknown column roles: {sorted(unknown)}")


def _build(cls, data: dict[str, Any] | None, where: str):
    data = dict(data or {})
    names = {f.name for f in fields(cls)}
    unknown = set(data) - names
    if unknown:
        raise ValueError(f"unknown key(s) in {where}: {sorted(unknown)} (allowed: {sorted(names)})")
    return cls(**data)


def config_from_dict(data: dict[str, Any], base_dir: Path | None = None) -> Config:
    """Build a Config from a plain dict; relative paths are resolved against ``base_dir``."""
    base = Path(base_dir or ".")
    data = dict(data or {})
    known = {f.name for f in fields(Config)}
    unknown = set(data) - known
    if unknown:
        raise ValueError(f"unknown top-level key(s): {sorted(unknown)} (allowed: {sorted(known)})")

    def resolve(p) -> Path:
        p = Path(p).expanduser()
        return p if p.is_absolute() else (base / p)

    inputs = []
    for item in data.pop("inputs", []) or []:
        spec = InputSpec.parse(item) if isinstance(item, str) else _build(InputSpec, item, "inputs[]")
        spec.path = resolve(spec.path)
        inputs.append(spec)

    cfg = Config(
        inputs=inputs,
        output_dir=resolve(data.pop("output_dir", "mummichog_results")),
        mummichog=_build(MummichogParams, data.pop("mummichog", None), "mummichog"),
        trace=_build(TraceParams, data.pop("trace", None), "trace"),
        r=_build(RParams, data.pop("r", None), "r"),
        **data,
    )
    if cfg.r.project is not None:
        cfg.r.project = resolve(cfg.r.project)
    cfg.validate()
    return cfg


def load_config(path: str | Path) -> Config:
    path = Path(path)
    with open(path) as fh:
        data = yaml.safe_load(fh) or {}
    return config_from_dict(data, base_dir=path.parent)
