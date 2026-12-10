"""Mummichog pathway analysis (MetaboAnalystR) with pathway -> feature tracing."""

from .config import Config, InputSpec, MummichogParams, RParams, TraceParams, config_from_dict, load_config
from .inputs import PROTON, prepare_input, read_table, standardize, write_mummichog_input
from .pipeline import RunResult, enhance, run_one, run_pipeline
from .plots import plot_all_pathways, plot_enrichment, plot_pathway_features
from .r_runner import RPipelineError, check_r, run_psea
from .trace import TraceError, read_enrichment, read_library, read_matches, summarize, trace_pathways

__version__ = "0.1.0"
__all__ = [
    "Config", "InputSpec", "MummichogParams", "RParams", "TraceParams", "config_from_dict", "load_config",
    "PROTON", "prepare_input", "read_table", "standardize", "write_mummichog_input",
    "RunResult", "enhance", "run_one", "run_pipeline",
    "plot_all_pathways", "plot_enrichment", "plot_pathway_features",
    "RPipelineError", "check_r", "run_psea",
    "TraceError", "read_enrichment", "read_library", "read_matches", "summarize", "trace_pathways",
]
