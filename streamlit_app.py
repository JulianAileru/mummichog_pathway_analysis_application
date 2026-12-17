"""Web app for mummichog-app: upload a table, set parameters, run, view and download figures and tables.

    streamlit run streamlit_app.py
"""

from __future__ import annotations

import io
import shutil
import tempfile
import warnings
import zipfile
from pathlib import Path

import pandas as pd
import streamlit as st
import yaml

from mummichog_app import MummichogParams, TraceParams, config_from_dict, read_table, run_pipeline
from mummichog_app.config import ION_MODES
from mummichog_app.inputs import COLUMN_ALIASES, REQUIRED_ROLES
from mummichog_app.trace import safe_name

EXCEL = (".xlsx", ".xlsm")
P_COLUMNS = ["P(Fisher)", "P(Gamma)", "AdjP.Fisher", "AdjP.Gamma"]
ROLE_LABELS = {"mass": "Mass or m/z", "mass_type": "Mass type", "rt": "Retention time", "p": "p-value",
               "t": "t statistic", "feature_id": "Feature ID"}


# --- input -----------------------------------------------------------------------------------------------

@st.cache_data(show_spinner="Reading file…", max_entries=4)
def load_tables(name: str, data: bytes) -> dict[str | None, pd.DataFrame]:
    """All tables of an uploaded file: {sheet name: table}, or {None: table} for a text file."""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / name
        path.write_bytes(data)
        if path.suffix.lower() not in EXCEL:
            return {None: read_table(path)}
        with pd.ExcelFile(path) as book:
            sheets = book.sheet_names
        return {s: read_table(path, s) for s in sheets}


def detect_columns(df: pd.DataFrame) -> dict[str, str]:
    """Roles whose column is recognised by name (same rule as the package, but tolerates missing ones)."""
    lower = {str(c).lower(): c for c in df.columns}
    found = {role: next((lower[a] for a in aliases if a in lower), None) for role, aliases in COLUMN_ALIASES.items()}
    return {role: col for role, col in found.items() if col is not None}


def column_mapping(df: pd.DataFrame, key: str) -> dict[str, str]:
    detected = detect_columns(df)
    options = list(df.columns)
    mapping = {}
    for box, (role, label) in zip(st.columns(3) * 2, ROLE_LABELS.items()):
        col = detected.get(role)
        required = role in REQUIRED_ROLES
        choice = box.selectbox(label + (" (required)" if required else ""), options,
                               index=options.index(col) if col is not None else None,
                               placeholder="Choose a column" if required else "not detected", key=f"{role}-{key}")
        if choice is not None:
            mapping[role] = choice
    return mapping


# --- parameters ------------------------------------------------------------------------------------------

def sidebar_parameters() -> tuple[dict, dict]:
    m, t = MummichogParams(), TraceParams()
    with st.sidebar:
        st.header("Parameters")
        mummichog = {
            "ion_mode": st.selectbox("Ion mode", ION_MODES, index=ION_MODES.index(m.ion_mode)),
            "ppm": st.number_input("Mass tolerance (ppm)", min_value=0.1, value=m.ppm, step=0.5, format="%g"),
            "pvalue": st.number_input("Feature p-value cutoff", min_value=0.0, max_value=1.0, value=m.pvalue,
                                      step=0.01, format="%g", help="Features below this count as significant."),
            "library": st.text_input("Pathway library", m.library,
                                     help="MetaboAnalyst library name; MetaboAnalystR downloads it.").strip(),
        }
        trace = {
            "pathway_p_column": st.selectbox("Pathway p-value", P_COLUMNS,
                                             index=P_COLUMNS.index(t.pathway_p_column)),
            "pathway_p_cutoff": st.number_input("Pathway p-value cutoff", min_value=0.0, max_value=1.0,
                                                value=t.pathway_p_cutoff, step=0.01, format="%g",
                                                help="Pathways below this are summarized and plotted."),
        }
        with st.expander("Advanced"):
            mummichog |= {
                "version": "v2",  # not offered as a choice: the pathway trace needs v2's empirical compounds
                "force_primary_ion": st.checkbox("Require the primary ion", m.force_primary_ion),
                "rt_frac": st.number_input("Retention time window (fraction)", min_value=0.0, max_value=1.0,
                                           value=m.rt_frac, step=0.01, format="%g"),
                "min_lib_size": st.number_input("Minimum pathway size", min_value=1, value=m.min_lib_size),
                "permutations": st.number_input("Permutations", min_value=1, value=m.permutations, step=100),
            }
            trace["strict"] = st.checkbox("Stop if the trace does not match mummichog's hits", t.strict)
    return mummichog, trace


# --- run -------------------------------------------------------------------------------------------------

def run_names(stem: str, sheets: list[str | None]) -> list[str]:
    names: list[str] = []
    for i, sheet in enumerate(sheets, start=1):
        name = safe_name(f"{stem}_{sheet}" if sheet else stem)
        names.append(f"{name}_{i}" if name in names else name)
    return names


def zip_folder(root: Path) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(root.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(root))
    return buf.getvalue()


def run_analysis(filename: str, data: bytes, sheets: list[str | None], settings: dict) -> None:
    """Run the pipeline in a new temporary folder and keep the outcome in the session."""
    old = st.session_state.pop("run", None)
    if old:
        shutil.rmtree(old["root"], ignore_errors=True)
    root = Path(tempfile.mkdtemp(prefix="mummichog_app_"))
    (root / filename).write_bytes(data)

    inputs = [{"path": filename, "name": name} | ({"sheet": sheet} if sheet else {})
              for name, sheet in zip(run_names(Path(filename).stem, sheets), sheets)]
    config = {"inputs": inputs, "output_dir": "results", **settings}
    try:
        cfg = config_from_dict(config, base_dir=root)
    except ValueError as e:
        shutil.rmtree(root, ignore_errors=True)
        st.error(f"Invalid settings: {e}")
        return
    (root / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False, allow_unicode=True), encoding="utf-8")

    notes: dict[str, list[str]] = {}
    with st.status(f"Running mummichog on {len(inputs)} table(s)…", expanded=True) as status, \
            warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")

        def log(message: str) -> None:
            # run_pipeline logs "done <run>: …" or "FAILED <run>: …" after each input
            new = [str(w.message) for w in caught if issubclass(w.category, UserWarning)]
            caught.clear()
            if new:
                notes[message.split()[1].rstrip(":")] = new
            st.text(message)

        results = run_pipeline(cfg, log=log)
        failed = sum(not r.ok for r in results)
        status.update(label=f"{len(results) - failed} of {len(results)} table(s) done",
                      state="error" if failed else "complete", expanded=False)

    m, t = cfg.mummichog, cfg.trace
    st.session_state["run"] = {
        "root": root, "results": results, "notes": notes, "zip": zip_folder(root),
        "zip_name": f"{safe_name(Path(filename).stem)}_mummichog.zip",
        "settings": f"{filename} · {m.ion_mode} mode · {m.ppm:g} ppm · feature p < {m.pvalue:g} · {m.library} "
                    f"{m.version} · {t.pathway_p_column} < {t.pathway_p_cutoff:g}",
    }


# --- results ---------------------------------------------------------------------------------------------

def download(label: str, path: Path, run: str) -> None:
    if path.exists():
        st.download_button(label, path.read_bytes(), file_name=f"{run}_{path.name}", key=f"dl-{run}-{path.name}",
                           on_click="ignore")


def show_figure(png: Path, run: str, width: int | str = "content") -> None:
    st.image(str(png), width=width)
    with st.container(horizontal=True):
        download("PNG", png, run)
        download("SVG", png.with_suffix(".svg"), run)


def show_result(res, notes: list[str]) -> None:
    for note in notes:
        st.warning(note)
    if not res.ok:
        st.error(res.error)
        r_log = res.out_dir / "raw" / "r_log.txt"
        if r_log.exists():
            with st.expander("R log"):
                st.code(r_log.read_text(), language=None)
        return

    if res.summary.empty:
        st.info("No pathway is below the pathway p-value cutoff. All tested pathways are in the enrichment table.")

    figures, tables = st.tabs(["Figures", "Tables"])
    with figures:
        st.subheader("Pathway enrichment")
        peaks = sorted((res.out_dir / "raw").glob("peaks_to_paths_*.png"))
        if peaks:
            show_figure(peaks[0], res.name, width=700)
            st.caption("MetaboAnalystR peaks-to-paths plot. It always uses the Fisher p-value and labels the top 5 "
                       "pathways, whether or not they pass the cutoff.")
        else:  # MetaboAnalystR could not draw its plot; show the package's equivalent
            show_figure(res.out_dir / "plots" / "enrichment.png", res.name, width=700)
        pathway_plots = {}
        for i, pathway in enumerate(res.summary["pathway"], start=1):
            for png in (res.out_dir / "plots" / "pathways").glob(f"{i:02d}_*.png"):
                pathway_plots[pathway] = png
        if pathway_plots:
            st.subheader("Features behind a pathway")
            choice = st.selectbox("Pathway", list(pathway_plots), key=f"pathway-{res.name}")
            show_figure(pathway_plots[choice], res.name)
    with tables:
        st.caption("Compound identities are putative (matched by mass and adduct only).")
        st.subheader("Pathway summary")
        st.dataframe(res.summary, hide_index=True)
        download("Summary (TSV)", res.out_dir / "pathway_summary.tsv", res.name)
        st.subheader("Pathway features")
        st.dataframe(res.pathway_features, hide_index=True)
        download("Features (TSV)", res.out_dir / "pathway_features.tsv", res.name)
        st.subheader("All tested pathways")
        st.dataframe(res.enrichment, hide_index=True)
        download("Enrichment (CSV)", res.out_dir / "raw" / "mummichog_pathway_enrichment_mummichog.csv", res.name)


def show_run(run: dict) -> None:
    st.header("Results")
    st.caption(run["settings"])
    st.download_button("Download all (.zip)", run["zip"], file_name=run["zip_name"], mime="application/zip",
                       type="primary", on_click="ignore")
    for tab, res in zip(st.tabs([r.name for r in run["results"]]), run["results"]):
        with tab:
            show_result(res, run["notes"].get(res.name, []))


# --- page ------------------------------------------------------------------------------------------------

def input_section(mummichog: dict, trace: dict) -> None:
    upload = st.file_uploader("Feature table, one row per feature", type=["csv", "tsv", "txt", "xlsx", "xlsm"])
    if upload is None:
        st.info("Upload a table with at least a mass (or m/z) column and a p-value column.")
        return
    filename, data = Path(upload.name).name, upload.getvalue()
    try:
        tables = load_tables(filename, data)
    except Exception as e:  # noqa: BLE001 - any parser error means an unreadable upload
        st.error(f"Could not read {filename}: {e}")
        return

    sheets = list(tables)
    if sheets != [None]:
        usable = [s for s in sheets if set(REQUIRED_ROLES) <= set(detect_columns(tables[s]))]
        sheets = st.multiselect("Sheets to analyse", sheets, default=(usable or sheets)[:1],
                                key=f"sheets-{upload.file_id}")
        if not sheets:
            st.info("Choose at least one sheet.")
            return

    df = tables[sheets[0]]
    key = f"{upload.file_id}-{sheets[0]}"
    st.subheader("Columns")
    if len(sheets) > 1:
        st.caption(f"Shown for {sheets[0]}; the same mapping is used for every selected sheet.")
    st.dataframe(df.head(5), hide_index=True)
    columns = column_mapping(df, key)
    left, right = st.columns(2)
    neutral = left.text_input("Mass type value that marks neutral masses", "neutral")
    carry = right.multiselect("Extra columns to keep in the feature table",
                              [c for c in df.columns if c not in columns.values()], key=f"carry-{key}")

    missing = [ROLE_LABELS[r] for r in REQUIRED_ROLES if r not in columns]
    if missing:
        st.warning(f"Choose a column for: {', '.join(missing)}")
    if st.button("Run analysis", type="primary", disabled=bool(missing)):
        run_analysis(filename, data, sheets, {"columns": columns, "neutral_label": neutral,
                                              "carry_columns": carry, "mummichog": mummichog, "trace": trace})


st.set_page_config(page_title="Mummichog pathway analysis", layout="wide")
st.title("Mummichog pathway analysis")
input_section(*sidebar_parameters())
if "run" in st.session_state:
    show_run(st.session_state["run"])
