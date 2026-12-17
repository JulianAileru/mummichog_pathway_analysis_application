"""The Streamlit page, driven without a browser and with the R step stubbed."""

import io
import tempfile
import zipfile
from pathlib import Path

import pytest
import yaml

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

import mummichog_app  # noqa: E402
from mummichog_app import pipeline  # noqa: E402

APP = str(Path(__file__).resolve().parents[1] / "streamlit_app.py")


@pytest.fixture(autouse=True)
def _temp_folder(monkeypatch, tmp_path):
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))  # the app's run folders go with the test's


@pytest.fixture
def fake_psea(monkeypatch, mummichog_outputs):
    """Replace the Rscript call by writing the fixture outputs."""
    def run_psea(mummichog_input, raw_dir, *args, **kwargs):
        raw_dir.mkdir(parents=True, exist_ok=True)
        names = ("mummichog_pathway_enrichment_mummichog", "mummichog_matched_compound_all",
                 "library_pathways", "library_compounds")
        for name, df in zip(names, mummichog_outputs):
            df.to_csv(raw_dir / f"{name}.csv", index=False)
    monkeypatch.setattr(pipeline, "run_psea", run_psea)


def _button(at, label):
    return next(b for b in at.button if b.label == label)


def _upload(raw_table):
    at = AppTest.from_file(APP, default_timeout=60).run()
    at.file_uploader[0].upload("in put.csv", raw_table.to_csv(index=False).encode(), "text/csv").run()
    assert not at.exception
    return at


def test_page_loads_with_package_defaults():
    at = AppTest.from_file(APP, default_timeout=60).run()
    assert not at.exception and not at.button
    values = {n.label: n.value for n in at.sidebar.number_input}
    defaults = mummichog_app.MummichogParams()
    assert values["Mass tolerance (ppm)"] == defaults.ppm and values["Permutations"] == defaults.permutations


def test_run_shows_results_and_exports(raw_table, fake_psea):
    at = _upload(raw_table)
    _button(at, "Run analysis").click().run()
    assert not at.exception and not at.error
    assert any("share an m/z" in w.value for w in at.warning)          # package warnings reach the page
    run = at.session_state["run"]
    assert list(run["results"][0].summary.pathway) == ["Arginine biosynthesis"]

    with zipfile.ZipFile(io.BytesIO(run["zip"])) as z:
        names = set(z.namelist())
        config = yaml.safe_load(z.read("config.yaml"))
    assert {"in put.csv", "results/in_put/pathway_summary.tsv", "results/in_put/plots/enrichment.svg"} <= names
    assert config["inputs"] == [{"path": "in put.csv", "name": "in_put"}] and config["output_dir"] == "results"


def test_no_pathway_below_cutoff_is_not_an_error(raw_table, fake_psea):
    at = _upload(raw_table)
    next(n for n in at.number_input if n.label == "Pathway p-value cutoff").set_value(0.0001).run()
    _button(at, "Run analysis").click().run()
    assert not at.exception and not at.error
    assert any("No pathway" in i.value for i in at.info)


def test_unrecognised_required_column_blocks_run(raw_table):
    at = _upload(raw_table.rename(columns={"p": "significance"}))
    assert _button(at, "Run analysis").disabled
    next(s for s in at.selectbox if s.label.startswith("p-value")).set_value("significance").run()
    assert not _button(at, "Run analysis").disabled
