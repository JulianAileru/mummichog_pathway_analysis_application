import warnings

import pandas as pd
import pytest
import yaml

from mummichog_app import cli
from mummichog_app.config import config_from_dict, load_config
from mummichog_app.inputs import standardize
from mummichog_app.plots import plot_all_pathways, plot_enrichment, significant_hits
from mummichog_app.trace import summarize, trace_pathways


def test_config_defaults_and_paths(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text(yaml.safe_dump({"inputs": ["data/a.xlsx::Cd", {"path": "b.txt", "name": "B"}],
                                 "mummichog": {"ion_mode": "negative"}}))
    cfg = load_config(p)
    assert cfg.inputs[0].path == tmp_path / "data/a.xlsx" and cfg.inputs[0].sheet == "Cd"
    assert cfg.inputs[0].run_name == "a_Cd" and cfg.inputs[1].run_name == "B"
    assert cfg.mummichog.ion_mode == "negative" and cfg.mummichog.ppm == 3.0


def test_config_rejects_typos():
    with pytest.raises(ValueError, match="unknown key"):
        config_from_dict({"mummichog": {"ppn": 5}})
    with pytest.raises(ValueError, match="ion_mode"):
        config_from_dict({"mummichog": {"ion_mode": "pos"}})


def test_plots_smoke(raw_table, mummichog_outputs, tmp_path):
    enr, matches, lib_pw, lib_cpd = mummichog_outputs
    enr = enr.rename(columns={"Unnamed: 0": "pathway"})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = standardize(raw_table)
    t = trace_pathways(enr, matches, f, lib_pw, lib_cpd)
    out = plot_enrichment(enr, tmp_path / "enrichment") + plot_all_pathways(summarize(t, enr), t, f, tmp_path / "pw")
    assert len(out) == 4 and all(p.stat().st_size > 0 for p in out)


def test_significant_hits_counts_empirical_compounds():
    v2 = pd.DataFrame({"cpd.hits": ["EC0007;EC000218", None], "Hits.sig": [9, 0]})   # 2 ECs matching 9 isomers
    assert significant_hits(v2).tolist() == [2, 0]
    v1 = pd.DataFrame({"cpd.hits": ["C00078;C05635;C05638"], "Hits.sig": [2]})       # v1 lists compounds
    assert significant_hits(v1).tolist() == [2]


def test_cli_trace(raw_table, mummichog_outputs, tmp_path):
    enr, matches, lib_pw, lib_cpd = mummichog_outputs
    raw = tmp_path / "raw"
    raw.mkdir()
    enr.to_csv(raw / "mummichog_pathway_enrichment_mummichog.csv", index=False)
    matches.to_csv(raw / "mummichog_matched_compound_all.csv", index=False)
    lib_pw.to_csv(raw / "library_pathways.csv", index=False)
    lib_cpd.to_csv(raw / "library_compounds.csv", index=False)
    raw_table.to_csv(tmp_path / "in.csv", index=False)
    rc = cli.main(["trace", "--input", str(tmp_path / "in.csv"), "--raw-dir", str(raw), "--out", str(tmp_path / "o")])
    assert rc == 0 and (tmp_path / "o" / "pathway_features.tsv").exists()
    assert (tmp_path / "o" / "plots" / "enrichment.png").exists()
