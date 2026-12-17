import warnings

import pytest

from mummichog_app.inputs import standardize
from mummichog_app.plots import plot_all_pathways
from mummichog_app.trace import TraceError, summarize, trace_pathways


@pytest.fixture
def features(raw_table):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return standardize(raw_table, carry_columns=["beta"])


def _enr(e):
    return e.rename(columns={"Unnamed: 0": "pathway"})


def test_trace_maps_pathway_to_features(features, mummichog_outputs):
    enr, matches, lib_pw, lib_cpd = mummichog_outputs
    t = trace_pathways(_enr(enr), matches, features, lib_pw, lib_cpd)
    assert set(t.pathway) == {"Arginine biosynthesis"}
    assert set(t.kegg_id) == {"C00025", "C00437"}                  # isomer C99999 excluded (not a member)
    assert set(t.feature_id) == {"f1", "f2", "f3", "f5"}           # m/z+RT collisions keep both features
    assert not t.loc[t.feature_id == "f2", "feature_sig"].any()      # p = 0.2: listed, flagged not significant
    assert "beta" in t.columns and t.p_fisher.eq(0.01).all()


def test_trace_checks_hits_sig(features, mummichog_outputs):
    enr, matches, lib_pw, lib_cpd = mummichog_outputs
    tampered = lib_pw[lib_pw.kegg != "C00437"]                     # library missing a member
    with pytest.raises(TraceError, match="Hits.sig"):
        trace_pathways(_enr(enr), matches, features, tampered, lib_cpd)
    with pytest.warns(UserWarning, match="Hits.sig"):
        trace_pathways(_enr(enr), matches, features, tampered, lib_cpd, strict=False)


def test_trace_requires_matching_features(features, mummichog_outputs):
    enr, matches, lib_pw, lib_cpd = mummichog_outputs
    with pytest.raises(TraceError, match="no input feature"):
        trace_pathways(_enr(enr), matches, features[features.feature_id != "f2"].query("feature_id != 'f1'"),
                       lib_pw, lib_cpd)


def test_summary(features, mummichog_outputs):
    enr, matches, lib_pw, lib_cpd = mummichog_outputs
    t = trace_pathways(_enr(enr), matches, features, lib_pw, lib_cpd)
    s = summarize(t, _enr(enr), cutoff=0.1)
    assert list(s.pathway) == ["Arginine biosynthesis"]
    row = s.iloc[0]
    assert row["hits sig/total"] == "2/3" and row.n_compounds == 2 and row.n_sig_features == 3
    assert row["compounds (putative, mass-matched)"].startswith("N-Acetylornithine (C00437) [min p 3.0e-03]")


def test_summary_without_significant_pathways(features, mummichog_outputs, tmp_path):
    enr, matches, lib_pw, lib_cpd = mummichog_outputs
    t = trace_pathways(_enr(enr), matches, features, lib_pw, lib_cpd)
    full, empty = summarize(t, _enr(enr), cutoff=0.1), summarize(t, _enr(enr), cutoff=1e-9)
    assert empty.empty and list(empty.columns) == list(full.columns)
    assert plot_all_pathways(empty, t, features, tmp_path) == []
