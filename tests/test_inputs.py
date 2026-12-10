import warnings

import pandas as pd
import pytest

from mummichog_app.inputs import PROTON, prepare_input, resolve_columns, standardize


def test_neutral_to_mh_positive(raw_table):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = standardize(raw_table)
    assert f.loc[f.feature_id == "f1", "mz"].item() == round(146.0215 + PROTON, 4)
    assert f.loc[f.feature_id == "f2", "mz"].item() == 147.0288          # measured m/z untouched


def test_neutral_to_mh_negative(raw_table):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = standardize(raw_table, ion_mode="negative")
    assert f.loc[f.feature_id == "f1", "mz"].item() == round(146.0215 - PROTON, 4)


def test_collision_is_flagged(raw_table):
    # f1 + H = 147.0288 at RT 1.09 == f2; f3 + H = 175.1077 at RT 0.76 == f5
    with pytest.warns(UserWarning, match="share an m/z"):
        f = standardize(raw_table)
    assert set(f.loc[f.dup_mz_rt, "feature_id"]) == {"f1", "f2", "f3", "f5"}


def test_mummichog_format_autodetected():
    df = pd.DataFrame({"m.z": [100.1, 200.2], "r.t": [1.0, 2.0], "p.value": [0.01, 0.5], "t.stat": [2.0, 0.1]})
    cols = resolve_columns(df)
    assert cols == {"mass": "m.z", "mass_type": None, "rt": "r.t", "p": "p.value", "t": "t.stat", "feature_id": None}
    f = standardize(df)
    assert list(f.feature_id) == ["F00001", "F00002"] and list(f.mz) == [100.1, 200.2]


def test_explicit_mapping_and_missing_column(raw_table):
    with pytest.raises(KeyError, match="not in input"):
        standardize(raw_table, columns={"p": "pval"})
    with pytest.raises(KeyError, match="could not find"):
        standardize(raw_table.drop(columns=["p"]))


def test_drops_missing_p_and_checks_ids(raw_table):
    raw_table.loc[3, "p"] = None
    with pytest.warns(UserWarning, match="dropping 1"):
        f = standardize(raw_table)
    assert "f4" not in set(f.feature_id)
    raw_table.loc[1, "feature_name"] = "f1"
    with pytest.raises(ValueError, match="not unique"):
        standardize(raw_table)


def test_prepare_writes_files(raw_table, tmp_path):
    src = tmp_path / "in.csv"
    raw_table.to_csv(src, index=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prep = prepare_input(src, tmp_path / "out", carry_columns=["beta"])
    assert prep.peak_format == "rmp"
    txt = pd.read_csv(prep.mummichog_input, sep="\t")
    assert list(txt.columns) == ["m.z", "r.t", "p.value", "t.stat"] and len(txt) == 5
    assert "beta" in pd.read_csv(prep.features_path, sep="\t").columns


def test_no_rt_gives_mp_format(tmp_path):
    df = pd.DataFrame({"mz": [100.1, 200.2], "p": [0.01, 0.5]})
    src = tmp_path / "in.tsv"
    df.to_csv(src, sep="\t", index=False)
    prep = prepare_input(src, tmp_path / "out")
    assert prep.peak_format == "mp"
    assert list(pd.read_csv(prep.mummichog_input, sep="\t").columns) == ["m.z", "p.value"]
