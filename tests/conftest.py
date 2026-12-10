import pandas as pd
import pytest


@pytest.fixture
def raw_table():
    """MWAS-style input: two neutral masses, three measured m/z values."""
    return pd.DataFrame({
        "feature_name": ["f1", "f2", "f3", "f4", "f5"],
        "mass": [146.0215, 147.0288, 174.1004, 300.0000, 175.1077],
        "mass_type": ["neutral", "m/z", "neutral", "m/z", "m/z"],
        "rt_min": [1.09, 1.09, 0.76, 5.00, 0.76],
        "p": [0.01, 0.20, 0.003, 0.5, 0.04],
        "t": [2.5, 1.0, -3.0, 0.2, 2.1],
        "beta": [0.1, 0.2, 0.3, 0.4, 0.5],
    })


@pytest.fixture
def mummichog_outputs():
    """Minimal MetaboAnalystR outputs + library consistent with the features of `raw_table`.

    f1 (146.0215 + H) and f2 (147.0288 measured) both map to glutamate in EC1;
    f3 (174.1004 + H) and f5 map to N-acetylornithine in EC2, which also holds an isomer (C99999)
    that is NOT a member of the pathway.
    """
    enrichment = pd.DataFrame({
        "Unnamed: 0": ["Arginine biosynthesis", "Other pathway"],
        "Pathway total": [14, 10], "Hits.total": [3, 1], "Hits.sig": [2, 0], "Expected": [0.5, 0.4],
        "P(Fisher)": [0.01, 0.9], "P(Gamma)": [0.002, 0.8], "Pathway Number": ["P1", "P2"],
        "cpd.hits": ["EC1;EC2", None],
    })
    matches = pd.DataFrame({
        "Query.Mass": [147.0288, 147.0288, 175.1077, 175.1077, 175.1077],
        "Matched.Compound": ["C00025", "C00025", "C00437", "C99999", "C00437"],
        "Matched.Form": ["M+H[1+]", "M+H[1+]", "M+H[1+]", "M+H[1+]", "M+H[1+]"],
        "Retention.Time": [1.09, 1.09, 0.76, 0.76, 0.76],
        "Mass.Diff": [0.0001] * 5,
        "Empirical.Compound": ["EC1", "EC1", "EC2", "EC2", "EC2"],
    }).drop_duplicates()
    lib_pw = pd.DataFrame({"pathway": ["Arginine biosynthesis"] * 2 + ["Other pathway"],
                           "kegg": ["C00025", "C00437", "C99999"]})
    lib_cpd = pd.DataFrame({"kegg": ["C00025", "C00437", "C99999"],
                            "name": ["L-Glutamate", "N-Acetylornithine", "Isomer X"],
                            "mw": [147.05, 174.1, 174.1], "hmdb": ["HMDB0000148", "HMDB0003357", None]})
    return enrichment, matches, lib_pw, lib_cpd
