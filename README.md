# Mummichog Pathway Analysis Application

Python application around MetaboAnalystR's **mummichog PSEA**. For each feature table it:

1. **reads and prepares the input**: maps columns, converts neutral masses to [M+H]+ (or [M−H]− in negative
   mode), and writes the mummichog peak list;
2. **runs mummichog PSEA** in R (MetaboAnalystR 4.3.0, pinned in `r-env/`), called through `Rscript`;
3. **enhances the output**: traces every significant pathway back to the compounds *and the input features*
   behind it, checks the trace against mummichog's own hit counts, and plots the results.

## Install

```bash
# R side (R 4.6.x): MetaboAnalystR @ xia-lab c32fb9c + qs2, via renv
cd r-env && Rscript setup.R && cd ..

# Python side
uv venv && uv pip install -e ".[test]"     # or: python -m venv .venv && pip install -e ".[test]"
mummichog-app check-r                      # R 4.6.1 | MetaboAnalystR 4.3.0 | qs2 0.2.2 | renv .../r-env
```

If a Bioconductor package fails to compile during `setup.R` (e.g. edgeR needs gfortran), see the
`renv::hydrate` note at the top of `r-env/setup.R`.

## Use

```bash
mummichog-app run examples/config.yaml                          # all inputs in the config
mummichog-app run config.yaml --input results.xlsx::Cd          # override inputs (Excel sheet after ::)
mummichog-app run config.yaml --only 'T3_'                      # subset by run name (regex)
mummichog-app prepare config.yaml                               # write mummichog inputs only (no R)
mummichog-app trace --config config.yaml --input results.xlsx::Cd --raw-dir <old run folder> \
    --library-dir <folder with *pathways.csv, *compounds.csv> --out traced/   # enhance an earlier run
```

```python
from mummichog_app import load_config, run_pipeline
results = run_pipeline(load_config("config.yaml"))
results[0].summary            # one row per significant pathway
results[0].pathway_features   # one row per (pathway, compound, feature)
```

Every option is in [`examples/config.yaml`](examples/config.yaml). Defaults match the ST002118 runs: positive
mode, 3 ppm, p < 0.05, `hsa_kegg`, mummichog v2.

### Web app

```bash
uv pip install -e ".[app]"
streamlit run streamlit_app.py      # opens http://localhost:8501
```

Upload a table, choose the Excel sheets, check the column mapping, set the parameters in the sidebar and press
**Run analysis**. Figures and tables can be downloaded one by one or together as a zip. The zip also holds the
input file and the `config.yaml` used, so the run can be repeated with `mummichog-app run config.yaml`. Results
are kept in a temporary folder, so download what you want to keep. The app listens on this computer only
(`.streamlit/config.toml`).

### Input

Any `.csv`, `.tsv`, `.txt` or `.xlsx` table with one row per feature. Columns are auto-detected, or you can map
them under `columns:`:

| role | auto-detected names | required |
|---|---|---|
| `mass` | mass, m.z, mz | yes |
| `p` | p, p.value, pvalue | yes |
| `mass_type` | mass_type: rows equal to `neutral_label` (default `neutral`) are neutral masses | no: all rows are m/z |
| `rt` | rt_min, r.t, rt | no: peak format `mp` instead of `rmp` |
| `t` | t, t.stat, t.score | no |
| `feature_id` | feature_name, feature_id, id | no: generated |

Neutral masses become `mass + 1.007276` in positive mode and `mass − 1.007276` in negative mode.

A converted neutral mass can coincide with another feature's measured m/z at the same RT. Mummichog cannot
tell those features apart, so both are kept, flagged in `dup_mz_rt`, and reported in a warning.

## How compounds are attached to pathways

MetaboAnalystR never lists features per pathway. The app rebuilds the link from three things it does output:

1. **`mummichog_matched_compound_all.csv`**: every input m/z matched within the ppm window to a library compound
   and adduct form. In v2, co-eluting adducts that support the same compound are grouped into an **empirical
   compound** (EC):
   ```
   Query.Mass  Matched.Compound  Matched.Form   Retention.Time  Empirical.Compound
   111.0053    C00022            M+Na[1+]       0.83            EC0003
   157.0108    C00022            M+HCOONa[1+]   0.80            EC0003
   ```
2. **The pathway library** (`<library>.qs`): each pathway is a set of KEGG compound IDs. `run_psea.R` exports
   the copy MetaboAnalystR actually used to `raw/library_pathways.csv` and `raw/library_compounds.csv`.
3. **`mummichog_pathway_enrichment_mummichog.csv`**: the pathway test and `Expected` count ECs, and
   `cpd.hits` lists the significant ones (`EC0004;EC0005;...`). `Hits.sig` counts the KEGG compounds those ECs
   match in the pathway, so it can be larger (isomers) or smaller (several ECs for one compound).

The trace then walks back:

```
pathway ─cpd.hits─► EC IDs ─matched_compound_all, KEGG ID ∈ pathway members─► (compound, adduct, m/z, RT)
        ─join on (m/z rounded to 4 dp, RT)─► input feature (feature_id, p, t, carried columns)
```

- **Why the membership filter matters:** one EC can hold several isomers, and only some of them belong to the
  pathway.
- **Self-check:** the number of distinct compounds recovered for each pathway must equal mummichog's
  `Hits.sig`. If it doesn't, the run stops with an error (`trace.strict: false` turns this into a warning).
- **Which features are listed:** all features of the hit ECs. `feature_sig` marks those below the p cutoff.
  An EC counts as significant when any one of its features does.
- Identities are **putative** (matched by mass and adduct only).

## Outputs (`<output_dir>/<run>/`)

| file | content |
|---|---|
| `pathway_features.tsv` | one row per (pathway, compound, feature): pathway statistics, KEGG/HMDB, EC, adduct, feature m/z, RT, p, t, `feature_sig`, carried columns |
| `pathway_summary.tsv` | one row per pathway below `trace.pathway_p_cutoff`: hits, significant features, and compounds ordered by best feature p |
| `plots/enrichment.png/.svg` | enrichment ratio vs −log10 p for all pathways; ratio = significant ECs / expected, as in MetaboAnalystR's plot; bubble size = significant ECs |
| `plots/pathways/NN_<pathway>.png/.svg` | volcano plot of all features (grey), with the pathway's features coloured by compound |
| `mummichog_input.txt`, `features.tsv` | what was sent to R, and the join key back to your features |
| `raw/` | MetaboAnalystR outputs, its peaks-to-paths plot, the exported library, `params.json`, `r_log.txt`, `versions.json` |

`<output_dir>/all_pathway_summary.tsv` combines the summaries of all runs.

## Layout

```
src/mummichog_app/
  config.py    YAML config → dataclasses (unknown keys rejected)
  inputs.py    read, map columns, neutral → ion, write mummichog input
  r_runner.py  Rscript + renv discovery, run r/run_psea.R, errors → RPipelineError
  r/run_psea.R MetaboAnalystR PSEA + library export
  trace.py     pathway → compound → feature mapping, summary
  plots.py     matplotlib figures
  pipeline.py  orchestration; cli.py  command line
streamlit_app.py  web app (thin layer over run_pipeline)
r-env/         renv project (renv.lock, setup.R)
tests/         pytest (no R needed)
```

Run the tests with `pytest`.
