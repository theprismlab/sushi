# Running sushi on your own data

This guide is for collaborators who want to run the sushi pipeline **outside of PRISM's infrastructure** — you have raw barcode count files and metadata files, but no access to PRISM's internal APIs, databases, or compute. It walks through every step from an empty directory to dose-response curves and biomarkers, with the exact commands, the required input files and columns, and what to expect at each stage.

Before starting, set up your environment following [environment_setup.md](environment_setup.md). All commands below assume the Docker setup from that guide.

If you instead want to *understand or reproduce* the processing of data you downloaded from the PRISM Portal, see the [vignette](Sushi_vignette_and_tutorial/vignette_and_tutorial.Rmd), which runs the underlying R functions interactively.

## Contents

1. [How the pipeline fits together](#how-the-pipeline-fits-together)
2. [Which modules can you run?](#which-modules-can-you-run)
3. [Set up your build directory](#set-up-your-build-directory)
4. [Input file requirements](#input-file-requirements)
5. [Configuration](#configuration)
6. [Running the modules](#running-the-modules)
7. [A note on QC thresholds](#a-note-on-qc-thresholds)
8. [Troubleshooting](#troubleshooting)

## How the pipeline fits together

![sushi workflow](Sushi_vignette_and_tutorial/images/sushi_workflow.png)

Each module is a folder under `scripts/` containing a launcher (`<module>.sh`), an R entry script (`<module>.R`), and the module's functions (`<module>_functions.R`). Modules communicate only through CSV files in a single **build directory**, so you run them one at a time, in order:

| Order | Module | Input → Output | Needs control barcodes? |
|---|---|---|---|
| 1 | `collate_counts` | `raw_counts_uncollapsed.csv.gz` → `prism_barcode_counts.csv` | no |
| 2 | `filter_counts` | `prism_barcode_counts.csv` → `filtered_counts.csv` | no |
| 3 | `normalize` | `filtered_counts.csv` → `normalized_counts.csv` | **yes** |
| 4 | `qc_tables` | `normalized_counts.csv` → `qc_tables/*.csv` | yes |
| 5 | `compute_l2fc` | `normalized_counts.csv` → `l2fc.csv` | yes |
| 6 | `bias_correction` | `l2fc.csv` → `l2fc.csv` (in place) | yes |
| 7 | `collapse_replicates` | `l2fc.csv` → `collapsed_l2fc.csv` | yes |
| 8 | `drc` (dose_response) | `l2fc.csv` → `drc/DRC_TABLE.csv` | yes |
| 9 | `biomarker` | `collapsed_l2fc.csv` + `DRC_TABLE.csv` → `biomarker/*.csv` | yes |

The columns of every output file are described in the [column reference](column_reference.md).

```mermaid
flowchart TD
    raw[raw_counts_uncollapsed.csv.gz] --> collate(collate_counts)
    sm[sample_meta.csv] --> collate
    clm[cell_line_meta.csv] --> collate
    collate --> pbc[prism_barcode_counts.csv]
    pbc --> filter(filter_counts)
    sm --> filter
    cspm[cell_set_and_pool_meta.csv] --> filter
    filter --> fc[filtered_counts.csv]
    fc --> norm(normalize)
    cb[CB_meta.csv] --> norm
    norm --> nc[normalized_counts.csv]
    nc --> qc(qc_tables)
    qp[qc_params.json] --> qc
    nc --> l2fc(compute_l2fc)
    qc --> l2fc
    l2fc --> bias(bias_correction)
    bias --> lf[l2fc.csv]
    lf --> collapse(collapse_replicates)
    collapse --> clf[collapsed_l2fc.csv]
    lf --> drc(dose_response)
    drc --> drct[DRC_TABLE.csv]
    clf --> bio(biomarker)
    drct --> bio
    h5[DepMap feature .h5] --> bio
    bio --> biout[biomarker/*.csv]
```

## Which modules can you run?

**All of the modules in the table above run with only local files.** Which ones apply to you depends on your experiment:

- **No spiked-in control barcodes** (e.g. a custom PRISM run without a control barcode ladder): you can run steps 1–2 and stop at `filtered_counts.csv`. Normalization and everything downstream requires control barcodes and vehicle-control wells.
- **Control barcodes and vehicle controls present**: you can run the full pipeline through dose-response and biomarkers.

A few modules in `scripts/` exist only for PRISM's internal operation and **will not work** outside our infrastructure — don't run them:

- `create_sample_meta`, `create_cell_meta` — fetch metadata from internal databases (you supply these files yourself instead)
- `sushi_2_s3`, `load_bq` — upload results to PRISM's S3/BigQuery
- `launch_job.sh`, `make_config_file.groovy` — Jenkins orchestration

## Set up your build directory

Create one directory per run (the "build directory"). All inputs go in it and all outputs are written to it. It must be referenced by **absolute path** everywhere.

```
my_build/
├── raw_counts_uncollapsed.csv.gz   # your raw counts (from Nori or equivalent)
├── sample_meta.csv                 # you create — see below
├── cell_line_meta.csv              # you create — see below
├── cell_set_and_pool_meta.csv      # you create — see below
├── CB_meta.csv                     # you create — only if you have control barcodes
└── qc_params.json                  # copy from documentation/templates/
```

Starter versions of every file are in [`documentation/templates/`](templates/).

## Input file requirements

The pipeline validates columns as it goes; this section lists what each file **must** contain. Column datatypes are enforced against [`sushilib/sushi_io/schema.yml`](../sushilib/sushi_io/schema.yml). All files are plain CSV (the raw counts may be gzipped).

### raw_counts_uncollapsed.csv.gz

One row per (flowcell, lane, index pair, barcode) with its read count. This is the output of PRISM's read-counting step (Nori); if you generate it yourself, it needs:

| Column | Required | Notes |
|---|---|---|
| `index_1`, `index_2` | yes | PCR well / plate indices as sequenced |
| `forward_read_barcode` | yes | the detected barcode sequence |
| `n` | yes | read count |
| `flowcell_name`, `flowcell_lane` | strongly recommended | needed when `SEQUENCING_INDEX_COLS` includes `flowcell_names` (the default). If your file lacks them, set `SEQUENCING_INDEX_COLS=index_1,index_2` |

### sample_meta.csv

One row per PCR well. This is the file that defines your experimental design, and most configuration columns (`SIG_COLS`, `CONTROL_COLS`, `ID_COLS`) refer to columns in it.

Required always (for steps 1–2):

| Column | Why |
|---|---|
| `pcr_plate`, `pcr_well` | the default `ID_COLS`; must uniquely identify every well |
| `index_1`, `index_2`, `flowcell_names` | the default `SEQUENCING_INDEX_COLS`; must uniquely identify every well and map 1:1 to (`pcr_plate`, `pcr_well`) |
| `flowcell_lanes` | paired with `flowcell_names` to enumerate expected flowcell+lane combinations; multiple lanes can be separated with `,`, `;`, or `:` (e.g. `"1,2"`) |
| `cell_set` | joins each well to `cell_set_and_pool_meta.csv` to determine which cell lines are expected in it; every value must exist in that file |

Required additionally for normalization and beyond (steps 3+):

| Column | Why |
|---|---|
| `cb_ladder` | names the control barcode ladder in the well; must match `cb_ladder` values in `CB_meta.csv`. **Omit this column entirely if you have no control barcodes** — its presence triggers the control-barcode logic |
| `pert_type` | identifies controls: use `ctl_vehicle` for negative controls, `trt_poscon` for positive controls, `trt_cp` for treatments |
| `pert_name`, `pert_id`, `pert_dose`, `pert_dose_unit`, `pert_vehicle` | treatment description; part of the default `SIG_COLS`/`CONTROL_COLS` |
| `day` | timepoint; part of the default `SIG_COLS` and `CONTROL_COLS` |
| `bio_rep`, `tech_rep` | replicate structure; `bio_rep` is the default `BIO_REP_COL` |
| `pert_plate`, `replicate_plate` | replicate-plate structure (`replicate_plate` is part of the default `CONTROL_COLS`; `pert_plate` is required by `qc_tables`) |
| `project_code`, `x_project_id` | screen/project labels (`project_code` is required by `qc_tables`; `x_project_id` is part of the default `SIG_COLS`) |

Any other column is passed through unchanged and will appear in the outputs.

Value rules that are checked:

- `(flowcell_names, index_1, index_2)` must be filled in for every row, be unique, and map 1:1 to `(pcr_plate, pcr_well)`.
- Every `cell_set` value must appear in `cell_set_and_pool_meta.csv`.
- Negative-control wells (`pert_type == ctl_vehicle`): the default normalization method needs at least 6 distinct vehicle-control wells per PCR plate (see step 3).

### cell_line_meta.csv

Maps barcode sequences to cell lines. One row per barcoded cell line:

| Column | Notes |
|---|---|
| `depmap_id` | cell line identifier |
| `lua` | PRISM barcode identifier |
| `forward_read_barcode` | the DNA sequence of the barcode |

Do not add extra annotation columns here — any column shared between `cell_line_meta` and `cell_set_and_pool_meta` becomes a join key in `filter_counts`, and columns only in `cell_line_meta` end up `NA` for cell lines with zero reads. Put annotations (like `growth_condition`) in `cell_set_and_pool_meta.csv` instead.

### cell_set_and_pool_meta.csv

Defines which cell lines make up each cell set. One row per (cell set, cell line):

| Column | Required | Notes |
|---|---|---|
| `cell_set`, `depmap_id`, `lua` | yes | a (depmap_id, lua) pair must appear at most once per cell set |
| `pool_id` | yes for steps 4+ | required by `qc_tables` and part of the default `CELL_LINE_COLS` |
| `growth_condition` | yes for step 6 | required by `bias_correction` (the default `GROWTH_PATTERN_COL`); must be filled for every row |

### CB_meta.csv

Control barcode metadata. **The filename and location are fixed**: the pipeline always reads `$BUILD_DIR/CB_meta.csv`.

- **No control barcodes?** Simply don't create the file (and leave `cb_ladder` out of `sample_meta.csv`). Steps 1–2 tolerate its absence; steps 3+ cannot run.
- **With control barcodes**, it needs:

| Column | Notes |
|---|---|
| `forward_read_barcode` | the DNA sequence of the control barcode |
| `cb_name` | name of the control barcode |
| `cb_log2_dose` (or `cb_log10_dose`) | known spike-in dose; log10 is converted to log2 automatically |
| `cb_ladder` | ladder name; must match `sample_meta.cb_ladder` |
| `cb_type` | optional; if present, only rows with `well_norm` are used for normalization |

Each well needs at least 5 usable control barcodes for normalization — wells with fewer are dropped.

### qc_params.json

QC thresholds, as a flat JSON object. Copy [`templates/qc_params.json`](templates/qc_params.json) and adjust — but read [the note on QC thresholds](#a-note-on-qc-thresholds) first. `nc_raw_count_threshold` and `well_reads_threshold` should equal your `COUNT_THRESHOLD`.

### Biomarker feature file (optional, step 9 only)

The biomarker module needs an HDF5 file of DepMap features (groups such as `Expression`, `Mutation`, `CRISPR`, each containing `mat`, `row_meta`, `column_meta`). PRISM's prepared file (e.g. `prism_biomarker_public_0625.h5`) is included in PRISM Portal data downloads; it is also part of the vignette test data at <https://assets.clue.io/vignette_test_data/vignette_test_data.zip>. Place it somewhere you mount into the container and point `BIOMARKER_FILE` at it.

## Configuration

The module scripts are configured entirely through environment variables. Copy the annotated template and edit it:

```bash
cp documentation/templates/sushi.env my_build.env
# edit my_build.env: at minimum BUILD_DIR, SEQ_TYPE, SCREEN_TYPE
```

Two rules save most debugging time:

1. **Set every variable in the template.** An empty variable does *not* fall back to the R default — it overrides it with an empty string. TRUE/FALSE flags that are left empty cause errors like `argument is of length zero` or `missing value where TRUE/FALSE needed`.
2. **Keep the derived thresholds consistent.** `LOW_ABUNDANCE_THRESHOLD` should be 0.5 × `COUNT_THRESHOLD` and `READ_DETECTION_LIMIT` 0.25 × `COUNT_THRESHOLD` (internally these are derived automatically; here you set them yourself).

The variables are documented inline in [`templates/sushi.env`](templates/sushi.env).

## Running the modules

Every module is invoked the same way: from the repo root, run the module's launcher inside the container, with the repo mounted at `/workspace` and your build directory mounted at the **same absolute path** named in `BUILD_DIR`:

```bash
run_module () {
  docker run --rm \
    -v "$PWD":/workspace \
    -v /data/my_build:/data/my_build \
    --env-file my_build.env \
    -w /workspace/scripts \
    sushi bash "$1"
}
```

(Replace `/data/my_build` with your build directory. The `-w /workspace/scripts` is required — the scripts reference each other by relative path.)

Then, in order:

### 1. collate_counts

```bash
run_module collate_counts/collate_counts.sh
```

Sums raw reads across flowcells and lanes for each well, and separates known barcodes (present in `cell_line_meta.csv` or `CB_meta.csv`) from unknown ones.

**Expect:** `prism_barcode_counts.csv` (one row per well × known barcode, columns `pcr_plate, pcr_well, forward_read_barcode, n`) and `unknown_barcode_counts.csv`. A `cat: /local/jenkins/.clue_api_key: No such file or directory` line at the top of the log is harmless — that key is only used internally. If some wells sum to zero reads, a `missing_flowcells.csv` is also written with a warning.

### 2. filter_counts

```bash
run_module filter_counts/filter_counts.sh
```

Maps each counted barcode to its cell line (or control barcode), keeps only barcodes *expected* in each well based on the well's `cell_set`, and imputes `n = 0` for expected cell lines that were not detected.

**Expect:** `filtered_counts.csv` (one row per well × expected cell line, fully annotated with your sample_meta columns) and `annotated_counts.csv` (all reads, flagged with `expected_read`). The log prints a cell-line purity figure per plate.

**If you have no control barcodes, you are done** — `filtered_counts.csv` is your final output.

### 3. normalize

```bash
run_module normalize/normalize.sh
```

Fits the control-barcode dose ladder in each well and uses it to put all wells on a common scale (see the [vignette](Sushi_vignette_and_tutorial/vignette_and_tutorial.Rmd) for the method).

**Expect:** `normalized_counts.csv` = `filtered_counts.csv` plus `cb_intercept`, `log2_normalized_n`, and `log2_pseudovalue`. The log prints how many wells contained enough control barcodes; wells with fewer than 5 usable ones are dropped. The default `NORM_METHOD=normalize_then_shift` stops if any PCR plate has fewer than 6 distinct vehicle-control wells — for small experiments, switch to `NORM_METHOD=normalize_with_pseudocount` with a `PSEUDOCOUNT` of at least `READ_DETECTION_LIMIT`.

### 4. qc_tables

```bash
run_module qc_tables/qc_tables.sh
```

Computes well-, cell-line-, and pool-level QC (see [the note on QC thresholds](#a-note-on-qc-thresholds)).

**Expect:** a `qc_tables/` folder in the build directory containing `plate_cell_qc_table.csv` (per plate × cell line pass/fail), `pool_well_qc_table.csv`, and flag summaries. `compute_l2fc` reads these when `FILTER_FAILED_LINES=TRUE`, so run this before step 5 (or set `FILTER_FAILED_LINES=FALSE` to skip QC filtering).

### 5. compute_l2fc

```bash
run_module compute_l2fc/compute_l2fc.sh
```

Averages normalized counts across technical replicates and computes log2 fold change against the matched vehicle controls.

**Expect:** `l2fc.csv`, one row per cell line × treatment condition × biological replicate. Note the output keeps only the configured grouping columns (`SIG_COLS`, `CELL_LINE_COLS`, `CONTROL_COLS`, `BIO_REP_COL`) plus the computed values — if you need an extra column downstream, add it to one of those lists.

### 6. bias_correction

```bash
run_module bias_correction/bias_correction.sh
```

Removes variance associated with growth pattern and negative-control abundance. Requires `growth_condition` to be populated for every cell line.

**Expect:** `l2fc.csv` is **overwritten in place**; the corrected value is in `l2fc` and the original is preserved as `l2fc_uncorrected`. Skip this step if you don't have growth annotations (downstream steps work either way).

### 7. collapse_replicates

```bash
run_module collapse_replicates/collapse_replicates.sh
```

Takes the median L2FC across biological replicates. With `MT_FILTER=TRUE` (MTS/APS screens only), pools that break dose-response monotonicity are flagged and removed.

**Expect:** `collapsed_l2fc.csv`, one row per cell line × treatment condition, plus `collapsed_l2fc_original.csv` (pre-filter) and, with the monotonicity filter on, `qc_tables/trt_pools_qc.csv`.

### 8. drc (dose-response)

```bash
run_module drc/dose_response.sh
```

Fits 4-parameter dose-response curves to viability (2^l2fc) per cell line and treatment, and computes AUC/IC50. Treatments need more than 4 distinct doses to be fit.

**Expect:** `drc/DRC_TABLE.csv` with the fit parameters, `auc`, `auc_riemann`, and `ic50` columns described in the [column reference](column_reference.md#drc_table). `L-BFGS-B needs finite values` warnings in the log are normal — they come from optimizer restarts, not failed fits.

### 9. biomarker

```bash
run_module biomarker/biomarker.sh
```

Correlates L2FC and/or AUC profiles against DepMap features (univariate), and trains random-forest models over feature sets (multivariate).

**Expect:** a `biomarker/` folder with `median_l2fc_univariate_biomarkers.csv`, `log2_auc_univariate_biomarkers.csv`, and the multivariate equivalents, depending on which flags you enabled. Univariate analysis needs at least 100 of your cell lines to match the feature file; multivariate requires the `CopyNumber`, `Mutation`, `Fusion`, `Lineage`, `Expression`, and `CRISPR` groups to be present in the HDF5.

## A note on QC thresholds

The thresholds in `qc_params.json` — negative-control raw count > 40–100, negative-control MAD < 1, positive-control viability < 0.25, error rate < 0.05, and the pool-outlier cutoffs — were **developed and validated for PRISM's production screens** (MTS/CPS/EPS/APS formats, PRISM cell sets, standard plate layouts and replicate counts). For a custom experiment they are a reasonable starting point, not a calibrated standard:

- If your experiment has more replicates (EPS-like), the variability threshold may be too strict; PRISM uses 1.5 instead of 1 for EPS.
- If you have no positive control, the two poscon-based metrics are skipped automatically.
- Review `qc_tables/plate_cell_qc_flags.csv` before trusting `FILTER_FAILED_LINES=TRUE` — on a small or unusual experiment, blanket filtering can remove real signal.

The metric definitions are documented in the [vignette](Sushi_vignette_and_tutorial/vignette_and_tutorial.Rmd) under "Filtering based on quality control".

## Troubleshooting

| Symptom | Likely cause |
|---|---|
| `cat: /local/jenkins/.clue_api_key: No such file or directory` | Harmless — internal API key, unused by the modules you run |
| `Schema file not found` | The repo isn't mounted (or you're not in `/workspace/scripts`); `read_data_table` locates `sushilib/sushi_io/schema.yml` relative to the repo root |
| `cannot open file '.../": it is a directory` or argparse errors about missing values | An env var in your `.env` file is empty — set every variable |
| `missing value where TRUE/FALSE needed` | A TRUE/FALSE flag (e.g. `REMOVE_DATA`, `FILTER_FAILED_LINES`, `MT_FILTER`) is empty or misspelled |
| collate_counts: `Not all sequencing_index_cols...` | Your raw counts file lacks `flowcell_name`/`flowcell_lane`; set `SEQUENCING_INDEX_COLS=index_1,index_2` |
| filter_counts errors about `cb_ladder` merge | `sample_meta.csv` has a `cb_ladder` column but there is no `CB_meta.csv` in the build dir — remove the column or supply the file |
| normalize: `file not found ... CB_meta.csv` | `CB_meta.csv` is required from this step on, at exactly `$BUILD_DIR/CB_meta.csv` |
| normalize output is missing wells | Those wells had < 5 usable control barcodes; check the flag suffixes in the `cb_ladder` column of `normalized_counts.csv` |
| Everything runs but zero rows come out | Check that `(flowcell_names, index_1, index_2)` in `sample_meta.csv` exactly match the values in the raw counts file (including `REVERSE_INDEX2` handling for NovaSeq/DRAGEN) |
| Weird failures on macOS without Docker | Native macOS is not supported for `collate_counts` (BSD `zcat`/`wc` incompatibilities) — use Docker |
