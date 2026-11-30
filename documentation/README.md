# Sushi documentation

**Sushi** is the data processing pipeline for PRISM sequencing screens. It turns raw PRISM barcode counts from sequencing data into filtered counts, normalized counts, log2 fold changes (L2FC), dose-response curves, and biomarker associations.

![sushi workflow](Sushi_vignette_and_tutorial/images/sushi_workflow.png)

## Which guide do I need?

| You want to… | Read |
|---|---|
| Run the pipeline on **your own raw data** (you have count + metadata files, no PRISM infrastructure access) | [environment_setup.md](environment_setup.md), then [running_sushi.md](running_sushi.md) |
| **Understand or reproduce** how PRISM processed data you downloaded from the PRISM Portal | the [vignette and tutorial](Sushi_vignette_and_tutorial/vignette_and_tutorial.Rmd) ([compiled HTML](Sushi_vignette_and_tutorial/vignette_and_tutorial.html)) |
| Look up **what a column means** in any sushi input or output file | [column_reference.md](column_reference.md) |
| Get **starter metadata/config files** for your own run | [templates/](templates/) |

## What's here

- **[environment_setup.md](environment_setup.md)** — setting up Docker (recommended) or native R to run the pipeline.
- **[running_sushi.md](running_sushi.md)** — step-by-step guide to running every module on your own data: required input files and columns, configuration, per-module commands, expected outputs, and troubleshooting. Covers both runs with and without spiked-in control barcodes.
- **[column_reference.md](column_reference.md)** — column-by-column description of every sushi file.
- **[templates/](templates/)** — minimal example versions of each input file (`sample_meta.csv`, `cell_line_meta.csv`, `cell_set_and_pool_meta.csv`, `CB_meta.csv`, `qc_params.json`) and an annotated configuration file (`sushi.env`).
- **[Sushi_vignette_and_tutorial/](Sushi_vignette_and_tutorial/)** — an R Markdown vignette that walks through the pipeline's methods (normalization, QC, L2FC, dose-response, biomarkers) with runnable examples on a downloadable encorafenib test dataset.

## Questions

Contact the PRISM team at [prism@broadinstitute.org](mailto:prism@broadinstitute.org).
