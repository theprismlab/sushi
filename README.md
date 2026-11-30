# Sushi

Sushi is the data processing pipeline for PRISM sequencing screens. It converts raw PRISM barcode counts from sequencing data into filtered counts, normalized counts, log2 fold changes, dose-response curves, and biomarker associations.

## Documentation

All documentation lives in [`documentation/`](documentation/):

- [Running sushi on your own data](documentation/running_sushi.md) — for collaborators with raw count and metadata files (no PRISM infrastructure access), including [environment setup](documentation/environment_setup.md) and [file templates](documentation/templates/).
- [Vignette and tutorial](documentation/Sushi_vignette_and_tutorial/) — the pipeline's methods, with runnable R examples on a test dataset.
- [Column reference](documentation/column_reference.md) — what every column in every sushi file means.

## Repository layout

- `scripts/` — the pipeline modules; each folder holds one module's launcher (`.sh`), entry script (`.R`), and functions.
- `sushilib/` — Python utilities and the column schema (`sushilib/sushi_io/schema.yml`) used for file validation.
- `Dockerfile` — builds the image the pipeline runs in (R 4.4 + all dependencies).
- `documentation/` — guides, templates, and the vignette.
- `ui/` — internal launcher UI (see `ui/README.md`).
