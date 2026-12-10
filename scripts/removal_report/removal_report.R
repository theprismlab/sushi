options(cli.unicode = FALSE)
suppressPackageStartupMessages({
  library(argparse)
  library(tidyverse)
  library(data.table)
})
source("utils/kitchen_utensils.R")
source("removal_report/removal_report_functions.R")

# Argument parser ----
parser <- ArgumentParser()
parser$add_argument("-o", "--out", default = getwd(), help = "Build directory. Default is working directory")
parser$add_argument("--sample_meta", default = "sample_meta.csv", help = "Sample metadata file in the build directory")
parser$add_argument("--cell_set_and_pool_meta", default = "cell_set_and_pool_meta.csv",
                    help = "Cell set and pool metadata file in the build directory")
parser$add_argument("--qc_params", default = "qc_params.json", help = "QC parameters file in the build directory")
args <- parser$parse_args()

# Combine the removal logs written by the other modules ----
log_dir = file.path(args$out, "removal_logs")
if (!dir.exists(log_dir)) {
  stop("No removal_logs directory in ", args$out, ". Run the other modules before removal_report.")
}
report = build_removal_report(log_dir)
message("Found ", nrow(report$detail), " removed units across ",
        dplyr::n_distinct(report$detail$module), " modules.")

# Rule and threshold behind each reason, with the QC parameters this build ran with ----
qc_params_path = file.path(args$out, args$qc_params)
qc_params = if (file.exists(qc_params_path)) jsonlite::fromJSON(qc_params_path) else list()
rules = removal_rules(qc_params)
report$summary = add_thresholds(report$summary, rules)

# Write out files ----
# Missing values are written as empty fields rather than "NA" so that they load into BigQuery as NULL.
detail_outpath = file.path(args$out, "data_removal_report.csv")
message("Writing out data_removal_report to ", detail_outpath)
readr::write_csv(report$detail, detail_outpath, na = "")
check_file_exists(detail_outpath)

summary_outpath = file.path(args$out, "data_removal_summary.csv")
message("Writing out data_removal_summary to ", summary_outpath)
readr::write_csv(report$summary, summary_outpath, na = "")
check_file_exists(summary_outpath)

# Removal grid: removed and kept points per cell line x PCR plate and per pool x PCR well ----
meta_paths = file.path(args$out, c(args$sample_meta, args$cell_set_and_pool_meta))
if (all(file.exists(meta_paths))) {
  grid = build_removal_grid(logs = read_removal_logs(log_dir),
                            sample_meta = data.table::fread(meta_paths[1], colClasses = "character"),
                            cell_set_and_pool_meta = data.table::fread(meta_paths[2], colClasses = "character"))
  grid = add_thresholds(grid, rules)
  grid_outpath = file.path(args$out, "data_removal_grid.csv")
  message("Writing out data_removal_grid to ", grid_outpath)
  readr::write_csv(grid, grid_outpath, na = "")
  check_file_exists(grid_outpath)
} else {
  message("Skipping data_removal_grid, missing ", paste(meta_paths[!file.exists(meta_paths)], collapse = ", "))
}
