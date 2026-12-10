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
args <- parser$parse_args()

# Combine the removal logs written by the other modules ----
log_dir = file.path(args$out, "removal_logs")
if (!dir.exists(log_dir)) {
  stop("No removal_logs directory in ", args$out, ". Run the other modules before removal_report.")
}
report = build_removal_report(log_dir)
message("Found ", nrow(report$detail), " removed units across ",
        dplyr::n_distinct(report$detail$module), " modules.")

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
