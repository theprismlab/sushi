options(cli.unicode = FALSE)
library(argparse)
library(magrittr)
library(tidyverse)
suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(dplyr))
source("compute_l2fc/compute_l2fc_functions.R")
source("utils/kitchen_utensils.R")

# Argument parser ----
parser <- ArgumentParser()
# specify desired options
parser$add_argument("-v", "--verbose", action = "store_true", default = TRUE,
                    help = "Print extra output [default]")
parser$add_argument("-q", "--quietly", action = "store_false", dest = "verbose",
                    help = "Print little output")
parser$add_argument("-c", "--normalized_counts", default = "normalized_counts.csv",
                    help = "path to file containing normalized counts")
parser$add_argument("-ct", "--control_type", default = "ctl_vehicle",
                    help = "pert_type to use as control")
parser$add_argument("--cell_line_cols", default = "cell_set,pool_id,depmap_id,lua",
                    help = "Columns that describe a unique cell line")
parser$add_argument("--sig_cols", default = "pert_name,pert_dose,pert_dose_unit,day",
                    help = "Columns that identify unique perturbations")
parser$add_argument("--ctrl_cols", default = "cell_set,day,pcr_plate,replicate_plate,pert_vehicle",
                    help = "Columns used to identify unique control groups")
parser$add_argument("--bio_rep_col", default = "", help = "Column describing the biological replicate.")
parser$add_argument("--log2_norm_col", default = "log2_normalized_n",
                    help = "column containing counts with which to calculate l2fc")
parser$add_argument("-ff", "--filter_failed_lines", type = "logical",
                    help = "Filter out failed cell lines from the output file")
parser$add_argument("--pool_qc_path", default = "", help = "Path to pool level QC file")
parser$add_argument("--plate_cell_qc_path", default = "", help = "Path to plate cell QC file")
parser$add_argument("-o", "--out", default = getwd(), help = "Output path. Default is working directory")
parser$add_argument("--output_file", default = "l2fc.csv", help = "Name of file to output l2fc values")

# get command line options, if help option encountered print help and exit
args <- parser$parse_args()

# Set up parameters ----
normalized_counts = read_data_table(args$normalized_counts)
cell_line_cols = unlist(strsplit(args$cell_line_cols, ","))
ctrl_cols = unlist(strsplit(args$ctrl_cols, ","))
sig_cols = unlist(strsplit(args$sig_cols, ","))
bio_rep_col = args$bio_rep_col
control_type = args$control_type
log2_norm_col = args$log2_norm_col
pool_qc_path = args$pool_qc_path
plate_cell_qc_path = args$plate_cell_qc_path

# If l2fc files already exist, remove them ----
delete_existing_files(args$out, "^l2fc")
reset_removal_log(args$out, "compute_l2fc")

# Filter out failing pools
if (args$filter_failed_lines) {
  # Check that pool_qc_path is valid
  if (pool_qc_path == "") {
    append_critical_output("If filter_failed_lines is TRUE, please provide a path to the pool level QC file.",
                           output_path = args$out)
    stop("If filter_failed_lines is TRUE, please provide a path to the pool level QC file.")
  }

  # Filter failing pools
  pool_qc = read_data_table(pool_qc_path)
  join_cols = intersect(colnames(pool_qc), colnames(normalized_counts))
  failed_pools = pool_qc |> dplyr::filter(!is.na(plate_flag)) |> dplyr::select(all_of(join_cols))

  message("Removing ", nrow(failed_pools), " failing pools ...")
  pool_flags = pool_qc |> dplyr::filter(!is.na(plate_flag)) |> dplyr::select(all_of(c(join_cols, "plate_flag")))
  log_removals(dplyr::inner_join(normalized_counts, pool_flags, by = join_cols), args$out,
               module = "compute_l2fc", step = "pool_well_qc_flags", category = "qc_flag", level = "pool_well",
               keys = c("pcr_plate", "pcr_well", "pert_plate", "cell_set", "pool_id"),
               before = normalized_counts, reason_col = "plate_flag")
  normalized_counts = normalized_counts |> dplyr::anti_join(failed_pools, by = join_cols)
} else {
  message("Skipping pool filters ...")
}

# Log the rows that are never carried into l2fc ----
# Control barcodes, logged per PCR plate
if ("cb_name" %in% colnames(normalized_counts)) {
  log_removals(normalized_counts |> dplyr::filter(!is.na(cb_name)), args$out, module = "compute_l2fc",
               step = "control_barcodes", reason = "control_barcode", category = "by_design",
               level = "pcr_plate", keys = c("pcr_plate", "pert_plate"))
}
# Wells that are not treatments or negative controls
cell_line_counts = filter_control_barcodes(normalized_counts)
log_removals(cell_line_counts |>
               dplyr::filter(pert_type %in% c("empty", "", "CB_only", NA, "day_0")) |>
               dplyr::mutate(removal_reason = paste0("pert_type_", pert_type)),
             args$out, module = "compute_l2fc", step = "non_treatment_wells", category = "by_design",
             level = "pcr_well", keys = c("pcr_plate", "pcr_well", "pert_plate"),
             before = cell_line_counts, reason_col = "removal_reason")

# Compute log2 fold changes ----
print("Collapsing tech reps and computing log-fold change ...")
l2fc= compute_l2fc(normalized_counts= normalized_counts,
                   control_type= control_type,
                   sig_cols= sig_cols,
                   bio_rep_col = bio_rep_col,
                   ctrl_cols= ctrl_cols,
                   log2_norm_col= log2_norm_col,
                   cell_line_cols= cell_line_cols,
                   out= args$out)

# If filter_failed_lines is TRUE, filter out failed cell lines from the output file ----
if (args$filter_failed_lines) {
  if (plate_cell_qc_path == "") {
    append_critical_output("If filter_failed_lines is TRUE, please provide a path to the cell line level QC file.",
                           output_path = args$out)
    stop("If filter_failed_lines is TRUE, please provide a path to the cell line level QC file.")
  }

  # Write out the unfiltered l2fc file
  message("Writing out unfiltered l2fc file ...")
  l2fc_unfiltered_outpath = file.path(args$out, "l2fc_original.csv")
  write_out_table(l2fc, l2fc_unfiltered_outpath)

  # Filter failing cell lines
  plate_cell_qc = read_data_table(plate_cell_qc_path)
  join_cols = intersect(c(cell_line_cols, "pert_plate"), colnames(plate_cell_qc))
  failed_lines_pert_plate = plate_cell_qc %>% filter(qc_pass_pert_plate == FALSE) %>% select(all_of(join_cols))

  message("Removing ", nrow(failed_lines_pert_plate), " failing cell lines ...")
  # Log the removed cell lines. The reason is every flag the line has on the PCR plates of the pert plate.
  # A line with no flag is removed because too few of its replicates passed.
  failed_line_flags = plate_cell_qc |>
    dplyr::filter(qc_pass_pert_plate == FALSE) |>
    dplyr::group_by(across(all_of(join_cols))) |>
    dplyr::summarise(qc_flag = paste(sort(unique(na.omit(qc_flag))), collapse = "|"), .groups = "drop") |>
    dplyr::mutate(qc_flag = ifelse(qc_flag == "", "too_few_passing_replicates", qc_flag))
  log_removals(dplyr::inner_join(l2fc, failed_line_flags, by = join_cols), args$out,
               module = "compute_l2fc", step = "plate_cell_qc_flags", category = "qc_flag",
               level = "cell_line_pert_plate", keys = c("pert_plate", "cell_set", "pool_id", "depmap_id", "lua"),
               before = l2fc, reason_col = "qc_flag")
  l2fc = l2fc %>% anti_join(failed_lines_pert_plate, by = join_cols)
}

# Write out file ----
l2fc_outpath = file.path(args$out, args$output_file)
print(paste0('Writing out l2fc file to ', l2fc_outpath))
write_out_table(l2fc, l2fc_outpath)

# Ensure that l2fc file was successfully generated ----
check_file_exists(l2fc_outpath)
