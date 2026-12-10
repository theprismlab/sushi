#' Read removal logs
#'
#' Reads and binds every log in log_dir whose file name matches the pattern.
#' Everything is read as character so that logs from different modules can be bound.
read_removal_logs = function(log_dir, totals = FALSE) {
  paths = list.files(log_dir, pattern = "^removal_log_.*\\.csv$", full.names = TRUE)
  paths = paths[grepl("_totals\\.csv$", paths) == totals]
  lapply(paths, data.table::fread, colClasses = "character", na.strings = c("", "NA")) |>
    data.table::rbindlist(fill = TRUE) |>
    as.data.frame()
}

# Adds any missing columns as NA. Also works on a dataframe with no rows.
add_missing_cols = function(df, cols) {
  for (col in setdiff(cols, colnames(df))) df[[col]] = rep(NA_character_, nrow(df))
  df
}

#' Build the data removal report
#'
#' Combines the per-module removal logs written by log_removals (kitchen_utensils.R).
#'
#' @param log_dir Path to the removal_logs directory of a build.
#' @returns List of two dataframes:
#' \itemize{
#'   \item detail: one row per removed unit.
#'   \item summary: number of removed units per module, step, reason and plate, with denominators.
#'         Includes plates where nothing was removed.
#' }
build_removal_report = function(log_dir) {
  id_cols = c("module", "step", "reason", "category", "level", REMOVAL_KEY_COLS)
  plate_cols = c("module", "step", "level", "pert_plate", "pcr_plate")

  # Detail: add any missing columns, then sum counts in case a unit was logged in pieces
  detail = read_removal_logs(log_dir) |>
    add_missing_cols(c(id_cols, "n_rows", "n_reads")) |>
    dplyr::group_by(dplyr::across(tidyselect::all_of(id_cols))) |>
    dplyr::summarise(n_rows = sum(as.numeric(n_rows)), n_reads = sum(as.numeric(n_reads)), .groups = "drop") |>
    dplyr::arrange(module, step, reason)

  totals = read_removal_logs(log_dir, totals = TRUE) |>
    add_missing_cols(c(plate_cols, "n_total", "n_reads_total")) |>
    dplyr::distinct(dplyr::across(tidyselect::all_of(plate_cols)), .keep_all = TRUE) |>
    dplyr::mutate(n_total = as.numeric(n_total), n_reads_total = as.numeric(n_reads_total))

  # Number of removed units per reason and plate
  summary_cols = c("module", "step", "reason", "category", "level", "pert_plate", "pcr_plate")
  counts = detail |>
    dplyr::group_by(dplyr::across(tidyselect::all_of(summary_cols))) |>
    dplyr::summarise(n_removed = dplyr::n(), n_reads_removed = sum(n_reads), .groups = "drop")

  # Every plate of a step gets a row for every reason of that step, with zeros where nothing was removed.
  # This keeps the denominators complete when the summary is added up across plates.
  # Steps logged without a denominator are kept with a missing n_total.
  plate_reasons = totals |>
    dplyr::inner_join(dplyr::distinct(counts, module, step, reason, category, level),
                      by = c("module", "step", "level"), relationship = "many-to-many")
  summary = dplyr::full_join(plate_reasons, counts, by = summary_cols) |>
    dplyr::mutate(n_reads_removed = ifelse(is.na(n_removed) & !is.na(n_reads_total), 0, n_reads_removed),
                  n_removed = dplyr::coalesce(n_removed, 0L),
                  fraction_removed = n_removed / n_total) |>
    dplyr::arrange(dplyr::across(tidyselect::all_of(summary_cols))) |>
    dplyr::select(module, step, reason, category, level, pert_plate, pcr_plate,
                  n_removed, n_total, fraction_removed, n_reads_removed, n_reads_total)

  return(list(detail = detail, summary = summary))
}

# Pipeline order, used to credit a point to the first step that removed it
MODULE_ORDER = c("create_sample_meta", "create_cell_meta", "collate_counts", "filter_counts", "normalize",
                 "well_metrics", "compute_l2fc", "bias_correction", "collapse_replicates", "drc", "synergy")

# Columns that identify one point: a cell line in a PCR well
POINT_COLS = c("pert_plate", "pcr_plate", "pcr_well", "cell_set", "pool_id", "depmap_id", "lua")

# The two grains the grid is written at. A point is their common refinement, so every coarser
# grouping (PCR well, pool x PCR plate, cell line x pert plate, ...) is a sum over one of them.
GRID_GRAINS = list(cell_line_pcr_plate = c("pert_plate", "pcr_plate", "cell_set", "pool_id", "depmap_id", "lua"),
                   pool_pcr_well = c("pert_plate", "pcr_plate", "pcr_well", "cell_set", "pool_id"))

#' Build the removal grid
#'
#' Lays the removal logs over every expected point (cell line x PCR well) of the build, so that the
#' fraction of removed points can be taken over any combination of well, plate, pool and cell line.
#' A point removed by several steps is credited to the first one in pipeline order.
#'
#' Removals keyed on a treatment (no matching negative control, bias correction, dose response, ...)
#' cannot be tied to PCR wells and are left out, as are read counts and control barcodes.
#' Those remain in the summary table.
#'
#' @param logs Removal logs, as returned by read_removal_logs.
#' @param sample_meta Sample metadata with one row per PCR well.
#' @param cell_set_and_pool_meta Members of each cell set.
#' @returns Dataframe with the number of points (n_points) per group of each grain in GRID_GRAINS and
#'          removal reason. Points that were kept have a missing module, step, reason and category.
build_removal_grid = function(logs, sample_meta, cell_set_and_pool_meta) {
  label_cols = c("module", "step", "reason", "category")
  as_chr_dt = function(df, cols) {
    df = add_missing_cols(as.data.frame(df), cols)[cols]
    df[] = lapply(df, as.character)
    data.table::as.data.table(unique(df))
  }

  # Every expected point: the wells that have a cell set, crossed with the members of that cell set
  # ponytail: one character row per point, about as large as normalized_counts. Integer ids if memory gets tight.
  wells = as_chr_dt(sample_meta, c("pert_plate", "pcr_plate", "pcr_well", "cell_set"))
  cells = as_chr_dt(cell_set_and_pool_meta, c("cell_set", "pool_id", "depmap_id", "lua"))
  points = merge(wells[!cell_set %in% c(NA, "NA", "", " ")], cells, by = "cell_set", allow.cartesian = TRUE)

  logs = add_missing_cols(logs, c(label_cols, REMOVAL_KEY_COLS))
  logs = logs |>
    dplyr::filter(category != "read_level", step != "control_barcodes",
                  is.na(pert_id), is.na(pert_name), is.na(pert_dose)) |>
    dplyr::arrange(match(module, MODULE_ORDER))
  # A row without the key its level is named for cannot be placed. Without this, a cell line logged
  # with a missing depmap_id would match every point of its cell set.
  required = dplyr::case_when(grepl("cell_line", logs$level) ~ is.na(logs$depmap_id),
                              grepl("well", logs$level) ~ is.na(logs$pcr_well),
                              .default = FALSE)
  logs = logs[!required, ]
  logs$order = seq_len(nrow(logs))
  # A cell line identifies its pool, and lines in several pools are logged with a joined pool_id
  logs$pool_id[!is.na(logs$depmap_id)] = NA

  # Match the rows of each step to their points on the keys that step logs. A row that is missing one
  # of its step's keys (a blank cell set member, say) matches nothing, rather than every point that
  # shares its remaining keys.
  removed = data.table::data.table(order = integer())
  if (nrow(logs) > 0) {
    removed = lapply(split(logs, paste(logs$module, logs$step)), function(part) {
      by = POINT_COLS[colSums(!is.na(part[POINT_COLS])) > 0]
      part = part[stats::complete.cases(part[by]), ]
      if (length(by) == 0 || nrow(part) == 0) return(NULL) # nothing to match on
      merge(points, data.table::as.data.table(part[c(by, "order")]), by = by, allow.cartesian = TRUE)
    }) |> data.table::rbindlist(fill = TRUE)
  }
  removed = add_missing_cols(as.data.frame(removed), POINT_COLS) |>
    dplyr::arrange(order) |>
    dplyr::distinct(dplyr::across(tidyselect::all_of(POINT_COLS)), .keep_all = TRUE) |>
    dplyr::select(tidyselect::all_of(c(POINT_COLS, "order"))) |>
    dplyr::left_join(logs[c("order", label_cols)], by = "order")
  points = merge(points, data.table::as.data.table(removed), by = POINT_COLS, all.x = TRUE)

  lapply(names(GRID_GRAINS), function(grain) {
    points |>
      dplyr::count(dplyr::across(tidyselect::all_of(c(GRID_GRAINS[[grain]], label_cols))), name = "n_points") |>
      dplyr::mutate(grain = grain)
  }) |>
    dplyr::bind_rows() |>
    as.data.frame() |>
    add_missing_cols(POINT_COLS) |>
    dplyr::select(grain, tidyselect::all_of(c(POINT_COLS, label_cols)), n_points)
}

#' Rules behind the removal reasons
#'
#' Spells out the rule and threshold that each threshold-based removal reason stands for.
#' Values that sushi reads from qc_params.json are taken from `qc_params`. The others are fixed in the
#' code of the module named next to them, and have to be updated here if they change there.
#'
#' @param qc_params Named list of the QC parameters of the build, as read from qc_params.json.
#' @returns Named character vector, from reason to rule.
removal_rules = function(qc_params = list()) {
  p = function(name) if (is.null(qc_params[[name]])) "(not in qc_params)" else as.character(qc_params[[name]])
  c(
    # well_metrics: id_cols_qc_flags
    well_reads = paste("median control barcode reads <", p("well_reads_threshold")),
    contamination = paste("fraction of expected reads <", p("contamination_threshold")),
    cb_linearity = paste("control barcode MAE >", p("cb_mae_threshold"), "or Spearman <", p("cb_spearman_threshold")),
    cb_cl_ratio = paste0("control barcode to cell line read ratio outside ", p("cb_cl_ratio_low_negcon"), " to ",
                         p("cb_cl_ratio_high_negcon"), " (vehicle wells) or ", p("cb_cl_ratio_low_poscon"), " to ",
                         p("cb_cl_ratio_high_poscon"), " (positive control wells)"),
    # qc_tables: plate_cell_qc_flags. A cell line is removed from a pert plate when too few replicates pass.
    nc_variability = paste("MAD of log2 normalized counts in negative controls >", p("nc_variability_threshold")),
    error_rate = paste("error rate >", p("error_rate_threshold")),
    pc_viability = paste("positive control viability >", p("pc_viability_threshold")),
    nc_raw_count = paste("median raw count in negative controls <=", p("nc_raw_count_threshold")),
    too_few_passing_replicates = "passing replicates of the pert plate hold no more than one treatment replicate",
    # qc_tables: get_outlier_pools, fixed defaults
    "pool failed" = "pool median differs from the plate's control profile by > 2 (log2)",
    "Well has several failing pools" = "more than 25% of the well's pools differ from the control profile by > 2 (log2)",
    "Pool fails in several wells" = "pool differs from the control profile by > 2 (log2) in more than 25% of the plate's control wells",
    # normalize: get_valid_norm_cbs, fixed
    not_enough_valid_control_barcodes = "4 or fewer usable control barcodes in the well",
    # collapse_replicates: flag_breaks, fixed defaults
    "Detected pool valley" = "more than 25% of the pool's cell lines are killed (l2fc < -2) at a dose but not at its neighbours (l2fc > -1)",
    "Detected pool hill" = "more than 25% of the pool's cell lines survive (l2fc > -1) at a dose but are killed at its neighbours (l2fc < -2)",
    "Several pools in cell_set break monotonicity" = "more than 50% of the cell set's pools break monotonicity for the treatment",
    # drc
    four_or_fewer_doses_in_screen = "4 or fewer unique doses",
    four_or_fewer_finite_doses = "4 or fewer doses with a finite l2fc"
  )
}

#' Add the rule behind each reason as a `threshold` column
#'
#' A reason made of several flags joined by "|" gets the rule of each. Reasons without a rule are left missing.
add_thresholds = function(df, rules) {
  df$threshold = vapply(strsplit(as.character(df$reason), "|", fixed = TRUE), function(flags) {
    found = rules[intersect(flags, names(rules))]
    if (length(found) == 0) NA_character_ else paste(found, collapse = "; ")
  }, character(1))
  df
}
