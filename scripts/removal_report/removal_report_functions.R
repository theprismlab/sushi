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
