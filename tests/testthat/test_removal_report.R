# Run with: Rscript -e 'testthat::test_file("tests/testthat/test_removal_report.R")'
source(testthat::test_path("..", "..", "scripts", "utils", "kitchen_utensils.R"))
source(testthat::test_path("..", "..", "scripts", "removal_report", "removal_report_functions.R"))

test_that("removal logs are combined into detail and summary tables", {
  out = tempfile()
  on.exit(unlink(out, recursive = TRUE))

  # 2 plates x 3 wells x 2 cell lines
  counts = expand.grid(pcr_plate = c("P1", "P2"), pcr_well = c("A01", "A02", "A03"),
                       depmap_id = c("ACH-1", "ACH-2"), stringsAsFactors = FALSE)
  counts$pert_plate = "PERT1"
  counts$n = 10

  # Well level removal with a per-row reason: one well on each plate
  flagged = counts[counts$pcr_well == "A01", ]
  flagged$qc_flag = ifelse(flagged$pcr_plate == "P1", "well_reads", "contamination")
  log_removals(flagged, out, module = "well_metrics", step = "id_cols_qc_flags", category = "qc_flag",
               level = "pcr_well", keys = c("pcr_plate", "pcr_well", "pert_plate"),
               before = counts, reason_col = "qc_flag", reads_col = "n")

  # Cell line level removal from a second module, plus a step that removed nothing
  log_removals(counts[counts$depmap_id == "ACH-2", ], out, module = "compute_l2fc", step = "failed_lines",
               reason = "nc_variability", category = "qc_flag", level = "cell_line_pert_plate",
               keys = c("pert_plate", "depmap_id"), before = counts)
  log_removals(counts[0, ], out, module = "compute_l2fc", step = "failed_pools", reason = "pool failed",
               category = "qc_flag", level = "pool_well", keys = c("pcr_plate", "pcr_well"), before = counts)

  report = build_removal_report(file.path(out, "removal_logs"))

  # Detail: one row per removed unit, every key column present
  expect_true(all(REMOVAL_KEY_COLS %in% colnames(report$detail)))
  expect_equal(nrow(report$detail), 3) # 2 wells + 1 cell line
  wells = report$detail[report$detail$module == "well_metrics", ]
  expect_setequal(wells$reason, c("well_reads", "contamination"))
  expect_equal(wells$n_rows, c(2, 2)) # 2 cell line rows per well
  expect_equal(wells$n_reads, c(20, 20))
  expect_true(all(is.na(wells$depmap_id)))

  # Summary: denominators come from `before`
  s = report$summary
  # P2 had no well_reads removals but still gets a row, so that totals add up across plates
  expect_equal(s$n_removed[s$module == "well_metrics" & s$reason == "well_reads" & s$pcr_plate == "P2"], 0)
  expect_equal(sum(s$n_total[s$module == "well_metrics" & s$reason == "well_reads"]), 6)
  well_summary = s[s$module == "well_metrics" & s$pcr_plate == "P1" & s$reason == "well_reads", ]
  expect_equal(well_summary$n_removed, 1)
  expect_equal(well_summary$n_total, 3)
  expect_equal(well_summary$fraction_removed, 1 / 3)
  expect_equal(well_summary$n_reads_removed, 20)
  expect_equal(well_summary$n_reads_total, 60)
  line_summary = s[s$module == "compute_l2fc", ]
  expect_equal(line_summary$n_removed, 1)
  expect_equal(line_summary$n_total, 2)

  # Re-running a module replaces its log instead of appending to it
  reset_removal_log(out, "compute_l2fc")
  expect_setequal(build_removal_report(file.path(out, "removal_logs"))$detail$module, "well_metrics")
})

test_that("a build with nothing removed gives empty tables", {
  out = tempfile()
  on.exit(unlink(out, recursive = TRUE))
  dir.create(file.path(out, "removal_logs"), recursive = TRUE)
  report = build_removal_report(file.path(out, "removal_logs"))
  expect_equal(nrow(report$detail), 0)
  expect_equal(nrow(report$summary), 0)
  expect_true(all(c("module", "reason", "n_rows") %in% colnames(report$detail)))
})

test_that("compute_l2fc logs treatments that have no matching negative control", {
  suppressPackageStartupMessages(library(dplyr))
  source(testthat::test_path("..", "..", "scripts", "compute_l2fc", "compute_l2fc_functions.R"))
  out = tempfile()
  on.exit(unlink(out, recursive = TRUE))

  # Plate P2 has a treatment but no vehicle wells, so its treatment rows cannot get an l2fc
  norm = expand.grid(depmap_id = c("ACH-1", "ACH-2"), pcr_well = c("A01", "A02"),
                     pcr_plate = c("P1", "P2"), stringsAsFactors = FALSE) |>
    mutate(pert_type = ifelse(pcr_well == "A01" & pcr_plate == "P1", "ctl_vehicle", "trt_cp"),
           pert_name = ifelse(pert_type == "ctl_vehicle", "DMSO", "drug"), pert_plate = "PERT1",
           bio_rep = 1, n = 100, log2_normalized_n = 5, cb_name = NA)

  args = list(normalized_counts = norm, sig_cols = c("pert_name", "pert_plate"), ctrl_cols = "pcr_plate",
              cell_line_cols = "depmap_id")
  l2fc = suppressMessages(do.call(compute_l2fc, c(args, list(out = out))))
  expect_equal(nrow(l2fc), 2) # only the P1 treatment

  detail = build_removal_report(file.path(out, "removal_logs"))$detail
  expect_equal(nrow(detail), 2) # the two cell lines of the P2 treatment
  expect_setequal(detail$reason, "no_matching_negative_control")
  expect_setequal(detail$depmap_id, c("ACH-1", "ACH-2"))

  # Without `out` the function behaves as before and writes nothing
  unlink(out, recursive = TRUE)
  expect_equal(suppressMessages(do.call(compute_l2fc, args)), l2fc)
  expect_false(dir.exists(out))
})

test_that("the removal grid counts removed and kept points at both grains", {
  # 2 PCR plates x 2 wells, a cell set of 3 lines in 2 pools, plus a well without a cell set
  sample_meta = expand.grid(pcr_plate = c("P1", "P2"), pcr_well = c("A01", "A02"), stringsAsFactors = FALSE)
  sample_meta$pert_plate = "PERT1"
  sample_meta$cell_set = "CS1"
  sample_meta = rbind(sample_meta, data.frame(pcr_plate = "P1", pcr_well = "A03", pert_plate = "PERT1", cell_set = NA))
  cells = data.frame(cell_set = "CS1", pool_id = c("PA", "PA", "PB"),
                     depmap_id = c("ACH-1", "ACH-2", "ACH-3"), lua = c("L1", "L2", "L3"))

  log_row = function(..., level = NA) {
    row = list(..., level = level)
    row[setdiff(c("category", REMOVAL_KEY_COLS), names(row))] = NA
    as.data.frame(row)
  }
  logs = dplyr::bind_rows(
    # Listed out of pipeline order: the cell line removal also covers the well removed earlier
    log_row(module = "compute_l2fc", step = "plate_cell_qc_flags", reason = "nc_variability", category = "qc_flag",
            pert_plate = "PERT1", cell_set = "CS1", pool_id = "PA", depmap_id = "ACH-1", lua = "L1"),
    log_row(module = "well_metrics", step = "id_cols_qc_flags", reason = "well_reads", category = "qc_flag",
            pcr_plate = "P1", pcr_well = "A01", pert_plate = "PERT1", cell_set = "CS1"),
    log_row(module = "filter_counts", step = "skipped_wells", reason = "skipped_by_echo", category = "skipped_well",
            pcr_plate = "P2", pcr_well = "A02", pert_plate = "PERT1", cell_set = "CS1", pool_id = "PB"),
    # A blank cell set member, logged without a depmap_id as the only row of its step.
    # It must not be read as "the whole cell set".
    log_row(module = "create_cell_meta", step = "join_assay_pools", reason = "not_in_assay_pool",
            category = "technical", level = "cell_line", cell_set = "CS1"),
    # Not placed on the grid: reads, control barcodes and treatment level removals
    log_row(module = "collate_counts", step = "unknown_barcodes", reason = "unknown_barcode",
            category = "read_level", pcr_plate = "P1", pcr_well = "A02"),
    log_row(module = "compute_l2fc", step = "control_barcodes", reason = "control_barcode",
            category = "by_design", pcr_plate = "P1", pert_plate = "PERT1"),
    log_row(module = "bias_correction", step = "apply_bias_correction", reason = "non_finite", category = "technical",
            pert_plate = "PERT1", depmap_id = "ACH-3", lua = "L3", pert_id = "BRD-1"))

  grid = build_removal_grid(logs, sample_meta, cells)
  n = function(...) sum(dplyr::filter(grid, ...)$n_points)

  # Both grains hold every point: 4 wells x 3 lines
  expect_equal(n(grain == "cell_line_pcr_plate"), 12)
  expect_equal(n(grain == "pool_pcr_well"), 12)
  for (g in names(GRID_GRAINS)) {
    # The whole well, credited to well_metrics although ACH-1 was removed again later
    expect_equal(n(grain == g, reason == "well_reads"), 3)
    # ACH-1 in the three other wells
    expect_equal(n(grain == g, reason == "nc_variability"), 3)
    # Pool PB (one line) in one well
    expect_equal(n(grain == g, reason == "skipped_by_echo"), 1)
    expect_equal(n(grain == g, is.na(reason)), 5)
  }
  expect_setequal(na.omit(grid$module), c("well_metrics", "compute_l2fc", "filter_counts"))
  # ACH-1 is gone from both PCR plates, ACH-2 only from the flagged well
  expect_equal(n(grain == "cell_line_pcr_plate", depmap_id == "ACH-1", !is.na(reason)), 4)
  expect_equal(n(grain == "cell_line_pcr_plate", depmap_id == "ACH-2", !is.na(reason)), 1)
  expect_equal(n(grain == "pool_pcr_well", pcr_plate == "P1", pcr_well == "A01", pool_id == "PA", !is.na(reason)), 2)

  # Nothing removed: every point is kept
  kept = build_removal_grid(logs[0, ], sample_meta, cells)
  expect_equal(sum(kept$n_points), 24)
  expect_true(all(is.na(kept$reason)))
})

test_that("reasons are given the rule and threshold behind them", {
  rules = removal_rules(list(nc_variability_threshold = "1", error_rate_threshold = "0.05"))
  df = add_thresholds(data.frame(reason = c("error_rate|nc_variability", "not_in_assay_pool", NA, "well_reads")), rules)
  expect_equal(df$threshold[1], "error rate > 0.05; MAD of log2 normalized counts in negative controls > 1")
  expect_true(all(is.na(df$threshold[2:3])))
  # A threshold missing from qc_params is called out rather than left blank
  expect_match(df$threshold[4], "not in qc_params")
  expect_equal(nrow(add_thresholds(data.frame(reason = character()), rules)), 0)
})
