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
