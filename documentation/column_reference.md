# Sushi file column reference

This document describes the columns contained in the input and output files of **sushi**, the PRISM sequencing data processing pipeline. It covers the files as they are named when downloaded from the PRISM Portal downloads page (the tables displayed *in* the portal use column names reformatted for readability).

Files are listed in pipeline order. Three of these files (`CB_meta`, `cell_set_and_pool_meta`, `filtered_counts`) are used internally during processing and are not part of the standard collaborator download; they are described here for completeness and for collaborators running the pipeline on their own data (see [Running sushi on your own data](running_sushi.md)).

Datatypes for every column are defined in [`sushilib/sushi_io/schema.yml`](../sushilib/sushi_io/schema.yml), which the pipeline uses for validation and type conversion when reading files.

## Common columns

These columns appear in most sushi files and are defined once here.

| Column | Definition |
|---|---|
| `pcr_plate` | String describing which PCR plate the sample is from |
| `pcr_well` | String describing which well on the PCR plate the sample is from; the letter is the row and the digits are the column of the plate |
| `project_code` | Name of the screen |
| `parent_screen` | Name of the top level screen |
| `pert_plate` | Virtual concept of the experiment plate mapping created by the wet lab team |
| `x_project_id` | String describing whether the compound is a control, experimental validation, or a collaborator's compound. If from a collaborator, also includes the collaborator name |
| `replicate_plate` | String in the form of "X" followed by an integer (e.g. X1, X2). Two PCR plates that differ only in this column contain biological replicates of each other |
| `pert_id` | PRC identification code of the compound tested |
| `pert_name` | Name of the compound tested |
| `pert_dose` | Dose of the compound |
| `pert_dose_unit` | Unit of the compound dose |
| `pert2_id` | Present in CPS (combination screen) outputs. PRC identification code of the second compound in the combination |
| `pert2_name` | Present in CPS outputs. Name of the second compound in the combination |
| `pert2_dose` | Present in CPS outputs. Dose of the second compound in the combination |
| `pert2_dose_unit` | Present in CPS outputs. Unit of the second compound dose |
| `is_combination` | Present in CPS outputs. Boolean indicating whether an entry is a combination or a single agent |
| `pert_vehicle` | String describing the medium the compound is dissolved in |
| `pert_type` | String noting whether the well contains a negative control (`ctl_vehicle`), positive control (`trt_poscon`), or a compound perturbation (`trt_cp`) |
| `day` | Integer marking the day of the experiment on which the cells were lysed |
| `bio_rep` | Integer of the experimental biological replicate |
| `tech_rep` | Integer of the experimental technical replicate (PCR replicate) |
| `cell_set` | String identifying the grouping of cell lines in a PCR plate; often a collection of cell line pools |
| `pool_id` | String identifying the PRISM pool the cell line belongs to |
| `depmap_id` | String identifier for each cell line. NA if the count refers to a control barcode |
| `lua` | String identifying the PRISM barcode in the cell line |
| `growth_condition` | String indicating the cell line growth condition |

## portal_cell_line_info

Cell line annotations provided with portal downloads.

| Column | Definition |
|---|---|
| `depmap_id` | String identifier for each cell line |
| `lua` | String identifying the PRISM barcode in the cell line |
| `depmap_code` | Shortened string linked to the DepMap ID |
| `cell_line` | String name of the cell line, not reformatted |
| `cell_iname` | String name of the cell line, formatted to remove whitespace and enforce capitalization |
| `pool_id` | String identifying the PRISM pool that this cell line belongs to |
| `cell_set` | The name of the PRISM cell set that this cell line is a part of |
| `growth_pattern` | How this cell line grows in culture, generally either adherent or suspension |
| `cell_lineage` | Cell line lineage |
| `primary_disease` | Disease from which this line was established |
| `subtype` | Subtype of disease from which this line was established |
| `cell_line_notes` | Notes regarding this particular cell line |

## CB_meta

Control barcode metadata. Used by `collate_counts`, `filter_counts`, and `normalize` to identify the spiked-in control barcodes and their known doses.

| Column | Definition |
|---|---|
| `forward_read_barcode` | DNA sequence of the control barcode |
| `cb_name` | String name of the control barcode. NA if the count refers to a cell line |
| `cb_log2_dose` | Log2 of the known dose of the control barcode |
| `cb_ladder` | String name of the control barcode ladder |
| `cb_log10_dose` | Log10 of the known dose of the control barcode. If this is the only dose column present, the pipeline calculates the log2 dose from it |

## cell_set_and_pool_meta

Maps every cell line to its cell set and pool. Used by `filter_counts` to determine which cell lines are expected in each well.

| Column | Definition |
|---|---|
| `cell_set` | String identifying the grouping of cell lines in a PCR plate; often a collection of cell line pools |
| `depmap_id` | String identifier for each cell line. NA if the entry refers to a control barcode |
| `pool_id` | String identifying the PRISM pool the cell line belongs to |
| `lua` | String identifying the PRISM barcode in the cell line |
| `growth_condition` | String indicating the cell line growth condition |

## filtered_counts

Output of `filter_counts`: raw counts restricted to the barcodes expected in each well.

All of the [common columns](#common-columns), plus:

| Column | Definition |
|---|---|
| `cb_ladder` | String name of the control barcode ladder |
| `cb_name` | String name of the control barcode. NA if the count refers to a cell line |
| `cb_log2_dose` | Log2 of the known dose of the control barcode |
| `n` | Integer of the raw count |

## normalized_counts

Output of `normalize`: counts scaled using the spiked-in control barcodes.

All of the columns in [filtered_counts](#filtered_counts), plus:

| Column | Definition |
|---|---|
| `cb_intercept` | Intercept obtained from the normalization procedure. Adding this to the log2 raw counts normalizes the counts |
| `log2_normalized_n` | Log2 of the normalized count of the corresponding cell line or control barcode |
| `log2_pseudovalue` | Log2 of a pseudocount added to normalized values to avoid infinite values following log transformations |

## l2fc

Output of `compute_l2fc`: log2 fold changes per cell line, treatment condition, and biological replicate.

The [common columns](#common-columns) (minus `pcr_well` and `tech_rep`, which are collapsed over), plus:

| Column | Definition |
|---|---|
| `num_ctrl_bio_reps` | Number of biological replicates of the negative control used in this log2 fold change calculation |
| `mean_normalized_n` | Mean of the normalized counts of a biological replicate of a cell line across technical replicates |
| `control_median_normalized_n` | Median of the normalized counts of the negative controls |
| `negcon_log2_norm_n` | Log2 transformed value of `control_median_normalized_n` |
| `l2fc` | Log2 fold change of a cell line across technical replicates with respect to the median normalized counts of the negative controls |
| `l2fc_uncorrected` | Present if bias correction is applied. Log2 fold change value before the bias correction transformation |

## collapsed_l2fc

Output of `collapse_replicates`: one value per cell line and treatment condition.

The [common columns](#common-columns) (minus plate/well/replicate columns, which are collapsed over), plus:

| Column | Definition |
|---|---|
| `median_l2fc` | Median log2 fold change of a cell line across biological replicates |
| `median_l2fc_uncorrected` | Present if bias correction is applied. Median log2 fold change from uncorrected values of a cell line across biological replicates |
| `num_bio_reps` | Number of biological replicates of the cell line at this treatment condition used in the median l2fc calculation |

## drc_table

Output of the `dose_response` module: dose-response curve fits per cell line and treatment.

The [common columns](#common-columns) (dose columns are summarized by `minimum_dose`/`maximum_dose`), plus:

| Column | Definition |
|---|---|
| `fit_name` | String describing how the dose-response curve was fitted: `dr4pl_initL_constrained`, `dr4pl_initL_unconstrained`, `dr4pl_initMan_constrained_optNM`, `drc_drm_constrained`, `drc_drm_unconstrained` |
| `lower_limit` | Bottom limit of the cell line's response to the treatment |
| `upper_limit` | Upper limit of the cell line's response to the treatment |
| `slope` | Slope at the inflection point of the dose-response curve |
| `inflection` | Dose at which the inflection happens |
| `mse` | Mean squared error of the fit |
| `mad` | Median absolute deviation |
| `frac_var_explained` | Fraction of variance explained by the model |
| `successful_fit` | Whether the dose response curve was fit successfully for the cell line for the treatment |
| `auc_riemann` | Area under the curve calculated using the Riemann sum of measured viabilities, without fitting |
| `minimum_dose` | Minimum dose of the corresponding treatment |
| `maximum_dose` | Maximum dose of the corresponding treatment |
| `auc` | Area under the curve calculated by integrating the fitted curve |
| `log2_auc` | Log2 of the curve-based AUC |
| `log2_ic50` | Log2 of the drug concentration needed to inhibit the cell line by 50% |
| `ic50` | Half maximal inhibitory concentration calculated from the dose response curve |

## univariate_biomarkers

Output of the `biomarker` module (univariate analysis).

The [common columns](#common-columns), plus:

| Column | Definition |
|---|---|
| `feature_set` | DepMap omics dataset the feature belongs to |
| `feature` | Which feature (gene, drug, protein, etc.) was tested for the corresponding row |
| `correlation_coef` | Correlation coefficient |
| `p_val` | P-value of the correlation coefficient |
| `q_val` | Q-value; Benjamini-Hochberg corrected p-value |
| `n` | Number of cell lines used in the model for the corresponding treatment condition |
| `rank` | Importance ranking of the feature |
| `var.x` | Variance of the feature |
| `regression_coef` | Regression coefficient. For binary features, this is the effect size, or difference in means of the two groups |
| `ns` | Stability score; the minimum number of points that would need to be replaced to change the sign of the correlation coefficient |

## multivariate_biomarkers

Output of the `biomarker` module (multivariate random forest analysis).

The [common columns](#common-columns), plus:

| Column | Definition |
|---|---|
| `feature` | Name of the feature used by the random forest |
| `RF.imp.mean` | Mean feature importance in the random forest model |
| `RF.imp.sd` | Standard deviation of the feature importance |
| `RF.imp.stability` | Fraction of cross-validation folds in which the feature is selected |
| `MSE` | Mean squared error |
| `MSE.se` | Standard error of the MSE |
| `R2` | R² of the model |
| `PearsonScore` | Pearson score of the model |
| `model` | Identifier for the different random forest models, based on the sets of DepMap feature types used as predictors |
| `rank` | Feature rank |
