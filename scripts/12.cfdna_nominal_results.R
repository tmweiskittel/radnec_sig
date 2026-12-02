library(data.table)

# -------------------------------------------------------------------------
# Reclassify existing cfDNA DSS results using unadjusted P <0.05
#
# No models are refitted.
# No multiple-testing correction is applied.
# Original FDR-based outputs remain unchanged.
# -------------------------------------------------------------------------

input_dir <- "results/cfdna_validation/differential_methylation"
output_dir <- file.path(input_dir, "nominal_pvalue")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

pvalue_threshold <- 0.05
difference_threshold <- 0.10

membership <- fread(
  "results/cfdna_validation/tissue_candidate_membership.tsv"
)

contrasts <- data.table(
  comparison = c(
    "rn_vs_recurrent",
    "rn_vs_primary",
    "recurrent_vs_primary"
  ),
  group_1 = c(
    "Radionecrosis",
    "Radionecrosis",
    "Recurrent GBM"
  ),
  group_2 = c(
    "Recurrent GBM",
    "Primary GBM",
    "Primary GBM"
  )
)

summaries <- list()

# -------------------------------------------------------------------------
# Process all six existing comparisons
# -------------------------------------------------------------------------

for (compartment_name in c("CSF", "Plasma")) {

  for (i in seq_len(nrow(contrasts))) {

    contrast <- contrasts[i]

    analysis_name <- paste(
      tolower(compartment_name),
      contrast$comparison,
      sep = "_"
    )

    result_file <- file.path(
      input_dir,
      paste0(analysis_name, "_results.tsv")
    )

    sample_file <- file.path(
      input_dir,
      paste0(analysis_name, "_samples.tsv")
    )

    if (!file.exists(result_file) || !file.exists(sample_file)) {
      stop("Missing results or sample metadata for: ", analysis_name)
    }

    result <- fread(result_file)
    metadata <- fread(sample_file)

    stopifnot(
      all(c("chr", "pos", "pval", "diff") %in% names(result)),
      all(c("sample", "condition") %in% names(metadata)),
      !anyDuplicated(result, by = c("chr", "pos")),
      !anyDuplicated(metadata$sample)
    )

    # Remove previous adjustment and significance columns to avoid mixing
    # nominal findings with FDR-controlled findings.
    remove_columns <- intersect(
      c("fdr", "fdrs", "targeted_fdr", "significant"),
      names(result)
    )

    if (length(remove_columns) > 0L) {
      result[, (remove_columns) := NULL]
    }

    result[
      ,
      `:=`(
        valid_test = is.finite(pval) &
          pval >= 0 &
          pval <= 1,

        nominal_p_05 = is.finite(pval) &
          pval >= 0 &
          pval < pvalue_threshold
      )
    ]

    result[
      ,
      nominal_p_05_delta_10 :=
        nominal_p_05 &
        is.finite(diff) &
        abs(diff) >= difference_threshold
    ]

    setorder(result, pval)

    # ---------------------------------------------------------------------
    # Save all results and nominally significant subsets
    # ---------------------------------------------------------------------

    fwrite(
      result,
      file.path(
        output_dir,
        paste0(analysis_name, "_results.tsv")
      ),
      sep = "\t",
      na = "NA"
    )

    fwrite(
      result[nominal_p_05 == TRUE],
      file.path(
        output_dir,
        paste0(analysis_name, "_p05.tsv")
      ),
      sep = "\t",
      na = "NA"
    )

    fwrite(
      result[nominal_p_05_delta_10 == TRUE],
      file.path(
        output_dir,
        paste0(analysis_name, "_p05_delta10.tsv")
      ),
      sep = "\t",
      na = "NA"
    )

    # A CpG can belong to several tissue-discovery analyses.
    annotated <- merge(
      result,
      membership,
      by.x = c("chr", "pos"),
      by.y = c("source_chr", "source_pos"),
      all.x = TRUE,
      sort = FALSE
    )

    fwrite(
      annotated,
      file.path(
        output_dir,
        paste0(analysis_name, "_with_tissue_membership.tsv")
      ),
      sep = "\t",
      na = "NA"
    )

    # ---------------------------------------------------------------------
    # Count each CpG once, independent of discovery-set membership
    # ---------------------------------------------------------------------

    summary_row <- data.table(
      compartment = compartment_name,
      comparison = contrast$comparison,
      group_1 = contrast$group_1,
      n_group_1 = sum(metadata$condition == contrast$group_1),
      group_2 = contrast$group_2,
      n_group_2 = sum(metadata$condition == contrast$group_2),
      n_valid_tests = sum(result$valid_test),
      n_nominal_p_05 = sum(result$nominal_p_05),
      n_higher_in_group_1 = sum(
        result$nominal_p_05 & result$diff > 0,
        na.rm = TRUE
      ),
      n_lower_in_group_1 = sum(
        result$nominal_p_05 & result$diff < 0,
        na.rm = TRUE
      ),
      n_nominal_p_05_delta_10 = sum(
        result$nominal_p_05_delta_10
      )
    )

    summaries[[length(summaries) + 1L]] <- summary_row
  }
}

summary_table <- rbindlist(summaries)

fwrite(
  summary_table,
  file.path(output_dir, "summary.tsv"),
  sep = "\t"
)

print(summary_table)

cat(
  "\nNominal P-value summaries complete.",
  "\nNo multiple-testing correction was applied.",
  "\nOriginal FDR-based results were preserved.\n"
)
