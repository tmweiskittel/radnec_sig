library(data.table)
library(DSS)
library(bsseq)

# -------------------------------------------------------------------------
# Setup
#
# Samples are independent within each compartment.
# Some patients contribute paired plasma/CSF, but compartments are modeled
# separately. No longitudinal specimens are included.
# -------------------------------------------------------------------------

input_dir <- "results/cfdna_validation"
output_dir <- file.path(input_dir, "differential_methylation")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

min_coverage <- 5L
prevalence_threshold <- 0.50
minimum_samples <- 2L
fdr_threshold <- 0.05

counts <- fread(
  file.path(input_dir, "cfdna_candidate_cpg_counts.tsv")
)

samples <- fread(
  file.path(input_dir, "cfdna_sample_manifest.tsv")
)

membership <- fread(
  file.path(input_dir, "tissue_candidate_membership.tsv")
)

stopifnot(
  !anyDuplicated(samples$sample),
  !anyDuplicated(
    counts,
    by = c("sample", "source_chr", "source_pos")
  ),
  all(counts$sample %in% samples$sample),
  all(
    counts$coverage ==
      counts$methylated_reads + counts$unmethylated_reads
  )
)

# Below-threshold observations are missing for testing, not unmethylated.
counts <- counts[
  is.finite(coverage) &
    coverage >= min_coverage &
    is.finite(methylated_reads)
]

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
# Fit each compartment and comparison separately
# -------------------------------------------------------------------------

for (compartment_name in c("CSF", "Plasma")) {

  for (i in seq_len(nrow(contrasts))) {

    contrast <- contrasts[i]

    analysis_name <- paste(
      tolower(compartment_name),
      contrast$comparison,
      sep = "_"
    )

    cat("\nAnalysis: ", analysis_name, "\n", sep = "")

    metadata <- samples[
      compartment == compartment_name &
        condition %in% c(contrast$group_1, contrast$group_2),
      .(sample, compartment, condition)
    ]

    setorder(metadata, condition, sample)

    group_sizes <- metadata[
      ,
      .(n_samples = .N),
      by = condition
    ]

    stopifnot(
      nrow(group_sizes) == 2L,
      all(group_sizes$n_samples >= minimum_samples)
    )

    dat <- counts[
      sample %in% metadata$sample,
      .(
        sample,
        source_chr,
        source_pos,
        methylated_reads,
        coverage
      )
    ]

    dat[
      metadata,
      condition := i.condition,
      on = "sample"
    ]

    # ---------------------------------------------------------------------
    # Require sufficient coverage independently in both groups
    # ---------------------------------------------------------------------

    prevalence <- dat[
      ,
      .(n_samples_covered = uniqueN(sample)),
      by = .(source_chr, source_pos, condition)
    ]

    prevalence <- merge(
      prevalence,
      group_sizes,
      by = "condition"
    )

    prevalence[
      ,
      passes := n_samples_covered >= minimum_samples &
        n_samples_covered / n_samples >= prevalence_threshold
    ]

    eligible <- prevalence[
      passes == TRUE,
      .(n_groups_passing = uniqueN(condition)),
      by = .(source_chr, source_pos)
    ][
      n_groups_passing == 2L,
      .(source_chr, source_pos)
    ]

    setorder(eligible, source_chr, source_pos)

    if (nrow(eligible) == 0L) {
      stop("No eligible candidate CpGs for: ", analysis_name)
    }

    fwrite(
      eligible,
      file.path(output_dir, paste0(analysis_name, "_eligible_cpgs.tsv")),
      sep = "\t"
    )

    fwrite(
      metadata,
      file.path(output_dir, paste0(analysis_name, "_samples.tsv")),
      sep = "\t"
    )

    dat <- dat[
      eligible,
      on = .(source_chr, source_pos),
      nomatch = 0L
    ]

    # ---------------------------------------------------------------------
    # Construct aligned count matrices
    #
    # Missing observations have M=0 and Cov=0, meaning no information.
    # They do not represent measured zero methylation.
    # ---------------------------------------------------------------------

    eligible[, locus_index := .I]

    dat[
      eligible,
      locus_index := i.locus_index,
      on = .(source_chr, source_pos)
    ]

    dat[
      ,
      sample_index := match(sample, metadata$sample)
    ]

    stopifnot(
      !anyNA(dat$locus_index),
      !anyNA(dat$sample_index)
    )

    methylated_matrix <- matrix(
      0,
      nrow = nrow(eligible),
      ncol = nrow(metadata),
      dimnames = list(NULL, metadata$sample)
    )

    coverage_matrix <- methylated_matrix

    matrix_indices <- cbind(
      dat$locus_index,
      dat$sample_index
    )

    methylated_matrix[matrix_indices] <- dat$methylated_reads
    coverage_matrix[matrix_indices] <- dat$coverage

    bs <- bsseq::BSseq(
      chr = eligible$source_chr,
      pos = eligible$source_pos,
      M = methylated_matrix,
      Cov = coverage_matrix,
      sampleNames = metadata$sample
    )

    # ---------------------------------------------------------------------
    # Unsmoothed candidate-locus testing
    # ---------------------------------------------------------------------

    group_1_indices <- which(
      metadata$condition == contrast$group_1
    )

    group_2_indices <- which(
      metadata$condition == contrast$group_2
    )

    result <- as.data.table(
      DSS::DMLtest(
        bs,
        group1 = group_1_indices,
        group2 = group_2_indices,
        smoothing = FALSE,
        equal.disp = FALSE
      )
    )

    stopifnot(
      all(
        c("chr", "pos", "mu1", "mu2", "diff", "stat", "pval") %in%
          names(result)
      )
    )

    # Recompute and label the candidate-family adjustment explicitly.
    # This is not a genome-wide q-value.
    valid <- is.finite(result$pval) &
      result$pval >= 0 &
      result$pval <= 1

    result[, targeted_fdr := NA_real_]

    result[
      which(valid),
      targeted_fdr := p.adjust(pval, method = "BH")
    ]

    result[
      ,
      `:=`(
        compartment = compartment_name,
        comparison = contrast$comparison,
        group_1 = contrast$group_1,
        group_2 = contrast$group_2,
        group_1_methylation_pct = 100 * mu1,
        group_2_methylation_pct = 100 * mu2,
        difference_percentage_points = 100 * diff,
        significant = !is.na(targeted_fdr) &
          targeted_fdr < fdr_threshold
      )
    ]

    # ---------------------------------------------------------------------
    # Add actual numbers of covered samples at each tested locus
    # ---------------------------------------------------------------------

    coverage_1 <- dat[
      condition == contrast$group_1,
      .(n_covered_group_1 = uniqueN(sample)),
      by = .(source_chr, source_pos)
    ]

    coverage_2 <- dat[
      condition == contrast$group_2,
      .(n_covered_group_2 = uniqueN(sample)),
      by = .(source_chr, source_pos)
    ]

    coverage_by_locus <- merge(
      coverage_1,
      coverage_2,
      by = c("source_chr", "source_pos")
    )

    result <- merge(
      result,
      coverage_by_locus,
      by.x = c("chr", "pos"),
      by.y = c("source_chr", "source_pos"),
      all.x = TRUE,
      sort = FALSE
    )

    setorder(result, targeted_fdr, pval)

    fwrite(
      result,
      file.path(output_dir, paste0(analysis_name, "_results.tsv")),
      sep = "\t",
      na = "NA"
    )

    # Preserve tissue discovery memberships without retesting each membership.
    # A locus may occupy several rows in this annotation table.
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
    # Summary: count each CpG once, not once per discovery membership
    # ---------------------------------------------------------------------

    summary_row <- data.table(
      compartment = compartment_name,
      comparison = contrast$comparison,
      group_1 = contrast$group_1,
      n_group_1 = length(group_1_indices),
      group_2 = contrast$group_2,
      n_group_2 = length(group_2_indices),
      n_eligible_cpgs = nrow(eligible),
      n_valid_tests = sum(valid),
      n_targeted_fdr_05 = sum(result$significant),
      n_higher_in_group_1 = sum(
        result$significant & result$diff > 0,
        na.rm = TRUE
      ),
      n_lower_in_group_1 = sum(
        result$significant & result$diff < 0,
        na.rm = TRUE
      ),
      n_targeted_fdr_05_delta_10 = sum(
        result$significant & abs(result$diff) >= 0.10,
        na.rm = TRUE
      )
    )

    summaries[[length(summaries) + 1L]] <- summary_row

    # Save progress after each completed comparison.
    fwrite(
      rbindlist(summaries),
      file.path(output_dir, "summary.tsv"),
      sep = "\t"
    )

    print(summary_row)

    rm(
      bs,
      methylated_matrix,
      coverage_matrix,
      dat,
      result,
      annotated
    )

    gc()
  }
}

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "sessionInfo.txt")
)

cat("\nAll six cfDNA candidate comparisons complete.\n")
