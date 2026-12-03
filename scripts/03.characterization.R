library(data.table)

# Run after 02.comparisonmeta.R, from the repository root.
# Only the categorical-cohort union is characterized; no full-cohort metrics.
output_dir <- "results/methylation_qc"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
thresholds <- c(0.25, 0.50, 0.75, 0.90)
cohort_names <- c("diagnosis", "necrosis_type", "high_necrosis")

expected_groups <- list(
  diagnosis = c("Radiation necrosis", "Recurrent tumor"),
  necrosis_type = c("Radiation necrosis", "Pseudopalisading necrosis", "Neither"),
  high_necrosis = c("Radiation necrosis", "Pseudopalisading necrosis", "Neither")
)
included_diagnoses <- c(
  "GBM classic", "GBM giant cell", "Gliosarcoma", "Radiation necrosis"
)

# Fail rather than silently using obsolete filenames or grouping columns.
cohorts <- setNames(vector("list", length(cohort_names)), cohort_names)
for (cohort_name in cohort_names) {
  filename <- file.path(
    "results/comparisons", paste0(cohort_name, "_analysis_metadata.tsv")
  )
  if (!file.exists(filename)) {
    stop("Run scripts/02.comparisonmeta.R first. Missing file: ", filename)
  }
  dat <- fread(file = filename, na.strings = c("", "NA"))
  required <- c(
    "id", "patID", "surgery", "category", "WHO2016_classification", "group"
  )
  stopifnot(
    all(required %in% names(dat)), nrow(dat) > 0L,
    !anyNA(dat$id), !anyNA(dat$patID), !anyNA(dat$group),
    !anyDuplicated(dat$id),
    all(dat$surgery == 2), all(dat$category == "GBMatch"),
    all(dat$WHO2016_classification %in% included_diagnoses),
    setequal(unique(dat$group), expected_groups[[cohort_name]])
  )
  cohorts[[cohort_name]] <- dat[, .(id, patID, group)]
}
analysis_ids <- unique(unlist(lapply(cohorts, function(x) x$id), use.names = FALSE))

# Load in a separate environment and immediately discard unneeded samples/columns.
rrbs_env <- new.env()
load("data/klughammer/rrbsCg.RData", envir = rrbs_env)
stopifnot(
  exists("ret", envir = rrbs_env, inherits = FALSE),
  is.data.table(rrbs_env$ret),
  all(c("id", "chr", "start", "hitCount", "readCount", "methyl") %in%
        names(rrbs_env$ret))
)
rrbs <- rrbs_env$ret[
  id %in% analysis_ids, .(id, chr, start, hitCount, readCount, methyl)
]
rm(rrbs_env)
gc()

sample_match <- data.table(id = analysis_ids)
sample_match[, in_rrbs := id %in% unique(rrbs$id)]
fwrite(sample_match, file.path(output_dir, "sample_matching.tsv"), sep = "\t")
if (any(!sample_match$in_rrbs)) {
  print(sample_match[in_rrbs == FALSE])
  stop("Analysis samples are missing from RRBS; see sample_matching.tsv.")
}
stopifnot(
  !anyNA(rrbs), all(rrbs$readCount >= 10L),
  all(rrbs$hitCount >= 0L), all(rrbs$hitCount <= rrbs$readCount),
  all(is.finite(rrbs$methyl)),
  all(rrbs$methyl >= 0 & rrbs$methyl <= 1)
)
if (anyDuplicated(rrbs, by = c("id", "chr", "start"))) {
  stop("Duplicate sample/CpG records would inflate coverage; resolve first.")
}

# Supplied methylation is rounded; counts remain the analysis input.
max_difference <- rrbs[, max(abs(methyl - hitCount / readCount))]
fwrite(
  data.table(max_absolute_methylation_difference = max_difference),
  file.path(output_dir, "methylation_calculation_check.tsv"), sep = "\t"
)
cat("\nMaximum methylation rounding difference: ", max_difference, "\n", sep = "")
cat(
  "Analysis-sample RRBS rows: ", format(nrow(rrbs), big.mark = ","),
  "\nAnalysis samples: ", uniqueN(rrbs$id), "\n", sep = ""
)
rrbs[, methyl := NULL]

sample_coverage <- rrbs[
  , .(
    n_cpg = .N,
    median_read_count = median(readCount),
    mean_read_count = mean(readCount),
    min_read_count = min(readCount),
    max_read_count = max(readCount)
  ), by = id
]

# Overall overlap refers only to the union of current categorical cohorts.
cpg_overlap <- rrbs[, .(n_samples = uniqueN(id)), by = .(chr, start)]
fwrite(
  cpg_overlap[, .(n_cpg = .N), by = n_samples][order(n_samples)],
  file.path(output_dir, "analysis_union_cpg_overlap.tsv"), sep = "\t"
)
cat("\nUnique CpGs in analysis-sample union: ", nrow(cpg_overlap), "\n", sep = "")
rm(cpg_overlap)
gc()

# Large RRBS subsets are handled sequentially, not retained for every cohort.
coverage_summaries <- list()
prevalence_summaries <- list()
joint_summaries <- list()
required_summaries <- list()

for (cohort_name in cohort_names) {
  cat("\nCohort: ", cohort_name, "\n", sep = "")
  metadata <- cohorts[[cohort_name]]
  group_sizes <- metadata[, .(group_n = uniqueN(id)), by = group]

  covered <- merge(metadata, sample_coverage, by = "id", all.x = TRUE)
  stopifnot(!anyNA(covered$n_cpg))
  setorder(covered, n_cpg)
  fwrite(
    covered, file.path(output_dir, paste0(cohort_name, "_sample_coverage.tsv")),
    sep = "\t"
  )
  summary_dat <- covered[
    , .(
      n_samples = .N, n_patients = uniqueN(patID),
      min_cpg = min(n_cpg), q1_cpg = as.numeric(quantile(n_cpg, 0.25)),
      median_cpg = as.numeric(median(n_cpg)), q3_cpg = as.numeric(quantile(n_cpg, 0.75)),
      max_cpg = max(n_cpg)
    ), by = group
  ]
  summary_dat[, cohort := cohort_name]
  coverage_summaries[[cohort_name]] <- summary_dat
  print(summary_dat)
  cat("\nLowest-coverage samples:\n")
  print(head(covered, 20L))

  if (cohort_name == "diagnosis") {
    fwrite(
      covered[group == "Radiation necrosis"],
      file.path(output_dir, "radnec_diagnosis_sample_coverage.tsv"), sep = "\t"
    )
  }

  dat <- rrbs[id %in% metadata$id, .(id, chr, start)]
  dat[metadata, group := i.group, on = "id"]
  prevalence <- dat[, .(n_samples = uniqueN(id)), by = .(chr, start, group)]
  rm(dat)
  prevalence <- merge(prevalence, group_sizes, by = "group")
  prevalence[, proportion := n_samples / group_n]

  # Count CpGs meeting each threshold within individual groups.
  per_group <- rbindlist(lapply(thresholds, function(cutoff) {
    prevalence[
      , .(threshold = cutoff, n_cpg = sum(proportion >= cutoff)), by = group
    ]
  }))
  per_group[, cohort := cohort_name]
  prevalence_summaries[[cohort_name]] <- per_group

  # Joint prevalence requires the threshold in EVERY group, matching script 04.
  # Explicit nrow() preserves zero counts when no CpGs pass a threshold.
  joint <- rbindlist(lapply(thresholds, function(cutoff) {
    passing <- prevalence[
      proportion >= cutoff,
      .(n_groups = uniqueN(group)), by = .(chr, start)
    ]
    eligible <- passing[n_groups == nrow(group_sizes), .(chr, start)]
    if (cutoff == 0.50) {
      setorder(eligible, chr, start)
      fwrite(
        eligible,
        file.path(output_dir, paste0(cohort_name, "_eligible_cpgs_50pct.tsv")),
        sep = "\t"
      )
    }
    data.table(threshold = cutoff, n_cpg = nrow(eligible))
  }))
  joint[, cohort := cohort_name]
  joint_summaries[[cohort_name]] <- joint
  cat("\nJoint prevalence across all groups:\n")
  print(joint)

  required <- rbindlist(lapply(thresholds, function(cutoff) {
    result <- copy(group_sizes)
    result[, `:=`(threshold = cutoff, min_samples = ceiling(cutoff * group_n))]
    result
  }))
  required[, cohort := cohort_name]
  required_summaries[[cohort_name]] <- required
  rm(prevalence)
  gc()
}

fwrite(
  rbindlist(coverage_summaries),
  file.path(output_dir, "coverage_summary.tsv"), sep = "\t"
)
fwrite(
  rbindlist(prevalence_summaries),
  file.path(output_dir, "cpg_prevalence_by_group.tsv"), sep = "\t"
)
fwrite(
  rbindlist(joint_summaries),
  file.path(output_dir, "joint_cpg_prevalence.tsv"), sep = "\t"
)
fwrite(
  rbindlist(required_summaries),
  file.path(output_dir, "required_samples.tsv"), sep = "\t"
)
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
cat("\nCharacterization complete for all three categorical cohorts.\n")
