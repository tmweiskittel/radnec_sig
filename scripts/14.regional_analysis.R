library(data.table)
library(limma)

# Run from the radnec_sig repository root.
# Optional argument: tiles_5kb OR promoters. No argument runs both sequentially.
# Response: authors' supplied mean-CpG methylation (0-1), not pooled read fraction.
# Unweighted sample-level linear models, moderated by limma (trend=TRUE).
# No additional depth or minimum-CpG filter; unavailable measurements remain NA.

args <- commandArgs(trailingOnly = TRUE)
inputs <- c(
  tiles_5kb = "data/klughammer/rrbsTiled5ksub.RData",
  promoters = "data/klughammer/rrbsProm1kb_geneNames.RData"
)
if (length(args) > 1L || (length(args) == 1L && !args %in% names(inputs))) {
  stop("Usage: Rscript scripts/14.regional_analysis.R [tiles_5kb|promoters]")
}
if (length(args) == 1L) inputs <- inputs[args]
prevalence_threshold <- 0.50
output_root <- "results/regional"
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# First recurrence and pathology definitions shared by all analyses
# -------------------------------------------------------------------------
metadata <- fread(
  "meta/GBMatch_sampleAnnotation (1).tsv", na.strings = c("", "NA")
)[
  surgery == 2 & category == "GBMatch" &
    WHO2016_classification %in% c(
      "GBM classic", "GBM giant cell", "Gliosarcoma", "Radiation necrosis"
    )
]
stopifnot(
  nrow(metadata) > 0L, !anyNA(metadata$id), !anyNA(metadata$patID),
  !anyDuplicated(metadata$id), is.numeric(metadata[["Relative share necrosis"]])
)
if (anyDuplicated(metadata$patID)) {
  stop("Repeated patients within first recurrence require a different model.")
}
metadata[, `:=`(
  radnec = fcase(
    `Radiation necrosis` == "Present", TRUE,
    `Radiation necrosis` == "Absent", FALSE, default = NA
  ),
  pseudopalisading = fcase(
    `Pseudopalisading necrosis` %in% c("Present", "Abundant"), TRUE,
    `Pseudopalisading necrosis` == "Absent", FALSE, default = NA
  )
)]
metadata[, necrosis_class := fcase(
  radnec & !pseudopalisading, "Radiation necrosis",
  !radnec & pseudopalisading, "Pseudopalisading necrosis",
  !radnec & !pseudopalisading, "Neither",
  radnec & pseudopalisading, "Both", default = NA_character_
)]

# Categorical cohorts: the 5% threshold applies only to positive groups.
diagnosis <- copy(metadata)
diagnosis[, group := fcase(
  WHO2016_classification == "Radiation necrosis", "Radiation necrosis",
  WHO2016_classification != "Radiation necrosis" & !radnec,
  "Recurrent tumor", default = NA_character_
)]
diagnosis <- diagnosis[!is.na(group)]
necrosis_type <- copy(metadata[
  necrosis_class %in% c("Radiation necrosis", "Pseudopalisading necrosis", "Neither")
])
necrosis_type[, group := necrosis_class]
high_necrosis <- copy(necrosis_type[
  group == "Neither" |
    (is.finite(`Relative share necrosis`) & `Relative share necrosis` >= 0.05)
])
categorical <- list(
  diagnosis = diagnosis, necrosis_type = necrosis_type,
  high_necrosis = high_necrosis
)

# Continuous cohorts preserve actual measured zeros regardless of flags.
measured <- copy(metadata[is.finite(`Relative share necrosis`)])
stopifnot(all(measured[["Relative share necrosis"]] >= 0),
          all(measured[["Relative share necrosis"]] <= 1))
measured[, necrosis_per_10pct := 10 * `Relative share necrosis`]
continuous <- list(
  rn_exclusive_with_zeros = copy(measured[
    necrosis_per_10pct == 0 | necrosis_class == "Radiation necrosis"
  ]),
  pseudopalisading_exclusive_with_zeros = copy(measured[
    necrosis_per_10pct == 0 | necrosis_class == "Pseudopalisading necrosis"
  ]),
  combined_measured_necrosis = copy(measured)
)
for (nm in names(continuous)) {
  stopifnot(all(measured[necrosis_per_10pct == 0, id] %in% continuous[[nm]]$id))
}

# Metadata snapshots and one consolidated counts file.
cohort_dir <- file.path(output_root, "cohorts")
dir.create(cohort_dir, recursive = TRUE, showWarnings = FALSE)
cohort_counts <- list()
for (nm in names(categorical)) {
  dat <- categorical[[nm]]
  fwrite(dat, file.path(cohort_dir, paste0(nm, ".tsv")), sep = "\t")
  cnt <- dat[, .(n_samples = .N, n_patients = uniqueN(patID)), by = group]
  cnt[, analysis := nm]
  cohort_counts[[nm]] <- cnt
}
for (nm in names(continuous)) {
  dat <- continuous[[nm]]
  fwrite(dat, file.path(cohort_dir, paste0(nm, ".tsv")), sep = "\t")
  cohort_counts[[nm]] <- data.table(
    analysis = nm, group = "All model specimens", n_samples = nrow(dat),
    n_patients = uniqueN(dat$patID),
    n_measured_zeros = sum(dat$necrosis_per_10pct == 0)
  )
}
fwrite(rbindlist(cohort_counts, fill = TRUE),
       file.path(output_root, "sample_counts.tsv"), sep = "\t")

contrasts <- data.table(
  cohort = c("diagnosis", rep("necrosis_type", 3), rep("high_necrosis", 3)),
  analysis = c(
    "radnec_diagnosis_vs_recurrent", "radnec_vs_neither",
    "radnec_vs_pseudopalisading", "pseudopalisading_vs_neither",
    "high_necrosis_radnec_vs_neither",
    "high_necrosis_radnec_vs_pseudopalisading",
    "high_necrosis_pseudopalisading_vs_neither"
  ),
  group_1 = c(
    "Radiation necrosis", "Radiation necrosis", "Radiation necrosis",
    "Pseudopalisading necrosis", "Radiation necrosis", "Radiation necrosis",
    "Pseudopalisading necrosis"
  ),
  group_2 = c(
    "Recurrent tumor", "Neither", "Pseudopalisading necrosis", "Neither",
    "Neither", "Pseudopalisading necrosis", "Neither"
  )
)

# -------------------------------------------------------------------------
# Build one sample-level matrix at a time; no full-cohort matrix is built.
# -------------------------------------------------------------------------
make_matrix <- function(dat, sample_ids, region_ids) {
  m <- matrix(NA_real_, nrow = length(region_ids), ncol = length(sample_ids),
              dimnames = list(as.character(region_ids), sample_ids))
  m[cbind(match(dat$regionID, region_ids), match(dat$id, sample_ids))] <- dat$methyl
  m
}

# Write coefficients directly; do not call them log fold changes.
write_results <- function(fit, coef_index, annotations, n_observed,
                          analysis_name, model_type, unit_label, out_dir,
                          group_1 = NA_character_, group_2 = NA_character_) {
  p <- as.numeric(fit$p.value[, coef_index])
  beta <- as.numeric(fit$coefficients[, coef_index])
  result <- copy(annotations)
  result[, `:=`(
    analysis = analysis_name, model_type = model_type,
    group_1 = group_1, group_2 = group_2,
    effect_beta = beta, effect_percentage_points = 100 * beta,
    effect_unit = unit_label,
    t_statistic = as.numeric(fit$t[, coef_index]), pvalue = p,
    n_observed = as.integer(n_observed), fdr = NA_real_
  )]
  valid <- which(is.finite(p) & p >= 0 & p <= 1)
  result[valid, fdr := p.adjust(pvalue, method = "BH")]
  setorder(result, fdr, pvalue)
  fwrite(result, file.path(out_dir, paste0(analysis_name, ".tsv")),
         sep = "\t", na = "NA")
  data.table(
    analysis = analysis_name, model_type = model_type,
    n_regions_modeled = nrow(result), n_valid_tests = length(valid),
    n_nominal_p05 = sum(p < 0.05, na.rm = TRUE),
    n_fdr05 = sum(result$fdr < 0.05, na.rm = TRUE),
    n_increasing_or_higher = sum(result$fdr < 0.05 & result$effect_beta > 0,
                                na.rm = TRUE),
    n_decreasing_or_lower = sum(result$fdr < 0.05 & result$effect_beta < 0,
                                na.rm = TRUE),
    n_fdr05_abs_difference10 = if (model_type == "categorical") {
      sum(result$fdr < 0.05 & abs(result$effect_beta) >= 0.10, na.rm = TRUE)
    } else NA_integer_
  )
}

# -------------------------------------------------------------------------
# Process tiles and promoters sequentially
# -------------------------------------------------------------------------
for (dataset_name in names(inputs)) {
  cat("\nDataset: ", dataset_name, "\n", sep = "")
  out_dir <- file.path(output_root, dataset_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  env <- new.env()
  load(inputs[[dataset_name]], envir = env)
  stopifnot(exists("ret", envir = env, inherits = FALSE),
            is.data.table(env$ret))
  required <- c("id", "regionID", "chr", "start", "end", "methyl", "CpGcount")
  stopifnot(all(required %in% names(env$ret)))
  annotation_cols <- intersect(
    c("regionID", "chr", "start", "end", "gene_name", "ensG"), names(env$ret)
  )
  keep_cols <- unique(c(required, annotation_cols))
  dat <- env$ret[id %in% metadata$id, ..keep_cols]
  rm(env)
  gc()
  if (anyDuplicated(dat, by = c("id", "regionID"))) {
    stop("Duplicate sample-region records in ", dataset_name)
  }
  if (anyNA(dat$regionID) || anyNA(dat$chr) ||
      anyNA(dat$start) || anyNA(dat$end)) stop("Missing region identifiers/coordinates")
  annotations <- unique(dat[, ..annotation_cols])
  if (anyDuplicated(annotations$regionID)) {
    stop("Inconsistent coordinates or annotation for the same regionID")
  }
  invalid_n <- dat[, sum(!is.finite(methyl) | methyl < 0 | methyl > 1)]
  cat("Unavailable/invalid methylation measurements: ", invalid_n, "\n", sep = "")
  dat <- dat[is.finite(methyl) & methyl >= 0 & methyl <= 1]
  missing_ids <- setdiff(metadata$id, unique(dat$id))
  if (length(missing_ids)) {
    stop("Samples without valid regional measurements: ", paste(missing_ids, collapse = ", "))
  }
  setorder(annotations, regionID)
  region_ids <- annotations$regionID
  y <- make_matrix(dat, metadata$id, region_ids)
  # Archive annotation, not a duplicated large methylation matrix.
  fwrite(annotations, file.path(out_dir, "region_annotation.tsv"), sep = "\t")
  summaries <- list()
  eligibility <- list()

  for (cohort_name in names(categorical)) {
    md <- categorical[[cohort_name]]
    ym <- y[, match(md$id, colnames(y)), drop = FALSE]
    groups <- unique(md$group)
    if (length(groups) != if (cohort_name == "diagnosis") 2L else 3L) {
      stop("A categorical group is missing in ", cohort_name)
    }
    eligible <- rep(TRUE, nrow(ym))
    for (g in groups) {
      idx <- which(md$group == g)
      if (length(idx) < 2L) stop("Fewer than two specimens in ", g)
      eligible <- eligible &
        rowSums(is.finite(ym[, idx, drop = FALSE])) >=
        max(2L, ceiling(prevalence_threshold * length(idx)))
    }
    rows <- which(eligible)
    eligibility[[cohort_name]] <- data.table(
      analysis = cohort_name, n_prevalence_eligible = length(rows)
    )
    if (length(rows) < 2L) stop("Too few eligible regions for ", cohort_name)
    cohort_contrasts <- contrasts[cohort == cohort_name]
    for (i in seq_len(nrow(cohort_contrasts))) {
      ct <- cohort_contrasts[i]
      idx <- which(md$group %in% c(ct$group_1, ct$group_2))
      group1 <- as.integer(md$group[idx] == ct$group_1)
      design <- cbind(intercept = 1, group1 = group1)
      response <- ym[rows, idx, drop = FALSE]
      fit <- limma::eBayes(limma::lmFit(response, design), trend = TRUE)
      s <- write_results(
        fit, 2L, annotations[rows], rowSums(is.finite(response)),
        ct$analysis, "categorical", "Group 1 minus group 2", out_dir,
        ct$group_1, ct$group_2
      )
      s[, `:=`(n_samples = length(idx), n_group_1 = sum(group1 == 1L),
                n_group_2 = sum(group1 == 0L))]
      summaries[[ct$analysis]] <- s
      print(s)
      fwrite(rbindlist(summaries, fill = TRUE),
             file.path(out_dir, "summary.tsv"), sep = "\t")
    }
  }

  for (analysis_name in names(continuous)) {
    md <- continuous[[analysis_name]]
    ym <- y[, match(md$id, colnames(y)), drop = FALSE]
    x <- md$necrosis_per_10pct
    n_obs <- rowSums(is.finite(ym))
    eligible <- n_obs >= max(4L, ceiling(prevalence_threshold * nrow(md)))
    rows <- which(eligible)
    # At least two measured predictor values are necessary to estimate a slope.
    estimable <- vapply(rows, function(j) {
      length(unique(x[is.finite(ym[j, ])])) >= 2L
    }, logical(1))
    eligibility[[analysis_name]] <- data.table(
      analysis = analysis_name, n_prevalence_eligible = length(rows),
      n_excluded_no_predictor_variation = sum(!estimable)
    )
    rows <- rows[estimable]
    if (length(rows) < 2L) stop("Too few estimable regions for ", analysis_name)
    design <- cbind(intercept = 1, necrosis_per_10pct = x)
    response <- ym[rows, , drop = FALSE]
    fit <- limma::eBayes(limma::lmFit(response, design), trend = TRUE)
    s <- write_results(
      fit, 2L, annotations[rows], n_obs[rows], analysis_name, "continuous",
      "Per 10-percentage-point increase in slide necrosis", out_dir
    )
    s[, n_samples := nrow(md)]
    summaries[[analysis_name]] <- s
    print(s)
    fwrite(rbindlist(summaries, fill = TRUE),
           file.path(out_dir, "summary.tsv"), sep = "\t")
  }
  fwrite(rbindlist(eligibility, fill = TRUE),
         file.path(out_dir, "eligibility_summary.tsv"), sep = "\t")
  writeLines(c(
    paste("Input:", inputs[[dataset_name]]),
    "Response: supplied methyl, untransformed 0-1 scale; no read-count weighting.",
    "Model: sample-level limma linear models; eBayes(trend=TRUE).",
    "BH correction separately within each contrast/model and regional representation.",
    "No additional minimum depth or minimum CpGcount filter.",
    "No imputation; prevalence computed over all eligible specimens in each group.",
    "At least 2 observations/group for categorical fits; 4 and varying predictor for continuous fits.",
    "Original region coordinates retained; interval convention not changed or inferred.",
    "No adjustment covariates; approximate exploratory inference on bounded methylation."
  ), file.path(out_dir, "analysis_settings.txt"))
  capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
  rm(dat, annotations, y, ym, response, fit)
  gc()
}
cat("\nRegional analyses complete.\n")

