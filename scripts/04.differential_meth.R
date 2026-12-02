library(data.table)
library(DSS)
library(bsseq)

# -------------------------------------------------------------------------
# Setup
# -------------------------------------------------------------------------

output_dir <- "results/differential_methylation"
metadata_dir <- "results/comparisons"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)

prevalence_threshold <- 0.50
necrosis_threshold <- 0.05

included_diagnoses <- c(
  "GBM classic",
  "GBM giant cell",
  "Gliosarcoma",
  "Radiation necrosis"
)

# -------------------------------------------------------------------------
# Read metadata and restrict to first recurrence
# -------------------------------------------------------------------------

metadata <- fread(
  "meta/GBMatch_sampleAnnotation (1).tsv",
  na.strings = c("", "NA")
)[
  surgery == 2 &
    category == "GBMatch" &
    WHO2016_classification %in% included_diagnoses
]

stopifnot(
  nrow(metadata) > 0L,
  !anyNA(metadata$id),
  !anyNA(metadata$patID),
  !anyDuplicated(metadata$id)
)

# These two-group models treat specimens as independent.
repeated_patients <- metadata[
  ,
  .(n_samples = .N),
  by = patID
][
  n_samples > 1L
]

if (nrow(repeated_patients) > 0L) {
  print(repeated_patients)
  stop("Repeated patients require a specimen-selection rule or another model.")
}

metadata[
  ,
  `:=`(
    radnec = fcase(
      `Radiation necrosis` == "Present", TRUE,
      `Radiation necrosis` == "Absent", FALSE,
      default = NA
    ),
    pseudopalisading = fcase(
      `Pseudopalisading necrosis` %in% c("Present", "Abundant"), TRUE,
      `Pseudopalisading necrosis` == "Absent", FALSE,
      default = NA
    )
  )
]

metadata[
  ,
  necrosis_class := fcase(
    radnec & !pseudopalisading,
    "Radiation necrosis",

    !radnec & pseudopalisading,
    "Pseudopalisading necrosis",

    !radnec & !pseudopalisading,
    "Neither",

    radnec & pseudopalisading,
    "Both",

    default = NA_character_
  )
]

# -------------------------------------------------------------------------
# Comparison 1: WHO RN diagnosis versus tumor without annotated RN
# -------------------------------------------------------------------------

comparison_1 <- copy(metadata)

comparison_1[
  ,
  group := fcase(
    WHO2016_classification == "Radiation necrosis",
    "Radiation necrosis",

    WHO2016_classification != "Radiation necrosis" & !radnec,
    "Recurrent tumor",

    default = NA_character_
  )
]

comparison_1 <- comparison_1[!is.na(group)]

# -------------------------------------------------------------------------
# Comparison 2: exclusive necrosis phenotypes, without a percentage cutoff
# -------------------------------------------------------------------------

comparison_2 <- copy(
  metadata[
    necrosis_class %in% c(
      "Radiation necrosis",
      "Pseudopalisading necrosis",
      "Neither"
    )
  ]
)

comparison_2[, group := necrosis_class]

# -------------------------------------------------------------------------
# Comparison 3: >=5% in necrosis-positive groups plus neither controls
#
# Controls are defined by absent pathology flags, not by measured 0%.
# No percentage cutoff is applied to the neither group.
# -------------------------------------------------------------------------

comparison_3 <- copy(
  comparison_2[
    group == "Neither" |
      (
        group %in% c(
          "Radiation necrosis",
          "Pseudopalisading necrosis"
        ) &
          is.finite(`Relative share necrosis`) &
          `Relative share necrosis` >= necrosis_threshold
      )
  ]
)

cohorts <- list(
  diagnosis = comparison_1,
  necrosis_type = comparison_2,
  high_necrosis = comparison_3
)

# Save the exact cohorts used by this script.
for (cohort_name in names(cohorts)) {
  fwrite(
    cohorts[[cohort_name]],
    file.path(
      metadata_dir,
      paste0(cohort_name, "_analysis_metadata.tsv")
    ),
    sep = "\t"
  )
}

sample_counts <- rbindlist(
  lapply(names(cohorts), function(cohort_name) {

    counts <- cohorts[[cohort_name]][
      ,
      .(
        n_samples = .N,
        n_patients = uniqueN(patID)
      ),
      by = group
    ]

    counts[, cohort := cohort_name]
    setcolorder(counts, c("cohort", "group", "n_samples", "n_patients"))
    counts
  })
)

print(sample_counts)

fwrite(
  sample_counts,
  file.path(output_dir, "sample_counts.tsv"),
  sep = "\t"
)

# -------------------------------------------------------------------------
# Load RRBS counts and restrict to analysis samples
# -------------------------------------------------------------------------

rrbs_env <- new.env()

load(
  "data/klughammer/rrbsCg.RData",
  envir = rrbs_env
)

stopifnot(
  exists("ret", envir = rrbs_env, inherits = FALSE),
  is.data.table(rrbs_env$ret),
  all(
    c("id", "chr", "start", "hitCount", "readCount") %in%
      names(rrbs_env$ret)
  )
)

analysis_ids <- unique(
  unlist(lapply(cohorts, function(dat) dat$id), use.names = FALSE)
)

rrbs <- rrbs_env$ret[
  id %in% analysis_ids,
  .(id, chr, start, hitCount, readCount)
]

rm(rrbs_env)
gc()

missing_ids <- setdiff(analysis_ids, unique(rrbs$id))

if (length(missing_ids) > 0L) {
  stop(
    "Samples missing from RRBS: ",
    paste(missing_ids, collapse = ", ")
  )
}

stopifnot(
  !anyNA(rrbs),
  all(rrbs$hitCount >= 0L),
  all(rrbs$readCount >= 10L),
  all(rrbs$hitCount <= rrbs$readCount)
)

if (anyDuplicated(rrbs, by = c("id", "chr", "start"))) {
  stop("Duplicate sample/CpG records found.")
}

cat(
  "\nRRBS subset: ",
  format(nrow(rrbs), big.mark = ","),
  " observations across ",
  uniqueN(rrbs$id),
  " samples.\n",
  sep = ""
)

# -------------------------------------------------------------------------
# Eligible CpGs: >=50% prevalence in every group within a cohort
# -------------------------------------------------------------------------

get_eligible_cpgs <- function(cohort_metadata) {

  group_sizes <- cohort_metadata[
    ,
    .(group_n = uniqueN(id)),
    by = group
  ]

  if (nrow(group_sizes) < 2L || any(group_sizes$group_n < 2L)) {
    stop("Each comparison group must contain at least two specimens.")
  }

  dat <- rrbs[
    id %in% cohort_metadata$id,
    .(id, chr, start)
  ]

  dat[
    cohort_metadata[, .(id, group)],
    group := i.group,
    on = "id"
  ]

  prevalence <- dat[
    ,
    .(n_samples = uniqueN(id)),
    by = .(chr, start, group)
  ]

  prevalence <- merge(
    prevalence,
    group_sizes,
    by = "group"
  )

  prevalence[
    ,
    sample_prevalence := n_samples / group_n
  ]

  eligible <- prevalence[
    sample_prevalence >= prevalence_threshold,
    .(n_groups_passing = uniqueN(group)),
    by = .(chr, start)
  ][
    n_groups_passing == nrow(group_sizes),
    .(chr, start)
  ]

  setorder(eligible, chr, start)
  eligible
}

# -------------------------------------------------------------------------
# Fit one pairwise DSS comparison
# -------------------------------------------------------------------------

run_comparison <- function(
  cohort_metadata,
  eligible,
  group_1,
  group_2,
  output_file
) {

  pair_metadata <- cohort_metadata[
    group %in% c(group_1, group_2)
  ]

  sample_ids <- pair_metadata$id

  dat <- rrbs[id %in% sample_ids]

  dat <- dat[
    eligible,
    on = .(chr, start),
    nomatch = 0L
  ]

  covered_ids <- unique(dat$id)

  if (!all(sample_ids %in% covered_ids)) {
    stop(
      "Samples with no eligible CpGs: ",
      paste(setdiff(sample_ids, covered_ids), collapse = ", ")
    )
  }

  # Each sample contains methylated counts X out of total coverage N.
  # makeBSseqData aligns genomic loci and represents missing coverage as zero.
  sample_data <- lapply(sample_ids, function(sample_id) {
    as.data.frame(
      dat[
        id == sample_id,
        .(
          chr,
          pos = start,
          N = readCount,
          X = hitCount
        )
      ]
    )
  })

  bs <- DSS::makeBSseqData(
    sample_data,
    sampleNames = sample_ids
  )

  stopifnot(
    identical(colnames(bs), sample_ids),
    nrow(bs) == nrow(eligible)
  )

  rm(sample_data, dat)
  gc()

  cat("\n", group_1, " vs ", group_2, "\n", sep = "")

  fit <- DSS::DMLtest(
    bs,
    group1 = which(pair_metadata$group == group_1),
    group2 = which(pair_metadata$group == group_2),
    smoothing = FALSE
  )

  result <- as.data.table(fit)

  stopifnot(
    all(
      c("chr", "pos", "mu1", "mu2", "diff", "pval", "fdr") %in%
        names(result)
    )
  )

  result[
    ,
    `:=`(
      comparison = paste(group_1, "vs", group_2),
      abs_diff = abs(diff)
    )
  ]

  setorder(result, fdr, -abs_diff)

  fwrite(
    result,
    file.path(output_dir, output_file),
    sep = "\t"
  )

  data.table(
    group_1 = group_1,
    n_group_1 = sum(pair_metadata$group == group_1),
    group_2 = group_2,
    n_group_2 = sum(pair_metadata$group == group_2),
    n_eligible_cpgs = nrow(eligible),
    n_valid_tests = sum(is.finite(result$pval)),
    fdr_05 = sum(result$fdr < 0.05, na.rm = TRUE),
    fdr_05_delta_10 = sum(
      result$fdr < 0.05 & result$abs_diff >= 0.10,
      na.rm = TRUE
    )
  )
}

# -------------------------------------------------------------------------
# Define all seven pairwise tests
# -------------------------------------------------------------------------

contrasts <- data.table(
  cohort = c(
    "diagnosis",
    rep("necrosis_type", 3),
    rep("high_necrosis", 3)
  ),

  group_1 = c(
    "Radiation necrosis",
    "Radiation necrosis",
    "Radiation necrosis",
    "Pseudopalisading necrosis",
    "Radiation necrosis",
    "Radiation necrosis",
    "Pseudopalisading necrosis"
  ),

  group_2 = c(
    "Recurrent tumor",
    "Neither",
    "Pseudopalisading necrosis",
    "Neither",
    "Neither",
    "Pseudopalisading necrosis",
    "Neither"
  ),

  filename = c(
    "radnec_diagnosis_vs_recurrent.tsv",
    "radnec_vs_neither.tsv",
    "radnec_vs_pseudopalisading.tsv",
    "pseudopalisading_vs_neither.tsv",
    "high_necrosis_radnec_vs_neither.tsv",
    "high_necrosis_radnec_vs_pseudopalisading.tsv",
    "high_necrosis_pseudopalisading_vs_neither.tsv"
  )
)

# -------------------------------------------------------------------------
# Run each cohort with its own shared eligible CpG set
# -------------------------------------------------------------------------

summaries <- list()

for (cohort_name in names(cohorts)) {

  cat("\nCohort: ", cohort_name, "\n", sep = "")

  cohort_metadata <- cohorts[[cohort_name]]
  eligible <- get_eligible_cpgs(cohort_metadata)

  if (nrow(eligible) == 0L) {
    stop("No eligible CpGs for cohort: ", cohort_name)
  }

  cat(
    "Eligible CpGs: ",
    format(nrow(eligible), big.mark = ","),
    "\n",
    sep = ""
  )

  fwrite(
    eligible,
    file.path(
      output_dir,
      paste0(cohort_name, "_eligible_cpgs.tsv")
    ),
    sep = "\t"
  )

  cohort_contrasts <- contrasts[cohort == cohort_name]

  for (i in seq_len(nrow(cohort_contrasts))) {

    contrast <- cohort_contrasts[i]

    summary_row <- run_comparison(
      cohort_metadata = cohort_metadata,
      eligible = eligible,
      group_1 = contrast$group_1,
      group_2 = contrast$group_2,
      output_file = contrast$filename
    )

    summary_row[
      ,
      `:=`(
        cohort = cohort_name,
        result_file = contrast$filename
      )
    ]

    summaries[[length(summaries) + 1L]] <- summary_row

    # Update after every completed comparison to preserve partial progress.
    fwrite(
      rbindlist(summaries),
      file.path(output_dir, "summary.tsv"),
      sep = "\t"
    )

    print(summary_row)
    gc()
  }
}

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "sessionInfo.txt")
)

cat("\nAll seven categorical comparisons complete.\n")
