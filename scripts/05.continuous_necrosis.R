library(data.table)
library(DSS)
library(bsseq)

# -------------------------------------------------------------------------
# Setup
# -------------------------------------------------------------------------

output_dir <- "results/continuous_necrosis"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Preserve the first-recurrence restriction in the current comparison scripts.
recurrence_surgery <- 2L

# Retain the existing 50% coverage-prevalence convention.
# This is applied separately within each analysis cohort.
prevalence_threshold <- 0.50

included_diagnoses <- c(
  "GBM classic",
  "GBM giant cell",
  "Gliosarcoma",
  "Radiation necrosis"
)

# -------------------------------------------------------------------------
# Read metadata and immediately restrict the cohort
# -------------------------------------------------------------------------

metadata <- fread(
  "meta/GBMatch_sampleAnnotation (1).tsv",
  na.strings = c("", "NA")
)[
  surgery == recurrence_surgery &
    category == "GBMatch" &
    WHO2016_classification %in% included_diagnoses
]

stopifnot(
  !anyDuplicated(metadata$id),
  !anyNA(metadata$id),
  !anyNA(metadata$patID),
  is.numeric(metadata[["Relative share necrosis"]])
)

# Missing necrosis measurements are excluded; measured zeros are retained.
metadata <- metadata[
  is.finite(`Relative share necrosis`)
]

stopifnot(
  all(metadata[["Relative share necrosis"]] >= 0),
  all(metadata[["Relative share necrosis"]] <= 1)
)

metadata[
  ,
  necrosis_pct := 100 * `Relative share necrosis`
]

# Scale the predictor so one unit represents a 10-percentage-point increase.
metadata[
  ,
  necrosis_per_10pct := necrosis_pct / 10
]

# -------------------------------------------------------------------------
# Define three analysis cohorts
#
# 1. RN: exclusive RN specimens plus all measured-zero specimens.
# 2. Pseudopalisading: exclusive pseudopalisading specimens plus all
#    measured-zero specimens.
# 3. Combined: all eligible specimens with measured necrosis.
#
# Zero-necrosis specimens are included regardless of pathology flags.
# Among specimens with >0% necrosis, the type-specific cohorts require
# the other necrosis flag to be explicitly absent.
# -------------------------------------------------------------------------

cohorts <- list(

  rn_exclusive_with_zeros = copy(
    metadata[
      necrosis_pct == 0 |
        (
          `Radiation necrosis` == "Present" &
            `Pseudopalisading necrosis` == "Absent"
        )
    ]
  ),

  pseudopalisading_exclusive_with_zeros = copy(
    metadata[
      necrosis_pct == 0 |
        (
          `Radiation necrosis` == "Absent" &
            `Pseudopalisading necrosis` %in% c("Present", "Abundant")
        )
    ]
  ),

  combined_measured_necrosis = copy(metadata)
)

# Verify that every measured-zero specimen is retained in all three cohorts.
zero_ids <- metadata[necrosis_pct == 0, id]

stopifnot(
  all(vapply(
    cohorts,
    function(dat) all(zero_ids %in% dat$id),
    logical(1)
  ))
)

# -------------------------------------------------------------------------
# Check patient-level independence before fitting DSS
# -------------------------------------------------------------------------

# Surgery 2 alone does not guarantee one specimen per patient.
# DSS multifactor models here do not account for within-patient correlation.
repeated_patients <- metadata[
  ,
  .(n_samples = .N),
  by = patID
][
  n_samples > 1
]

fwrite(
  repeated_patients,
  file.path(output_dir, "repeated_patients.tsv"),
  sep = "\t"
)

if (nrow(repeated_patients) > 0L) {
  stop(
    "Multiple specimens occur for some patients. ",
    "See results/continuous_necrosis/repeated_patients.tsv. ",
    "A repeated-measures model or a prespecified specimen-selection rule ",
    "is needed before fitting these DSS models."
  )
}

for (analysis_name in names(cohorts)) {

  dat <- cohorts[[analysis_name]]

  if (
    nrow(dat) < 4L ||
    uniqueN(dat$necrosis_per_10pct) < 3L
  ) {
    stop(
      "Insufficient samples or predictor variation in: ",
      analysis_name
    )
  }
}

# -------------------------------------------------------------------------
# Load and subset RRBS counts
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

rrbs <- rrbs_env$ret[
  id %in% metadata$id,
  .(id, chr, start, hitCount, readCount)
]

rm(rrbs_env)
gc()

missing_ids <- setdiff(
  metadata$id,
  unique(rrbs$id)
)

if (length(missing_ids) > 0L) {
  stop(
    "Metadata samples missing from RRBS: ",
    paste(missing_ids, collapse = ", ")
  )
}

stopifnot(
  !anyNA(rrbs),
  all(rrbs$readCount >= 10L),
  all(rrbs$hitCount >= 0L),
  all(rrbs$hitCount <= rrbs$readCount)
)

# Duplicate sample/locus records must not be silently combined.
duplicate_loci <- rrbs[
  ,
  .N,
  by = .(id, chr, start)
][
  N > 1L
]

if (nrow(duplicate_loci) > 0L) {
  stop("Duplicate sample/CpG records found in RRBS data.")
}

# -------------------------------------------------------------------------
# Run one continuous-necrosis analysis
# -------------------------------------------------------------------------

run_continuous_analysis <- function(analysis_name, dat_meta) {

  cat("\nAnalysis:", analysis_name, "\n")

  dat <- rrbs[
    id %in% dat_meta$id
  ]

  sample_ids <- dat_meta$id

  # Eligible loci are selected without reference to methylation outcomes.
  locus_coverage <- dat[
    ,
    .(n_samples = uniqueN(id)),
    by = .(chr, start)
  ]

  locus_coverage[
    ,
    sample_prevalence := n_samples / length(sample_ids)
  ]

  eligible <- locus_coverage[
    sample_prevalence >= prevalence_threshold
  ]

  if (nrow(eligible) == 0L) {
    stop("No eligible CpGs for: ", analysis_name)
  }

  fwrite(
    eligible,
    file.path(
      output_dir,
      paste0(analysis_name, "_eligible_cpgs.tsv")
    ),
    sep = "\t"
  )

  dat <- dat[
    eligible,
    on = .(chr, start),
    nomatch = 0L
  ]

  # Save coverage QA alongside the continuous phenotype.
  coverage_qa <- dat[
    ,
    .(
      n_eligible_cpgs = .N,
      median_read_count = median(readCount)
    ),
    by = id
  ]

  coverage_qa <- merge(
    dat_meta[
      ,
      .(
        id,
        patID,
        necrosis_pct,
        `Radiation necrosis`
      )
    ],
    coverage_qa,
    by = "id",
    all.x = TRUE,
    sort = FALSE
  )

  coverage_qa[
    is.na(n_eligible_cpgs),
    n_eligible_cpgs := 0L
  ]

  fwrite(
    coverage_qa,
    file.path(
      output_dir,
      paste0(analysis_name, "_sample_coverage.tsv")
    ),
    sep = "\t"
  )

  if (any(coverage_qa$n_eligible_cpgs == 0L)) {
    stop(
      "At least one sample has no eligible CpGs in: ",
      analysis_name,
      ". Inspect its sample_coverage.tsv."
    )
  }

  # Construct counts in the exact metadata sample order.
  sample_data <- lapply(sample_ids, function(sample_id) {

    dat[
      id == sample_id,
      .(
        chr,
        pos = start,
        N = readCount,
        X = hitCount
      )
    ] |>
      as.data.frame()
  })

  bs <- DSS::makeBSseqData(
    sample_data,
    sampleNames = sample_ids
  )

  rm(sample_data, dat)
  gc()

  design <- data.frame(
    necrosis_per_10pct = dat_meta$necrosis_per_10pct,
    row.names = sample_ids
  )

  stopifnot(
    identical(colnames(bs), rownames(design))
  )

  # No categorical necrosis groups or 5% cutoff enter this model.
  fit <- DSS::DMLfit.multiFactor(
    BSobj = bs,
    design = design,
    formula = ~ necrosis_per_10pct,
    smoothing = FALSE
  )


  result <- as.data.table(
  DSS::DMLtest.multiFactor(
    fit,
    coef = "necrosis_per_10pct"
  )
)

# DSS multifactor output uses "fdrs"; standardize for downstream code.
stopifnot(
  all(c("chr", "pos", "stat", "pvals", "fdrs") %in% names(result))
)

setnames(
  result,
  old = "fdrs",
  new = "fdr"
)
  result[
    ,
    analysis := analysis_name
  ]

  # Positive statistics indicate increasing transformed methylation
  # with increasing slide necrosis percentage.
  result[
    ,
    direction := fifelse(
      is.na(stat),
      NA_character_,
      fifelse(
        stat > 0,
        "Increasing methylation",
        fifelse(
          stat < 0,
          "Decreasing methylation",
          "No estimated direction"
        )
      )
    )
  ]

  setorder(result, fdr)

  fwrite(
    result,
    file.path(
      output_dir,
      paste0(analysis_name, "_continuous_necrosis.tsv")
    ),
    sep = "\t"
  )

  summary <- data.table(
    analysis = analysis_name,
    n_samples = nrow(dat_meta),
    n_patients = uniqueN(dat_meta$patID),
    n_eligible_cpgs = nrow(eligible),
    n_valid_tests = sum(is.finite(result$pvals)),
    n_fdr_below_005 = sum(result$fdr < 0.05, na.rm = TRUE)
  )

  print(summary)

  summary
}

# -------------------------------------------------------------------------
# Fit both analyses
# -------------------------------------------------------------------------

analysis_summary <- rbindlist(
  lapply(names(cohorts), function(analysis_name) {

    run_continuous_analysis(
      analysis_name,
      cohorts[[analysis_name]]
    )
  })
)

fwrite(
  analysis_summary,
  file.path(output_dir, "analysis_summary.tsv"),
  sep = "\t"
)

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "sessionInfo.txt")
)

cat("\nBoth continuous-necrosis analyses complete.\n")
