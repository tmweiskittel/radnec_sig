library(dplyr)
library(readr)

# -------------------------------------------------------------------------
# Setup
# -------------------------------------------------------------------------

output_dir <- "results/comparisons"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

necrosis_threshold <- 0.05

included_diagnoses <- c(
  "GBM classic",
  "GBM giant cell",
  "Gliosarcoma",
  "Radiation necrosis"
)

# -------------------------------------------------------------------------
# Read metadata and immediately restrict to first recurrence
# -------------------------------------------------------------------------

metadata <- readr::read_tsv(
  "meta/GBMatch_sampleAnnotation (1).tsv",
  show_col_types = FALSE
) |>
  dplyr::filter(
    surgery == 2,
    category == "GBMatch",
    WHO2016_classification %in% included_diagnoses
  )

stopifnot(
  nrow(metadata) > 0L,
  !anyNA(metadata$id),
  !anyNA(metadata$patID),
  !anyDuplicated(metadata$id)
)

# Match the independence requirement in the differential-methylation script.
repeated_patients <- metadata |>
  dplyr::count(
    patID,
    name = "n_samples"
  ) |>
  dplyr::filter(n_samples > 1L)

if (nrow(repeated_patients) > 0L) {
  print(repeated_patients)
  stop(
    "Repeated patients require a specimen-selection rule or another model."
  )
}

# -------------------------------------------------------------------------
# Define pathology flags and mutually exclusive necrosis classes
#
# Missing annotations remain missing.
# "Abundant" counts as pseudopalisading-positive.
# "Neither" requires both flags explicitly absent.
# -------------------------------------------------------------------------

metadata <- metadata |>
  dplyr::mutate(
    radnec = dplyr::case_when(
      `Radiation necrosis` == "Present" ~ TRUE,
      `Radiation necrosis` == "Absent" ~ FALSE,
      TRUE ~ NA
    ),
    pseudopalisading = dplyr::case_when(
      `Pseudopalisading necrosis` %in% c("Present", "Abundant") ~ TRUE,
      `Pseudopalisading necrosis` == "Absent" ~ FALSE,
      TRUE ~ NA
    ),
    necrosis_class = dplyr::case_when(
      radnec & !pseudopalisading ~ "Radiation necrosis",
      !radnec & pseudopalisading ~ "Pseudopalisading necrosis",
      !radnec & !pseudopalisading ~ "Neither",
      radnec & pseudopalisading ~ "Both",
      TRUE ~ NA_character_
    )
  )

# -------------------------------------------------------------------------
# Comparison 1: WHO RN diagnosis versus tumor without annotated RN
#
# RN cases are defined by WHO diagnosis, independently of their H&E flag.
# Tumor controls require an explicitly absent RN H&E flag.
# -------------------------------------------------------------------------

comparison_1 <- metadata |>
  dplyr::mutate(
    group = dplyr::case_when(
      WHO2016_classification == "Radiation necrosis" ~
        "Radiation necrosis",

      WHO2016_classification != "Radiation necrosis" & !radnec ~
        "Recurrent tumor",

      TRUE ~ NA_character_
    )
  ) |>
  dplyr::filter(!is.na(group))

# -------------------------------------------------------------------------
# Comparison 2: exclusive necrosis phenotypes, no percentage cutoff
#
# All three pairwise comparisons are performed downstream.
# Both-positive and missing-annotation specimens are excluded.
# -------------------------------------------------------------------------

comparison_2 <- metadata |>
  dplyr::filter(
    necrosis_class %in% c(
      "Radiation necrosis",
      "Pseudopalisading necrosis",
      "Neither"
    )
  ) |>
  dplyr::mutate(
    group = necrosis_class
  )

# -------------------------------------------------------------------------
# Comparison 3: >=5% in necrosis-positive groups plus neither controls
#
# RN-only and pseudopalisading-only specimens require a measured fraction
# >=0.05. Neither controls have no percentage cutoff.
# All three pairwise comparisons are performed downstream.
# -------------------------------------------------------------------------

comparison_3 <- comparison_2 |>
  dplyr::filter(
    group == "Neither" |
      (
        group %in% c(
          "Radiation necrosis",
          "Pseudopalisading necrosis"
        ) &
          is.finite(`Relative share necrosis`) &
          `Relative share necrosis` >= necrosis_threshold
      )
  )

stopifnot(
  all(
    comparison_3$group == "Neither" |
      (
        is.finite(comparison_3$`Relative share necrosis`) &
          comparison_3$`Relative share necrosis` >= necrosis_threshold
      )
  ),
  setequal(
    comparison_3$id[comparison_3$group == "Neither"],
    comparison_2$id[comparison_2$group == "Neither"]
  )
)

# -------------------------------------------------------------------------
# Save exact analysis metadata
#
# Names and group-column convention match 04.differential_meth.R.
# -------------------------------------------------------------------------

cohorts <- list(
  diagnosis = comparison_1,
  necrosis_type = comparison_2,
  high_necrosis = comparison_3
)

for (cohort_name in names(cohorts)) {

  readr::write_tsv(
    cohorts[[cohort_name]],
    file.path(
      output_dir,
      paste0(cohort_name, "_analysis_metadata.tsv")
    )
  )
}

# -------------------------------------------------------------------------
# Consolidated sample and patient counts
# -------------------------------------------------------------------------

sample_counts <- dplyr::bind_rows(
  lapply(names(cohorts), function(cohort_name) {

    cohorts[[cohort_name]] |>
      dplyr::group_by(group) |>
      dplyr::summarise(
        n_samples = dplyr::n(),
        n_patients = dplyr::n_distinct(patID),
        .groups = "drop"
      ) |>
      dplyr::mutate(
        cohort = cohort_name
      ) |>
      dplyr::select(
        cohort,
        group,
        n_samples,
        n_patients
      )
  })
)

print(sample_counts, n = Inf)

readr::write_tsv(
  sample_counts,
  file.path(output_dir, "sample_counts.tsv")
)

# -------------------------------------------------------------------------
# QA: pathology flags in WHO-diagnosed RN cases
# -------------------------------------------------------------------------

cat("\nWHO-diagnosed radiation necrosis: pathology flags\n")

comparison_1 |>
  dplyr::filter(group == "Radiation necrosis") |>
  dplyr::count(
    `Radiation necrosis`,
    `Pseudopalisading necrosis`,
    name = "n_samples"
  ) |>
  print(n = Inf)

cat("\nComparison metadata complete.\n")
