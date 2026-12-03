library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)

# Run from the repository root. Counts are TSV only; plots are PNG only.
output_dir <- "results/baseline"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

included_diagnoses <- c(
  "GBM classic", "GBM giant cell", "Gliosarcoma", "Radiation necrosis"
)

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

# Descriptive summaries retain repeated patients, but make them visible.
repeated_patients <- metadata |>
  dplyr::count(patID, name = "n_samples") |>
  dplyr::filter(n_samples > 1L)
if (nrow(repeated_patients) > 0L) {
  warning("Repeated patients occur in baseline summaries; inspect patient counts.")
  print(repeated_patients, n = Inf)
}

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
      TRUE ~ "Missing annotation"
    ),
    necrosis_class = factor(
      necrosis_class,
      levels = c(
        "Neither", "Pseudopalisading necrosis", "Radiation necrosis",
        "Both", "Missing annotation"
      )
    )
  )

# All sample/patient counts are consolidated in one file.
sample_counts <- dplyr::bind_rows(
  tibble::tibble(
    category = "Total",
    group = "First-recurrence GBM-related specimens",
    n_samples = nrow(metadata),
    n_patients = dplyr::n_distinct(metadata$patID)
  ),
  metadata |>
    dplyr::group_by(WHO2016_classification) |>
    dplyr::summarise(
      n_samples = dplyr::n(),
      n_patients = dplyr::n_distinct(patID),
      .groups = "drop"
    ) |>
    dplyr::transmute(
      category = "Diagnosis", group = WHO2016_classification,
      n_samples, n_patients
    ),
  metadata |>
    dplyr::group_by(necrosis_class, .drop = FALSE) |>
    dplyr::summarise(
      n_samples = dplyr::n(),
      n_patients = dplyr::n_distinct(patID),
      .groups = "drop"
    ) |>
    dplyr::transmute(
      category = "Necrosis class", group = as.character(necrosis_class),
      n_samples, n_patients
    )
)
print(sample_counts, n = Inf)
readr::write_tsv(sample_counts, file.path(output_dir, "sample_counts.tsv"))

# Preserve original names/units: not every measurement is a slide percentage.
necrosis_vars <- c(
  "Relative share necrosis",
  "Area necrosis [mm\u00b2]",
  "Mean Nuclei # Necrosis",
  "Median Nuclei # Necrosis",
  "Necrotic  (mm3)",
  "Proportion Necrotic (%)"
)
missing_vars <- setdiff(necrosis_vars, names(metadata))
if (length(missing_vars) > 0L) {
  stop("Missing necrosis columns: ", paste(missing_vars, collapse = ", "))
}
stopifnot(all(vapply(metadata[necrosis_vars], is.numeric, logical(1))))

radnec_variables <- metadata |>
  dplyr::filter(WHO2016_classification == "Radiation necrosis") |>
  dplyr::select(
    patID, surgery, id, WHO2016_classification,
    `Radiation necrosis`, `Pseudopalisading necrosis`,
    necrosis_class, dplyr::all_of(necrosis_vars)
  )
cat("\nWHO-diagnosed radiation necrosis: annotations and measurements\n")
print(radnec_variables, n = Inf, width = Inf)
readr::write_tsv(
  radnec_variables, file.path(output_dir, "radnec_diagnosis_variables.tsv")
)

# Pairwise Spearman correlations: retain undefined values as NA, not zero.
# Record the pairwise sample sizes because these measurements have missingness.
cor_long <- expand.grid(
  variable_1 = necrosis_vars,
  variable_2 = necrosis_vars,
  stringsAsFactors = FALSE
)
cor_long$n_complete <- integer(nrow(cor_long))
cor_long$rho <- rep(NA_real_, nrow(cor_long))
for (i in seq_len(nrow(cor_long))) {
  x <- metadata[[cor_long$variable_1[i]]]
  y <- metadata[[cor_long$variable_2[i]]]
  valid <- is.finite(x) & is.finite(y)
  cor_long$n_complete[i] <- sum(valid)
  if (sum(valid) >= 3L &&
      length(unique(x[valid])) > 1L && length(unique(y[valid])) > 1L) {
    cor_long$rho[i] <- cor(x[valid], y[valid], method = "spearman")
  }
}
readr::write_tsv(
  cor_long, file.path(output_dir, "necrosis_correlations.tsv")
)

p_cor <- ggplot(
  cor_long,
  aes(
    x = factor(variable_1, levels = necrosis_vars),
    y = factor(variable_2, levels = rev(necrosis_vars)),
    fill = rho
  )
) +
  geom_tile() +
  geom_text(aes(label = ifelse(is.na(rho), "", sprintf("%.2f", rho))), size = 3) +
  scale_fill_gradient2(limits = c(-1, 1), midpoint = 0) +
  coord_equal() +
  labs(x = NULL, y = NULL, fill = "Spearman rho") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

if (interactive()) print(p_cor)
ggsave(
  file.path(output_dir, "necrosis_correlation_heatmap.png"),
  p_cor, width = 9, height = 7, dpi = 300, bg = "white"
)

# One overlaid histogram per variable; matching outlines and transparent fills.
# Missing pathology classes are retained in counts but excluded from histograms.
plot_data <- metadata |>
  dplyr::filter(necrosis_class != "Missing annotation") |>
  dplyr::select(id, necrosis_class, dplyr::all_of(necrosis_vars)) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(necrosis_vars),
    names_to = "variable", values_to = "value"
  ) |>
  dplyr::filter(is.finite(value))

for (variable_name in necrosis_vars) {
  dat <- dplyr::filter(plot_data, variable == variable_name)
  if (nrow(dat) == 0L) {
    warning("No finite histogram values for: ", variable_name)
    next
  }
  p <- ggplot(
    dat, aes(x = value, fill = necrosis_class, colour = necrosis_class)
  ) +
    geom_histogram(bins = 20, position = "identity", alpha = 0.4) +
    labs(
      x = variable_name, y = "Number of samples",
      fill = "Necrosis class", colour = "Necrosis class"
    ) +
    theme_classic()

  # Stable ASCII filenames while preserving original variable labels on axes.
  filename <- tolower(gsub("[^A-Za-z0-9]+", "_", variable_name))
  filename <- gsub("^_+|_+$", "", filename)
  if (interactive()) print(p)
  ggsave(
    file.path(output_dir, paste0("histogram_", filename, ".png")),
    p, width = 8, height = 5, dpi = 300, bg = "white"
  )
}

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
cat("\nBaseline analysis complete.\n")
