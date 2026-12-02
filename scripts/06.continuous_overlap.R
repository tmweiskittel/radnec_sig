library(data.table)

# -------------------------------------------------------------------------
# Setup
# -------------------------------------------------------------------------

input_dir <- "results/continuous_necrosis"
output_dir <- file.path(input_dir, "overlap")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

fdr_threshold <- 0.05

input_files <- c(
  rn = "rn_exclusive_with_zeros_continuous_necrosis.tsv",
  pseudopalisading =
    "pseudopalisading_exclusive_with_zeros_continuous_necrosis.tsv",
  combined = "combined_measured_necrosis_continuous_necrosis.tsv"
)

# -------------------------------------------------------------------------
# Read results and standardize columns
# -------------------------------------------------------------------------

results <- lapply(names(input_files), function(analysis_name) {

  input_file <- file.path(
    input_dir,
    input_files[[analysis_name]]
  )

  if (!file.exists(input_file)) {
    stop("Missing result file: ", input_file)
  }

  dat <- fread(input_file)

  if (!"fdr" %in% names(dat) && "fdrs" %in% names(dat)) {
    setnames(dat, "fdrs", "fdr")
  }

  required <- c("chr", "pos", "stat", "pvals", "fdr")

  if (!all(required %in% names(dat))) {
    stop(
      "Missing columns in ", input_file, ": ",
      paste(setdiff(required, names(dat)), collapse = ", ")
    )
  }

  dat <- dat[
    ,
    .(
      chr,
      pos,
      stat,
      pval = pvals,
      fdr
    )
  ]

  stopifnot(
    !anyNA(dat$chr),
    !anyNA(dat$pos)
  )

  if (anyDuplicated(dat, by = c("chr", "pos"))) {
    stop("Duplicate CpGs in: ", input_file)
  }

  dat[
    ,
    `:=`(
      tested = is.finite(pval) & is.finite(fdr) & is.finite(stat),
      significant = is.finite(pval) &
        is.finite(fdr) &
        is.finite(stat) &
        fdr < fdr_threshold
    )
  ]

  # Prefix analysis-specific columns before joining.
  value_columns <- setdiff(names(dat), c("chr", "pos"))

  setnames(
    dat,
    value_columns,
    paste0(analysis_name, "_", value_columns)
  )

  dat
})

names(results) <- names(input_files)

# -------------------------------------------------------------------------
# Join the union of CpGs across all three analyses
# -------------------------------------------------------------------------

overlap <- Reduce(
  function(x, y) {
    merge(
      x,
      y,
      by = c("chr", "pos"),
      all = TRUE,
      sort = FALSE
    )
  },
  results
)

# Missing result rows represent CpGs not tested in that analysis.
for (analysis_name in names(input_files)) {

  tested_column <- paste0(analysis_name, "_tested")
  significant_column <- paste0(analysis_name, "_significant")

  set(
    overlap,
    which(is.na(overlap[[tested_column]])),
    tested_column,
    FALSE
  )

  set(
    overlap,
    which(is.na(overlap[[significant_column]])),
    significant_column,
    FALSE
  )
}

overlap[
  ,
  `:=`(
    n_analyses_tested =
      as.integer(rn_tested) +
      as.integer(pseudopalisading_tested) +
      as.integer(combined_tested),

    n_analyses_significant =
      as.integer(rn_significant) +
      as.integer(pseudopalisading_significant) +
      as.integer(combined_significant)
  )
]

# Labels refer to significance, not biological specificity.
overlap[
  ,
  significance_pattern := fcase(
    rn_significant & pseudopalisading_significant & combined_significant,
    "RN + pseudopalisading + combined",

    rn_significant & pseudopalisading_significant,
    "RN + pseudopalisading",

    rn_significant & combined_significant,
    "RN + combined",

    pseudopalisading_significant & combined_significant,
    "Pseudopalisading + combined",

    rn_significant,
    "RN only",

    pseudopalisading_significant,
    "Pseudopalisading only",

    combined_significant,
    "Combined only",

    default = "None"
  )
]

# For CpGs significant in at least two analyses, compare the signs of
# the significant associations only.
sign_matrix <- cbind(
  rn = sign(overlap$rn_stat),
  pseudopalisading = sign(overlap$pseudopalisading_stat),
  combined = sign(overlap$combined_stat)
)

significant_matrix <- cbind(
  overlap$rn_significant,
  overlap$pseudopalisading_significant,
  overlap$combined_significant
)

positive_count <- rowSums(
  significant_matrix & sign_matrix > 0,
  na.rm = TRUE
)

negative_count <- rowSums(
  significant_matrix & sign_matrix < 0,
  na.rm = TRUE
)

overlap[
  ,
  direction_agreement := fcase(
    n_analyses_significant < 2L,
    NA_character_,

    positive_count == n_analyses_significant,
    "Concordant increasing",

    negative_count == n_analyses_significant,
    "Concordant decreasing",

    default = "Discordant or zero"
  )
]

setorder(
  overlap,
  -n_analyses_significant,
  chr,
  pos
)

# -------------------------------------------------------------------------
# Individual-analysis summary
# -------------------------------------------------------------------------

analysis_summary <- rbindlist(
  lapply(names(input_files), function(analysis_name) {

    tested <- overlap[[paste0(analysis_name, "_tested")]]
    significant <- overlap[[paste0(analysis_name, "_significant")]]
    statistic <- overlap[[paste0(analysis_name, "_stat")]]

    data.table(
      analysis = analysis_name,
      fdr_threshold = fdr_threshold,
      n_tested = sum(tested),
      n_significant = sum(significant),
      n_significant_increasing =
        sum(significant & statistic > 0, na.rm = TRUE),
      n_significant_decreasing =
        sum(significant & statistic < 0, na.rm = TRUE)
    )
  })
)

# -------------------------------------------------------------------------
# Pairwise overlap, restricted to CpGs tested in both analyses
# -------------------------------------------------------------------------

analysis_pairs <- combn(
  names(input_files),
  2,
  simplify = FALSE
)

pairwise_summary <- rbindlist(
  lapply(analysis_pairs, function(pair) {

    a <- pair[[1]]
    b <- pair[[2]]

    jointly_tested <-
      overlap[[paste0(a, "_tested")]] &
      overlap[[paste0(b, "_tested")]]

    significant_a <- overlap[[paste0(a, "_significant")]]
    significant_b <- overlap[[paste0(b, "_significant")]]

    shared <- jointly_tested & significant_a & significant_b

    significant_union <- jointly_tested &
      (significant_a | significant_b)

    sign_a <- sign(overlap[[paste0(a, "_stat")]])
    sign_b <- sign(overlap[[paste0(b, "_stat")]])

    data.table(
      analysis_a = a,
      analysis_b = b,
      n_jointly_tested = sum(jointly_tested),
      n_significant_a_among_jointly_tested =
        sum(jointly_tested & significant_a),
      n_significant_b_among_jointly_tested =
        sum(jointly_tested & significant_b),
      n_shared_significant = sum(shared),
      n_shared_same_direction =
        sum(shared & sign_a == sign_b, na.rm = TRUE),
      n_shared_opposite_direction =
        sum(shared & sign_a * sign_b < 0, na.rm = TRUE),
      jaccard_among_jointly_tested = if (sum(significant_union) > 0L) {
        sum(shared) / sum(significant_union)
      } else {
        NA_real_
      }
    )
  })
)

# -------------------------------------------------------------------------
# Summarize significance patterns
# -------------------------------------------------------------------------

# Distinguishes loci tested in all analyses from those tested in fewer.
pattern_counts <- overlap[
  ,
  .(n_cpg = .N),
  by = .(
    n_analyses_tested,
    significance_pattern
  )
][
  order(-n_analyses_tested, significance_pattern)
]

# This is the directly comparable three-analysis feature universe.
common_tested <- overlap[
  n_analyses_tested == 3L
]

shared_all_three <- overlap[
  n_analyses_significant == 3L
]

# -------------------------------------------------------------------------
# Save TSV outputs
# -------------------------------------------------------------------------

outputs <- list(
  analysis_summary = analysis_summary,
  pairwise_overlap_summary = pairwise_summary,
  significance_pattern_counts = pattern_counts,
  all_cpg_overlap = overlap,
  significant_in_any_analysis = overlap[n_analyses_significant > 0L],
  common_tested_cpgs = common_tested,
  significant_in_all_three = shared_all_three
)

for (output_name in names(outputs)) {
  fwrite(
    outputs[[output_name]],
    file.path(output_dir, paste0(output_name, ".tsv")),
    sep = "\t",
    na = "NA"
  )
}

cat("\nIndividual analyses:\n")
print(analysis_summary)

cat("\nPairwise overlaps among jointly tested CpGs:\n")
print(pairwise_summary)

cat("\nSignificance patterns:\n")
print(pattern_counts)

cat(
  "\nCpGs tested in all three analyses: ",
  nrow(common_tested),
  "\nCpGs significant in all three analyses: ",
  nrow(shared_all_three),
  "\n",
  sep = ""
)

# -------------------------------------------------------------------------
# UpSet plot: significant CpG overlap among jointly tested loci
# -------------------------------------------------------------------------

library(ggplot2)
library(ComplexUpset)

upset_data <- as.data.frame(
  overlap[
    n_analyses_tested == 3L &
      n_analyses_significant > 0L,
    .(
      RN = rn_significant,
      Pseudopalisading = pseudopalisading_significant,
      Combined = combined_significant
    )
  ]
)

if (nrow(upset_data) == 0L) {

  message(
    "No significant CpGs among loci tested in all three analyses; ",
    "UpSet plot not generated."
  )

} else {

  p_upset <- ComplexUpset::upset(
    upset_data,
    intersect = c("RN", "Pseudopalisading", "Combined"),
    name = "Analysis",
    min_size = 1,
    sort_sets = FALSE,
    width_ratio = 0.25,
    base_annotations = list(
      "Significant CpGs" =
        ComplexUpset::intersection_size(counts = FALSE) +
        labs(y = "Significant CpGs")
    ),
    themes = list(
      default = theme_classic(base_size = 12)
    )
  )

  # Display on the active graphics device in an interactive R session.
  if (interactive()) {
    print(p_upset)
  }

  ggsave(
    filename = file.path(
      output_dir,
      "continuous_necrosis_upset.png"
    ),
    plot = p_upset,
    width = 8,
    height = 5,
    units = "in",
    dpi = 300,
    bg = "white"
  )

  message(
    "Saved: ",
    file.path(output_dir, "continuous_necrosis_upset.png")
  )
}
