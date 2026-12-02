library(data.table)

# -------------------------------------------------------------------------
# Export tissue-discovered CpGs for targeted cfDNA assessment
#
# Coordinates remain in the original GBMatch representation.
# This script does not assume a genome assembly or convert coordinates.
# -------------------------------------------------------------------------

output_dir <- "results/cfdna_validation"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

fdr_threshold <- 0.05

inputs <- data.table(
  analysis = c(
    "rn_diagnosis",
    "rn_vs_neither",
    "rn_vs_pseudopalisading",
    "pseudopalisading_vs_neither",
    "high_necrosis_rn_vs_neither",
    "high_necrosis_rn_vs_pseudopalisading",
    "high_necrosis_pseudopalisading_vs_neither",
    "continuous_rn",
    "continuous_pseudopalisading",
    "continuous_combined"
  ),
  analysis_type = c(
    rep("categorical", 7),
    rep("continuous", 3)
  ),
  filename = c(
    file.path(
      "results/differential_methylation",
      c(
        "radnec_diagnosis_vs_recurrent.tsv",
        "radnec_vs_neither.tsv",
        "radnec_vs_pseudopalisading.tsv",
        "pseudopalisading_vs_neither.tsv",
        "high_necrosis_radnec_vs_neither.tsv",
        "high_necrosis_radnec_vs_pseudopalisading.tsv",
        "high_necrosis_pseudopalisading_vs_neither.tsv"
      )
    ),
    file.path(
      "results/continuous_necrosis",
      c(
        "rn_exclusive_with_zeros_continuous_necrosis.tsv",
        "pseudopalisading_exclusive_with_zeros_continuous_necrosis.tsv",
        "combined_measured_necrosis_continuous_necrosis.tsv"
      )
    )
  )
)

missing_files <- inputs[!file.exists(filename), filename]

if (length(missing_files) > 0L) {
  stop(
    "Missing tissue result files:\n",
    paste(missing_files, collapse = "\n")
  )
}

candidate_tables <- vector("list", nrow(inputs))
count_tables <- vector("list", nrow(inputs))

for (i in seq_len(nrow(inputs))) {

  dat <- fread(inputs$filename[i])
  analysis_type <- inputs$analysis_type[i]

  if (!"fdr" %in% names(dat) && "fdrs" %in% names(dat)) {
    setnames(dat, "fdrs", "fdr")
  }

  p_column <- if (analysis_type == "categorical") "pval" else "pvals"
  direction_column <- if (analysis_type == "categorical") "diff" else "stat"

  required <- c(
    "chr",
    "pos",
    "fdr",
    p_column,
    direction_column
  )

  if (!all(required %in% names(dat))) {
    stop(
      "Missing columns in ", inputs$filename[i], ": ",
      paste(setdiff(required, names(dat)), collapse = ", ")
    )
  }

  stopifnot(
    !anyNA(dat$chr),
    !anyNA(dat$pos),
    !anyDuplicated(dat, by = c("chr", "pos"))
  )

  significant <- is.finite(dat[[p_column]]) &
    is.finite(dat$fdr) &
    is.finite(dat[[direction_column]]) &
    dat$fdr < fdr_threshold

  selected <- dat[significant]

  candidate_tables[[i]] <- data.table(
    source_chr = selected$chr,
    source_pos = selected$pos,
    discovery_analysis = rep(inputs$analysis[i], nrow(selected)),
    analysis_type = rep(analysis_type, nrow(selected)),
    tissue_pvalue = selected[[p_column]],
    tissue_fdr = selected$fdr,

    # DSS two-group diff: group 1 minus group 2, on the 0-1 scale.
    tissue_methylation_difference = if (analysis_type == "categorical") {
      selected$diff
    } else {
      rep(NA_real_, nrow(selected))
    },

    # Continuous DSS statistic is not a raw methylation effect size.
    tissue_continuous_statistic = if (analysis_type == "continuous") {
      selected$stat
    } else {
      rep(NA_real_, nrow(selected))
    },

    tissue_direction = sign(selected[[direction_column]])
  )

  count_tables[[i]] <- data.table(
    discovery_analysis = inputs$analysis[i],
    analysis_type = analysis_type,
    n_valid_tests = sum(is.finite(dat[[p_column]])),
    n_significant_cpgs = sum(significant)
  )
}

# One row per significant CpG per discovery analysis.
candidate_membership <- rbindlist(candidate_tables)

# One row per unique coordinate, regardless of how many analyses identified it.
candidate_loci <- candidate_membership[
  ,
  .(
    n_discovery_analyses = uniqueN(discovery_analysis),
    discovery_analyses = paste(
      sort(unique(discovery_analysis)),
      collapse = ";"
    )
  ),
  by = .(source_chr, source_pos)
]

setorder(candidate_membership, source_chr, source_pos, discovery_analysis)
setorder(candidate_loci, source_chr, source_pos)

candidate_counts <- rbindlist(count_tables)

fwrite(
  candidate_membership,
  file.path(output_dir, "tissue_candidate_membership.tsv"),
  sep = "\t",
  na = "NA"
)

fwrite(
  candidate_loci,
  file.path(output_dir, "tissue_candidate_loci.tsv"),
  sep = "\t"
)

fwrite(
  candidate_counts,
  file.path(output_dir, "tissue_candidate_counts.tsv"),
  sep = "\t"
)

# Record the precise input files used to define the candidates.
input_manifest <- copy(inputs)

input_manifest[
  ,
  md5 := unname(tools::md5sum(filename))
]

fwrite(
  input_manifest,
  file.path(output_dir, "tissue_candidate_input_manifest.tsv"),
  sep = "\t"
)

print(candidate_counts)

cat(
  "\nUnique candidate CpGs: ",
  format(nrow(candidate_loci), big.mark = ","),
  "\n",
  sep = ""
)
