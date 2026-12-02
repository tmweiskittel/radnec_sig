library(data.table)

# -------------------------------------------------------------------------
# Setup
# -------------------------------------------------------------------------

output_dir <- "results/cfdna_validation"
min_coverage <- 5L

counts <- fread(
  file.path(output_dir, "cfdna_candidate_strand_counts.tsv")
)

samples <- fread(
  file.path(output_dir, "cfdna_sample_manifest.tsv")
)

candidates <- fread(
  file.path(output_dir, "tissue_candidate_loci.tsv")
)

stopifnot(
  !anyDuplicated(samples$sample),
  !anyDuplicated(candidates, by = c("source_chr", "source_pos")),
  !anyDuplicated(
    counts,
    by = c("sample", "source_chr", "source_pos", "strand")
  ),
  all(counts$coverage == counts$numCs + counts$numTs),
  all(
    (counts$reference_base == "C" & counts$strand == "+") |
      (counts$reference_base == "G" & counts$strand == "-")
  )
)

# -------------------------------------------------------------------------
# Combine CpG strands within each sample
#
# Sum counts, not percentages. The coordinate remains the reference C.
# A single available strand is retained; both strands are not required.
# -------------------------------------------------------------------------

cpg_counts <- counts[
  ,
  .(
    methylated_reads = sum(as.numeric(numCs)),
    unmethylated_reads = sum(as.numeric(numTs)),
    coverage = sum(as.numeric(coverage)),
    n_strands_observed = uniqueN(strand)
  ),
  by = .(
    sample,
    source_chr,
    source_pos
  )
]

cpg_counts <- merge(
  cpg_counts,
  samples[, .(sample, compartment, condition)],
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(
  !anyNA(cpg_counts$compartment),
  !anyNA(cpg_counts$condition),
  all(
    cpg_counts$coverage ==
      cpg_counts$methylated_reads + cpg_counts$unmethylated_reads
  )
)

cpg_counts[
  ,
  `:=`(
    methylation_pct = 100 * methylated_reads / coverage,
    passes_coverage = coverage >= min_coverage
  )
]

fwrite(
  cpg_counts,
  file.path(output_dir, "cfdna_candidate_cpg_counts.tsv"),
  sep = "\t"
)

# -------------------------------------------------------------------------
# Sample-level coverage summary, including samples with no matches
# -------------------------------------------------------------------------

sample_coverage <- cpg_counts[
  ,
  .(
    n_candidates_observed = .N,
    n_candidates_passing = sum(passes_coverage),
    n_candidates_with_both_strands = sum(n_strands_observed == 2L),
    median_observed_coverage = median(coverage)
  ),
  by = sample
]

sample_coverage <- merge(
  samples[, .(sample, compartment, condition)],
  sample_coverage,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

for (column in c(
  "n_candidates_observed",
  "n_candidates_passing",
  "n_candidates_with_both_strands"
)) {
  set(
    sample_coverage,
    which(is.na(sample_coverage[[column]])),
    column,
    0L
  )
}

fwrite(
  sample_coverage,
  file.path(output_dir, "cfdna_dyad_sample_coverage.tsv"),
  sep = "\t",
  na = "NA"
)

# -------------------------------------------------------------------------
# Candidate prevalence within every compartment and clinical condition
#
# Denominators include every manifest sample in the relevant group,
# including samples with no matching candidate records.
# -------------------------------------------------------------------------

group_sizes <- samples[
  ,
  .(n_group_samples = .N),
  by = .(compartment, condition)
]

availability <- cpg_counts[
  passes_coverage == TRUE,
  .(n_samples_covered = uniqueN(sample)),
  by = .(
    source_chr,
    source_pos,
    compartment,
    condition
  )
]

# Construct all candidate/group combinations so zero coverage is explicit.
grid <- CJ(
  candidate_index = seq_len(nrow(candidates)),
  group_index = seq_len(nrow(group_sizes))
)

availability_grid <- cbind(
  candidates[
    grid$candidate_index,
    .(source_chr, source_pos)
  ],
  group_sizes[grid$group_index]
)

availability <- merge(
  availability_grid,
  availability,
  by = c("source_chr", "source_pos", "compartment", "condition"),
  all.x = TRUE,
  sort = FALSE
)

availability[
  is.na(n_samples_covered),
  n_samples_covered := 0L
]

availability[
  ,
  proportion_covered := n_samples_covered / n_group_samples
]

fwrite(
  availability,
  file.path(output_dir, "cfdna_candidate_group_availability.tsv"),
  sep = "\t"
)

# -------------------------------------------------------------------------
# Compact group-level summary
# -------------------------------------------------------------------------

group_summary <- availability[
  ,
  .(
    n_samples = unique(n_group_samples),
    n_candidates_total = .N,
    n_candidates_in_any_sample = sum(n_samples_covered > 0L),
    n_candidates_in_at_least_half = sum(proportion_covered >= 0.50),
    n_candidates_in_all_samples = sum(proportion_covered == 1)
  ),
  by = .(compartment, condition)
][order(compartment, condition)]

fwrite(
  group_summary,
  file.path(output_dir, "cfdna_candidate_group_summary.tsv"),
  sep = "\t"
)

cat("\nCandidate availability by compartment and condition:\n")
print(group_summary)

cat("\nPreparation complete. No differential tests were performed.\n")


library(data.table)

output_dir <- "results/cfdna_validation"
prevalence_threshold <- 0.50
minimum_samples <- 2L

availability <- fread(
  file.path(output_dir, "cfdna_candidate_group_availability.tsv")
)

contrasts <- data.table(
  contrast = c(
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

for (compartment_name in c("CSF", "Plasma")) {

  for (i in seq_len(nrow(contrasts))) {

    contrast <- contrasts[i]

    group_1_loci <- availability[
      compartment == compartment_name &
        condition == contrast$group_1 &
        proportion_covered >= prevalence_threshold &
        n_samples_covered >= minimum_samples,
      .(
        source_chr,
        source_pos,
        n_covered_group_1 = n_samples_covered
      )
    ]

    group_2_loci <- availability[
      compartment == compartment_name &
        condition == contrast$group_2 &
        proportion_covered >= prevalence_threshold &
        n_samples_covered >= minimum_samples,
      .(
        source_chr,
        source_pos,
        n_covered_group_2 = n_samples_covered
      )
    ]

    eligible <- merge(
      group_1_loci,
      group_2_loci,
      by = c("source_chr", "source_pos")
    )

    setorder(eligible, source_chr, source_pos)

    fwrite(
      eligible,
      file.path(
        output_dir,
        paste0(
          tolower(compartment_name),
          "_",
          contrast$contrast,
          "_eligible_cpgs.tsv"
        )
      ),
      sep = "\t"
    )

    summaries[[length(summaries) + 1L]] <- data.table(
      compartment = compartment_name,
      comparison = contrast$contrast,
      group_1 = contrast$group_1,
      group_2 = contrast$group_2,
      n_eligible_cpgs = nrow(eligible)
    )
  }
}

comparison_summary <- rbindlist(summaries)

print(comparison_summary)

fwrite(
  comparison_summary,
  file.path(output_dir, "cfdna_comparison_coverage_summary.tsv"),
  sep = "\t"
)
