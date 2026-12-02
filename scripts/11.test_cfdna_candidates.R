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
