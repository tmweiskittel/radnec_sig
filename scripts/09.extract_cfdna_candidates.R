library(data.table)
library(yaml)
library(Rsamtools)
library(GenomicRanges)

# -------------------------------------------------------------------------
# Usage:
# Rscript scripts/09.extract_cfdna_candidates.R /path/to/tmw_analysis_emseq
#
# Run from the radnec_sig repository root.
# Missing per-sample databases and indexes are downloaded using gcloud.
# -------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1L) {
  stop(
    "Usage: Rscript scripts/09.extract_cfdna_candidates.R ",
    "/path/to/tmw_analysis_emseq"
  )
}

emseq_repo <- normalizePath(args[[1]], mustWork = TRUE)

output_dir <- "results/cfdna_validation"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

candidate_file <- file.path(output_dir, "tissue_candidate_loci.tsv")

# -------------------------------------------------------------------------
# Read the actual EM-seq configuration
# -------------------------------------------------------------------------

config <- yaml::read_yaml(
  file.path(emseq_repo, "config/config.yaml")
)

resolve_path <- function(path) {
  if (grepl("^/", path)) path else file.path(emseq_repo, path)
}

sample_locations <- fread(
  resolve_path(config$samples_csv),
  na.strings = c("", "NA")
)

sample_conditions <- fread(
  resolve_path(config$sample_contrasts_csv),
  na.strings = c("", "NA")
)

required_condition_columns <- c(
  "sample",
  "recurrpla_vs_primpla",
  "recurrpla_vs_trtpla",
  "recurrcsf_vs_primcsf",
  "recurrcsf_vs_trtcsf",
  "gbmpla_metpla",
  "gbmcsf_metcsf",
  "csf_pla"
)

stopifnot(
  all(c("sample", "gcs_sample_dir") %in% names(sample_locations)),
  all(required_condition_columns %in% names(sample_conditions)),
  !anyDuplicated(sample_locations$sample),
  !anyDuplicated(sample_conditions$sample)
)

# -------------------------------------------------------------------------
# Recover clinical labels without inferring diagnoses from sample IDs
#
# Preserve unclassified samples, but label their condition "Unclassified".
# Their methylation can be extracted without assigning a clinical group.
# -------------------------------------------------------------------------

condition_columns <- setdiff(
  required_condition_columns,
  c("sample", "csf_pla")
)

labels <- melt(
  sample_conditions,
  id.vars = "sample",
  measure.vars = condition_columns,
  variable.name = "source_contrast",
  value.name = "source_label",
  na.rm = TRUE
)

labels[
  ,
  condition := fcase(
    source_label %in% c("trtpla", "trtcsf"),
    "Radionecrosis",

    source_label %in% c("recurrpla", "recurrcsf"),
    "Recurrent GBM",

    source_label %in% c("primpla", "primcsf"),
    "Primary GBM",

    source_label %in% c("metpla", "metcsf"),
    "Metastasis",

    default = NA_character_
  )
]

labels <- unique(
  labels[!is.na(condition), .(sample, condition)]
)

conflicting_labels <- labels[, .N, by = sample][N > 1L]

if (nrow(conflicting_labels) > 0L) {
  print(conflicting_labels)
  stop("Conflicting clinical labels require review.")
}

sample_metadata <- merge(
  sample_conditions[, .(sample, csf_pla)],
  labels,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

sample_metadata[
  ,
  compartment := fcase(
    csf_pla == "pla", "Plasma",
    csf_pla == "csf", "CSF",
    default = NA_character_
  )
]

sample_metadata[
  is.na(condition),
  condition := "Unclassified"
]

sample_metadata <- merge(
  sample_metadata,
  sample_locations,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(
  !anyNA(sample_metadata$compartment),
  !anyNA(sample_metadata$gcs_sample_dir)
)

# -------------------------------------------------------------------------
# Construct local and bucket paths using the workflow convention
# -------------------------------------------------------------------------

local_db_dir <- file.path(
  resolve_path(config$workdir),
  "methylkit_db"
)

dir.create(local_db_dir, recursive = TRUE, showWarnings = FALSE)

sample_metadata[
  ,
  db_name := paste0(
    sample, ".",
    config$emseq_ref_name, ".",
    config$align_method,
    ".methyldackel.txt.bgz"
  )
]

sample_metadata[
  ,
  `:=`(
    local_db = file.path(local_db_dir, db_name),
    bucket_db = paste0(
      sub("/+$", "", gcs_sample_dir),
      "/",
      db_name
    )
  )
]

fwrite(
  sample_metadata,
  file.path(output_dir, "cfdna_sample_manifest.tsv"),
  sep = "\t"
)

cat("\nSamples by compartment and condition:\n")
print(
  sample_metadata[
    ,
    .(n_samples = .N),
    by = .(compartment, condition)
  ][order(compartment, condition)]
)

# -------------------------------------------------------------------------
# Download only missing files
# -------------------------------------------------------------------------

for (i in seq_len(nrow(sample_metadata))) {

  for (suffix in c("", ".tbi")) {

    destination <- paste0(sample_metadata$local_db[i], suffix)
    source <- paste0(sample_metadata$bucket_db[i], suffix)

    if (!file.exists(destination)) {

      if (!nzchar(Sys.which("gcloud"))) {
        stop("gcloud is required to download missing file: ", source)
      }

      cat("\nDownloading:", source, "\n")

      status <- system2(
        "gcloud",
        args = c(
          "storage", "cp",
          shQuote(source),
          shQuote(destination)
        )
      )

      if (status != 0L || !file.exists(destination)) {
        stop("Download failed: ", source)
      }
    }
  }
}

# -------------------------------------------------------------------------
# Read frozen tissue candidates
#
# The preceding reference audit confirmed source_pos is the CpG C.
# Query [C, G] while retaining original EM-seq positions and strand.
# -------------------------------------------------------------------------

candidates <- fread(candidate_file)

stopifnot(
  all(c("source_chr", "source_pos") %in% names(candidates)),
  nrow(candidates) > 0L,
  !anyNA(candidates$source_chr),
  !anyNA(candidates$source_pos),
  !anyDuplicated(candidates, by = c("source_chr", "source_pos"))
)

# Two-base CpG intervals do not overlap for distinct reference CpGs.
targets <- GRanges(
  seqnames = candidates$source_chr,
  ranges = IRanges(
    start = candidates$source_pos,
    width = 2L
  )
)

# A lookup retains which reference base each extracted row represents.
position_lookup <- rbindlist(list(
  candidates[
    ,
    .(
      chr = source_chr,
      emseq_pos = source_pos,
      source_chr,
      source_pos,
      reference_base = "C"
    )
  ],
  candidates[
    ,
    .(
      chr = source_chr,
      emseq_pos = source_pos + 1L,
      source_chr,
      source_pos,
      reference_base = "G"
    )
  ]
))

# -------------------------------------------------------------------------
# Extract indexed records without loading whole methylation databases
#
# methylRawDB records:
# chr, start, end, strand, coverage, numCs, numTs
# -------------------------------------------------------------------------

extracted <- list()
sample_qc <- vector("list", nrow(sample_metadata))

for (i in seq_len(nrow(sample_metadata))) {

  sample_id <- sample_metadata$sample[i]
  db_file <- sample_metadata$local_db[i]

  cat(
    "\nExtracting ",
    i, "/", nrow(sample_metadata),
    ": ", sample_id, "\n",
    sep = ""
  )

  tabix_file <- TabixFile(db_file)

  available_contigs <- Rsamtools::seqnamesTabix(tabix_file)

  query_targets <- targets[
    as.character(seqnames(targets)) %in% available_contigs
  ]

  lines <- if (length(query_targets) > 0L) {
    unique(unlist(
      Rsamtools::scanTabix(
        tabix_file,
        param = query_targets
      ),
      use.names = FALSE
    ))
  } else {
    character()
  }

  if (length(lines) == 0L) {

    sample_qc[[i]] <- data.table(
      sample = sample_id,
      n_candidates = nrow(candidates),
      n_candidates_with_records = 0L,
      n_records = 0L
    )

    next
  }

  dat <- fread(
    text = paste(lines, collapse = "\n"),
    header = FALSE
  )

  if (ncol(dat) != 7L) {
    stop(
      "Expected seven methylRawDB columns for ", sample_id,
      "; found ", ncol(dat),
      ". The database format needs inspection."
    )
  }

  setnames(
    dat,
    c(
      "chr", "emseq_pos", "end", "strand",
      "coverage", "numCs", "numTs"
    )
  )

  stopifnot(
    !anyNA(dat),
    all(dat$emseq_pos == dat$end),
    all(dat$strand %in% c("+", "-", "*")),
    all(dat$coverage > 0),
    all(dat$numCs >= 0),
    all(dat$numTs >= 0),
    all(dat$coverage == dat$numCs + dat$numTs),
    !anyDuplicated(dat, by = c("chr", "emseq_pos", "strand"))
  )

  dat <- merge(
    dat,
    position_lookup,
    by = c("chr", "emseq_pos"),
    all = FALSE,
    sort = FALSE
  )

  dat[
    ,
    `:=`(
      sample = sample_id,
      compartment = sample_metadata$compartment[i],
      condition = sample_metadata$condition[i],
      methylation_pct = 100 * numCs / coverage
    )
  ]

  # Diagnostic only: no shifting or strand aggregation is performed.
  dat[
    ,
    strand_position_pattern := paste(
      reference_base,
      strand,
      sep = ":"
    )
  ]

  extracted[[length(extracted) + 1L]] <- dat

  sample_qc[[i]] <- data.table(
    sample = sample_id,
    n_candidates = nrow(candidates),
    n_candidates_with_records = uniqueN(
      dat,
      by = c("source_chr", "source_pos")
    ),
    n_records = nrow(dat)
  )
}

if (length(extracted) == 0L) {
  stop(
    "No candidate records matched. Inspect contig names and database format."
  )
}

counts <- rbindlist(extracted)
sample_qc <- rbindlist(sample_qc)

sample_qc <- merge(
  sample_metadata[, .(sample, compartment, condition)],
  sample_qc,
  by = "sample",
  all.x = TRUE
)

strand_qc <- counts[
  ,
  .(
    n_records = .N,
    n_samples = uniqueN(sample),
    n_candidates = uniqueN(
      .SD,
      by = c("source_chr", "source_pos")
    )
  ),
  by = .(compartment, reference_base, strand)
]

# -------------------------------------------------------------------------
# Save extracted counts and audit summaries
#
# Missing sample/CpG records are absent, not zero methylation.
# -------------------------------------------------------------------------

setorder(counts, compartment, condition, sample, source_chr, source_pos)

fwrite(
  counts,
  file.path(output_dir, "cfdna_candidate_strand_counts.tsv"),
  sep = "\t"
)

fwrite(
  sample_qc,
  file.path(output_dir, "cfdna_candidate_sample_coverage.tsv"),
  sep = "\t"
)

fwrite(
  strand_qc,
  file.path(output_dir, "cfdna_candidate_strand_audit.tsv"),
  sep = "\t"
)

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "extraction_sessionInfo.txt")
)

cat("\nStrand/position audit:\n")
print(strand_qc)

cat("\nCandidate coverage by sample:\n")
print(sample_qc)

cat("\nExtraction complete. No statistical tests were performed.\n")
