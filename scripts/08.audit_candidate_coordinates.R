library(data.table)
library(Rsamtools)
library(GenomicRanges)

# -------------------------------------------------------------------------
# Usage:
# Rscript scripts/08.audit_candidate_coordinates.R /path/to/hg38.fa
#
# Use the reference FASTA used for EM-seq alignment.
# An uncompressed FASTA is recommended.
# -------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1L) {
  stop(
    "Usage: Rscript scripts/08.audit_candidate_coordinates.R ",
    "/path/to/hg38.fa"
  )
}

reference_fasta <- normalizePath(args[[1]], mustWork = TRUE)

output_dir <- "results/cfdna_validation"

candidate_file <- file.path(
  output_dir,
  "tissue_candidate_loci.tsv"
)

if (!file.exists(candidate_file)) {
  stop("Missing candidate file: ", candidate_file)
}

# -------------------------------------------------------------------------
# Read frozen tissue candidates
# -------------------------------------------------------------------------

candidates <- fread(candidate_file)

stopifnot(
  all(c("source_chr", "source_pos") %in% names(candidates)),
  nrow(candidates) > 0L,
  !anyNA(candidates$source_chr),
  !anyNA(candidates$source_pos),
  all(is.finite(candidates$source_pos)),
  all(candidates$source_pos >= 1),
  all(candidates$source_pos == floor(candidates$source_pos)),
  !anyDuplicated(candidates, by = c("source_chr", "source_pos"))
)

# -------------------------------------------------------------------------
# Index the reference if necessary
# -------------------------------------------------------------------------

if (!file.exists(paste0(reference_fasta, ".fai"))) {
  Rsamtools::indexFa(reference_fasta)
}

reference_index <- Rsamtools::scanFaIndex(reference_fasta)

reference_contigs <- data.table(
  reference_chr = as.character(seqnames(reference_index)),
  contig_length = width(reference_index)
)

# Allow simple chr-prefix differences, without changing genomic positions.
contig_key <- function(x) {
  x <- sub("^chr", "", x)
  x[x == "M"] <- "MT"
  x
}

reference_contigs[
  ,
  contig_key := contig_key(reference_chr)
]

if (anyDuplicated(reference_contigs$contig_key)) {
  stop(
    "Reference contig names become ambiguous after chr-prefix normalization."
  )
}

candidates[
  ,
  contig_key := contig_key(source_chr)
]

audit <- merge(
  candidates,
  reference_contigs,
  by = "contig_key",
  all.x = TRUE,
  sort = FALSE
)

# -------------------------------------------------------------------------
# Check CpG starts at source_pos - 1, source_pos, and source_pos + 1
#
# These are diagnostic checks, not coordinate corrections.
# -------------------------------------------------------------------------

checks <- rbindlist(
  lapply(c(-1L, 0L, 1L), function(offset) {

    dat <- audit[
      ,
      .(
        source_chr,
        source_pos,
        reference_chr,
        contig_length
      )
    ]

    dat[
      ,
      `:=`(
        offset = offset,
        query_start = source_pos + offset
      )
    ]

    dat[
      ,
      queryable := !is.na(reference_chr) &
        query_start >= 1 &
        query_start + 1 <= contig_length
    ]

    dat[, dinucleotide := NA_character_]

    valid_rows <- which(dat$queryable)

    if (length(valid_rows) > 0L) {

      query_ranges <- GRanges(
        seqnames = dat$reference_chr[valid_rows],
        ranges = IRanges(
          start = dat$query_start[valid_rows],
          width = 2L
        )
      )

      sequences <- Rsamtools::scanFa(
        reference_fasta,
        param = query_ranges
      )

      set(
        dat,
        i = valid_rows,
        j = "dinucleotide",
        value = toupper(as.character(sequences))
      )
    }

    dat[
      ,
      is_cpg := !is.na(dinucleotide) & dinucleotide == "CG"
    ]

    dat
  })
)

# -------------------------------------------------------------------------
# Summarize coordinate compatibility
# -------------------------------------------------------------------------

offset_summary <- checks[
  ,
  .(
    n_candidates = .N,
    n_queryable = sum(queryable),
    n_cpg_matches = sum(is_cpg),
    fraction_queryable_matching_cpg = if (sum(queryable) > 0L) {
      sum(is_cpg) / sum(queryable)
    } else {
      NA_real_
    }
  ),
  by = offset
][order(offset)]

print(offset_summary)

# Wide per-locus report for inspection.
contexts <- dcast(
  checks,
  source_chr + source_pos ~ offset,
  value.var = "dinucleotide"
)

setnames(
  contexts,
  old = c("-1", "0", "1"),
  new = c(
    "sequence_starting_pos_minus_1",
    "sequence_starting_at_pos",
    "sequence_starting_pos_plus_1"
  )
)

locus_audit <- merge(
  candidates,
  contexts,
  by = c("source_chr", "source_pos"),
  all.x = TRUE,
  sort = FALSE
)

# -------------------------------------------------------------------------
# Save diagnostics and provenance
# -------------------------------------------------------------------------

fwrite(
  offset_summary,
  file.path(output_dir, "coordinate_offset_summary.tsv"),
  sep = "\t"
)

fwrite(
  locus_audit,
  file.path(output_dir, "candidate_coordinate_audit.tsv"),
  sep = "\t",
  na = "NA"
)

fwrite(
  checks,
  file.path(output_dir, "candidate_coordinate_checks_long.tsv"),
  sep = "\t",
  na = "NA"
)

writeLines(
  c(
    paste("Reference FASTA:", reference_fasta),
    paste(
      "Reference FASTA index MD5:",
      unname(tools::md5sum(paste0(reference_fasta, ".fai")))
    ),
    paste(
      "Candidate file MD5:",
      unname(tools::md5sum(candidate_file))
    ),
    "Coordinates were inspected but not modified."
  ),
  file.path(output_dir, "coordinate_audit_provenance.txt")
)

cat("\nCoordinate audit complete; no coordinates were changed.\n")
