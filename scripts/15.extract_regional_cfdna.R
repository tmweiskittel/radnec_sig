library(data.table)
library(Rsamtools)
library(GenomicRanges)

# Run from radnec_sig after script 14 and the earlier cfDNA extraction.
# Usage: Rscript scripts/15.extract_regional_cfdna.R reference.fa [fdr|nominal]
# Candidate selection is performed ONLY in tissue, separately for each model.
# fdr: tissue BH <0.05 (default). nominal: tissue unadjusted P <0.05.
# Both modes use the union across the ten tissue models, retaining membership.
# No minimum contributing-CpG filter is added. A one-CpG region is retained.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L) {
  stop('Usage: Rscript scripts/15.extract_regional_cfdna.R reference.fa [fdr|nominal]')
}
reference <- normalizePath(args[1], mustWork = TRUE)
selection <- if (length(args) == 2L) args[2] else 'fdr'
if (!selection %in% c('fdr', 'nominal')) stop('Selection must be fdr or nominal')
root <- file.path('results/regional_cfdna', paste0('tissue_', selection, '05'))
dir.create(root, recursive = TRUE, showWarnings = FALSE)
manifest_file <- 'results/cfdna_validation/cfdna_sample_manifest.tsv'
samples <- fread(manifest_file)
stopifnot(all(c('sample','compartment','condition','local_db') %in% names(samples)),
          !anyDuplicated(samples$sample), !anyNA(samples$sample),
          all(samples$compartment %in% c('CSF','Plasma')), !anyNA(samples$condition))
missing_db <- samples[!file.exists(local_db) | !file.exists(paste0(local_db,'.tbi'))]
if (nrow(missing_db)) {
  print(missing_db[, .(sample, local_db)])
  stop('Missing full per-sample database/index. Restore the files before extraction.')
}
fwrite(samples, file.path(root,'samples.tsv'), sep='\t')
if (!file.exists(paste0(reference,'.fai'))) Rsamtools::indexFa(reference)
fasta_index <- Rsamtools::scanFaIndex(reference)
reference_lengths <- setNames(width(fasta_index), as.character(seqnames(fasta_index)))

# Always use the actual exported tissue annotations; do not regenerate windows.
for (dataset in c('tiles_5kb','promoters')) {
  tissue_dir <- file.path('results/regional', dataset)
  out <- file.path(root, dataset)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  summary_file <- file.path(tissue_dir,'summary.tsv')
  if (!file.exists(summary_file)) stop('Finish script 14 first: ', summary_file)
  model_names <- fread(summary_file)$analysis
  if (length(model_names) != 10L || anyDuplicated(model_names)) {
    stop('Expected ten completed tissue models in ', summary_file)
  }
  regions <- fread(file.path(tissue_dir,'region_annotation.tsv'))
  stopifnot(all(c('regionID','chr','start','end') %in% names(regions)),
            !anyDuplicated(regions$regionID))
  membership <- rbindlist(lapply(model_names, function(model) {
    d <- fread(file.path(tissue_dir,paste0(model,'.tsv')))
    stopifnot(all(c('regionID','effect_beta','pvalue','fdr') %in% names(d)),
              !anyDuplicated(d$regionID))
    score <- if (selection == 'fdr') d$fdr else d$pvalue
    d <- d[which(is.finite(score) & score < 0.05)]
    d[, .(regionID, tissue_analysis = model,
          tissue_effect_beta = effect_beta,
          tissue_pvalue = pvalue, tissue_fdr = fdr)]
  }))
  fwrite(membership,file.path(out,'tissue_candidate_membership.tsv'),sep='\t')
  targets <- regions[regionID %in% membership$regionID]
  setorder(targets, chr, start, end, regionID)
  fwrite(targets,file.path(out,'candidate_regions.tsv'),sep='\t')
  cat('\n',dataset,': ',nrow(targets),' unique tissue-selected regions\n',sep='')
  if (!nrow(targets)) {
    cat('No tissue candidates under this selection rule; skipping dataset.\n')
    next
  }
  stopifnot(!anyNA(targets$chr), !anyNA(targets$start), !anyNA(targets$end),
            all(targets$start >= 0), all(targets$end >= targets$start))
  if (any(!targets$chr %in% names(reference_lengths))) {
    stop('Target contigs missing from reference; resolve naming before extraction.')
  }
  # Coordinates were exported from native region objects, not a BED export.
  # Preserve the native inclusive endpoints (including overlapping boundaries).
  # Coordinate 0 has no reference base and is clipped to 1, not shifted by +1.
  target_gr <- GRanges(targets$chr,
    IRanges(pmax(1L,targets$start), targets$end))
  stopifnot(all(end(target_gr) <= reference_lengths[as.character(seqnames(target_gr))]))
  # Include the paired G immediately beyond a target endpoint when applicable.
  query_gr <- GRanges(targets$chr, IRanges(
    start(target_gr),
    pmin(end(target_gr)+1L,reference_lengths[targets$chr])))
  query_gr <- GenomicRanges::reduce(query_gr)
  if (dataset == 'tiles_5kb') {
    warning('Tissue tiles excluded repeats. cfDNA uses full tile boundaries without that original repeat mask; results are exploratory regional assessments.')
  }

  all_regional <- list()
  availability <- vector('list', nrow(samples))
  for (i in seq_len(nrow(samples))) {
    sample_id <- samples$sample[i]
    cat('Extracting ',dataset,' ',i,'/',nrow(samples),': ',sample_id,'\n',sep='')
    tab <- TabixFile(samples$local_db[i])
    query <- query_gr[as.character(seqnames(query_gr)) %in% seqnamesTabix(tab)]
    records <- if (length(query)) unique(unlist(
      scanTabix(tab,param=query),use.names=FALSE)) else character()
    n_regions <- 0L
    if (length(records)) {
      d <- fread(text=paste(records,collapse='\n'), header=FALSE)
      if (ncol(d) != 7L) stop('Unexpected methylRawDB schema: ',sample_id)
      setnames(d,c('chr','pos','end','strand','coverage','numCs','numTs'))
      stopifnot(!anyNA(d), all(d$pos==d$end), all(d$coverage>0),
                all(d$numCs>=0), all(d$numTs>=0),
                all(d$coverage==d$numCs+d$numTs),
                all(d$strand %in% c('+','-')),
                !anyDuplicated(d,by=c('chr','pos','strand')))
      # Prior CpG audit established + at C and - at G. Check all new sites
      # against the same reference instead of assuming the audit generalizes.
      d[, cpg_pos := ifelse(strand=='-',pos-1L,pos)]
      d <- d[cpg_pos>=1 & cpg_pos+1L<=reference_lengths[chr]]
      if (nrow(d)) {
        context <- as.character(scanFa(reference,param=GRanges(
          d$chr,IRanges(d$cpg_pos,width=2L))))
        if (any(toupper(context)!='CG')) {
          stop('Non-CpG records after strand normalization in ',sample_id)
        }
        # Collapse strands by counts, then weight each CpG equally in a region.
        cpg <- d[, .(methylated=sum(as.numeric(numCs)),
                     coverage=sum(as.numeric(coverage))),by=.(chr,cpg_pos)]
        cpg <- cpg[coverage>=5]
        cpg[, methyl:=methylated/coverage]
        if (nrow(cpg)) {
          hits <- findOverlaps(
            GRanges(cpg$chr,IRanges(cpg$cpg_pos,width=1L)),
            target_gr,ignore.strand=TRUE)
          if (length(hits)) {
            matched <- cpg[queryHits(hits)]
            matched[, regionID:=targets$regionID[subjectHits(hits)]]
            r <- matched[, .(
              methyl=mean(methyl), n_cpg=.N,
              methylated_reads=sum(methylated), total_reads=sum(coverage)
            ),by=regionID]
            r[, `:=`(sample=sample_id,compartment=samples$compartment[i],
                     condition=samples$condition[i])]
            n_regions <- nrow(r)
            all_regional[[length(all_regional)+1L]] <- r
          }
        }
      }
    }
    availability[[i]] <- data.table(
      sample=sample_id, compartment=samples$compartment[i],
      condition=samples$condition[i], n_candidate_regions=nrow(targets),
      n_regions_observed=n_regions)
  }
  if (length(all_regional)) {
    regional <- rbindlist(all_regional)
  } else {
    regional <- data.table(regionID=integer(),methyl=numeric(),n_cpg=integer(),
      methylated_reads=numeric(),total_reads=numeric(),sample=character(),
      compartment=character(),condition=character())
  }
  fwrite(regional,file.path(out,'sample_region_methylation.tsv'),sep='\t')
  coverage <- rbindlist(availability)
  fwrite(coverage,file.path(out,'sample_availability.tsv'),sep='\t')
  print(coverage[,.(n_samples=.N,
    median_regions=as.numeric(median(n_regions_observed)),
    min_regions=min(n_regions_observed),max_regions=max(n_regions_observed)),
    by=.(compartment,condition)])
  writeLines(c(
    paste('Candidate selection: tissue',selection,'<0.05; union of ten tissue analyses.'),
    'No candidates selected using cfDNA group differences.',
    'Native exported region endpoints retained as inclusive genomic coordinates.',
    'Mean of CpG dyad methylation fractions; dyads strand-collapsed by counts.',
    'CpG coverage >=5, subject to prior per-strand filtering in existing databases.',
    'At least one observed CpG defines an available regional measurement.',
    'No new minimum-CpG filter; number of contributing CpGs retained.',
    'No original repeat mask applied in cfDNA; tissue tiles excluded repeats.',
    'Tissue and cfDNA can sample different CpGs within the same boundary.',
    paste('Reference:',reference),
    paste('Sample manifest MD5:',unname(tools::md5sum(manifest_file)))
  ),file.path(out,'extraction_settings.txt'))
}
capture.output(sessionInfo(),file=file.path(root,'extraction_sessionInfo.txt'))
cat('\nRegional extraction complete. Next run script 16.\n')
