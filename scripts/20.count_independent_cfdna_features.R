suppressPackageStartupMessages({library(data.table);library(Rsamtools);library(GenomicRanges);library(Biostrings)})

# Availability only: no model refitting, P values or FDR calculations.
# Run before the revised script 19:
# Rscript scripts/20.count_independent_cfdna_features.R reference.fa [chunk_bp]
# Independent means not filtered by significant tissue membership. Region
# definitions still come from the authors' full exported region annotations.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<1L || length(args)>2L) stop('Usage: Rscript scripts/20.count_independent_cfdna_features.R reference.fa [chunk_bp]')
reference <- normalizePath(args[1],mustWork=TRUE)
chunk_bp <- if(length(args)==2L) as.integer(args[2]) else 5000000L
stopifnot(length(chunk_bp)==1L,!is.na(chunk_bp),chunk_bp>=2L)
root <- 'results/cfdna_report/independent_availability'
dir.create(root,recursive=TRUE,showWarnings=FALSE)
# A failed rerun must not leave a usable completion stamp from an earlier run.
completed <- file.path(root,'COMPLETE')
if(file.exists(completed)) unlink(completed)
min_coverage <- 5L
manifest_path <- 'results/cfdna_validation/cfdna_sample_manifest.tsv'
samples <- fread(manifest_path)
stopifnot(all(c('sample','condition','compartment','local_db') %in% names(samples)),
  !anyDuplicated(samples$sample),!anyNA(samples$sample),!anyNA(samples$condition),
  all(samples$compartment %in% c('CSF','Plasma')))
conditions <- c('Radionecrosis','Recurrent GBM','Primary GBM')
samples <- samples[condition %in% conditions]
if(any(!file.exists(samples$local_db)|!file.exists(paste0(samples$local_db,'.tbi'))))
  stop('Full methylRawDBs/indexes listed in the sample manifest must be present. Targeted extracts cannot supply the independent denominator.')
contrasts <- data.table(comparison=c('rn_vs_recurrent','rn_vs_primary','recurrent_vs_primary'),
  group_1=c('Radionecrosis','Radionecrosis','Recurrent GBM'),group_2=c('Recurrent GBM','Primary GBM','Primary GBM'))
groups <- CJ(compartment=c('CSF','Plasma'),condition=conditions)
groups[,group_index:=.I]
groups <- merge(groups,samples[,.N,by=.(compartment,condition)],by=c('compartment','condition'),all.x=TRUE,sort=FALSE)
groups[is.na(N),N:=0L];setorder(groups,group_index)
if(any(groups$N<2L)) stop('All three conditions must have >=2 samples per compartment for these existing comparisons.')
samples[,group_index:=groups$group_index[match(paste(compartment,condition),paste(groups$compartment,groups$condition))]]
compartments <- data.table(compartment=c('CSF','Plasma'),cross_key=1L)
contrasts[,cross_key:=1L]
plans <- merge(compartments,contrasts,by='cross_key',allow.cartesian=TRUE)
plans[,cross_key:=NULL];contrasts[,cross_key:=NULL]
plans[,g1:=groups$group_index[match(paste(compartment,group_1),paste(groups$compartment,groups$condition))]]
plans[,g2:=groups$group_index[match(paste(compartment,group_2),paste(groups$compartment,groups$condition))]]
plans[,`:=`(n_group_1=groups$N[g1],n_group_2=groups$N[g2])]
plans[,`:=`(required_group_1=pmax(2L,ceiling(.5*n_group_1)),required_group_2=pmax(2L,ceiling(.5*n_group_2)))]

bases <- c(single_cpg='results/cfdna_validation',tiles_5kb='results/regional_cfdna/tissue_fdr05/tiles_5kb',promoters='results/regional_cfdna/tissue_fdr05/promoters')
paths <- manifest_path
member_list <- list()
for(ds in names(bases)) {
  path <- file.path(bases[[ds]],'tissue_candidate_membership.tsv');paths <- c(paths,path)
  m <- fread(path)
  if(ds=='single_cpg') {
    stopifnot(all(c('source_chr','source_pos','discovery_analysis') %in% names(m)))
    member_list[[ds]] <- unique(m[,.(dataset=ds,feature_id=paste(ds,source_chr,source_pos,sep=':'),chr=source_chr,pos=as.integer(source_pos))])
  } else {
    path <- file.path('results/regional',ds,'region_annotation.tsv');paths <- c(paths,path)
    r <- fread(path)
    stopifnot(all(c('regionID','chr','start','end') %in% names(r)),!anyDuplicated(r$regionID),
      !anyNA(r$chr),!anyNA(r$start),!anyNA(r$end),all(r$start>=0),all(r$end>=pmax(1L,r$start)))
    r[,feature_id:=paste(ds,regionID,sep=':')]
    member_list[[ds]] <- copy(r[regionID %in% m$regionID,.(dataset=ds,feature_id,chr,pos=as.integer(start))])
    if(!setequal(member_list[[ds]]$feature_id,unique(paste(ds,m$regionID,sep=':')))) stop('Membership regions missing in full annotation')
    assign(paste0('regions_',ds),r)
  }
}
members <- rbindlist(member_list)
stopifnot(!anyDuplicated(members,by=c('dataset','feature_id')))
if(!file.exists(paste0(reference,'.fai'))) indexFa(reference)
fi <- scanFaIndex(reference)
lens <- setNames(width(fi),as.character(seqnames(fi)))
# Use UCSC-style human GRCh38 sequences (including chrM, alternate and
# unplaced sequences), not lambda/pUC19 or viral spike-ins. No significance
# or tissue-CpG filter is used. Missing database contigs contribute no reads.
chromosomes <- names(lens)[grepl('^chr([0-9]+|X|Y|M)(_|$)|^chrUn(_|$)',names(lens))]
if(!length(chromosomes) || any(!members$chr %in% chromosomes)) stop('Reference/signature contigs do not match the declared human GRCh38 universe')
for(ds in c('tiles_5kb','promoters')) {
  r <- get(paste0('regions_',ds))
  if(any(!r$chr %in% chromosomes) || any(r$end>lens[r$chr])) stop('Full region annotation contains out-of-universe contigs/endpoints: ',ds)
}
paths <- unique(paths)
small_start <- data.table(path=paths,md5=unname(tools::md5sum(paths)))
large_paths <- unique(c(samples$local_db,paste0(samples$local_db,'.tbi'),reference,paste0(reference,'.fai')))
large_start <- data.table(path=normalizePath(large_paths),size_bytes=file.info(large_paths)$size,
  mtime_numeric=as.numeric(file.info(large_paths)$mtime))
tabs <- lapply(samples$local_db,TabixFile)
contigs <- lapply(tabs,seqnamesTabix)
count_summary <- CJ(dataset=names(bases),compartment=c('CSF','Plasma'),comparison=contrasts$comparison)
count_summary[,`:=`(n_cfdna_coverage_eligible_features=0L,n_cfdna_features_observed_any=0L)]
flag_rows <- list(); observed_rows <- list()
# Keep identities only for tissue candidates; full independent counts use all
# genomic CpGs and all author-defined regions BEFORE matching candidates.
record_counts <- function(ds,ids,counts_matrix) {
  for(k in seq_len(nrow(plans))) {
    p <- plans[k]
    pass <- counts_matrix[,p$g1]>=p$required_group_1 & counts_matrix[,p$g2]>=p$required_group_2
    observed <- counts_matrix[,p$g1]+counts_matrix[,p$g2]>0
    idx <- which(count_summary$dataset==ds & count_summary$compartment==p$compartment & count_summary$comparison==p$comparison)
    set(count_summary,idx,'n_cfdna_coverage_eligible_features',count_summary$n_cfdna_coverage_eligible_features[idx]+sum(pass))
    set(count_summary,idx,'n_cfdna_features_observed_any',count_summary$n_cfdna_features_observed_any[idx]+sum(observed))
    match_ids <- which(ids %in% members[dataset==ds,feature_id])
    if(length(match_ids)) flag_rows[[length(flag_rows)+1L]] <<- data.table(dataset=ds,feature_id=ids[match_ids],
      compartment=p$compartment,comparison=p$comparison,cfdna_coverage_eligible=pass[match_ids],
      n_observed_group_1=counts_matrix[match_ids,p$g1],n_observed_group_2=counts_matrix[match_ids,p$g2])
  }
}
fa <- FaFile(reference);open(fa)
for(chr_name in chromosomes) {
  if(!any(vapply(contigs,function(x) chr_name %in% x,logical(1)))) next
  cat('\nScanning full cfDNA availability: ',chr_name,'\n',sep='')
  seq <- scanFa(fa,param=GRanges(chr_name,IRanges(1L,lens[chr_name])))[[1]]
  cpg_reference_positions <- start(matchPattern('CG',toupper(seq),fixed=TRUE))
  rchr <- lapply(c('tiles_5kb','promoters'),function(ds) get(paste0('regions_',ds))[chr==chr_name])
  names(rchr) <- c('tiles_5kb','promoters')
  region_gr <- lapply(rchr,function(r) GRanges(r$chr,IRanges(pmax(1L,r$start),r$end)))
  region_presence <- lapply(rchr,function(r) matrix(FALSE,nrow(r),nrow(samples)))
  for(lo in seq.int(1L,lens[chr_name],by=chunk_bp)) {
    hi <- min(lo+chunk_bp-1L,lens[chr_name])
    # Add the terminal G for C-anchored CpGs at the chunk boundary.
    q <- GRanges(chr_name,IRanges(lo,min(hi+1L,lens[chr_name])))
    chunk_counts <- NULL
    for(i in seq_len(nrow(samples))) {
      if(!chr_name %in% contigs[[i]]) next
      lines <- unlist(scanTabix(tabs[[i]],param=q),use.names=FALSE)
      if(!length(lines)) next
      d <- fread(text=paste(lines,collapse='\n'),header=FALSE)
      if(ncol(d)!=7L) stop('Expected seven methylRawDB columns: ',samples$sample[i])
      setnames(d,c('chr','pos','end','strand','coverage','numCs','numTs'))
      stopifnot(!anyNA(d),all(d$chr==chr_name),all(d$pos==d$end),all(d$strand %in% c('+','-')),
        all(d$coverage>0),all(d$numCs>=0 & d$numTs>=0),all(d$coverage==d$numCs+d$numTs),
        !anyDuplicated(d,by=c('chr','pos','strand')))
      d[,cpg_pos:=ifelse(strand=='-',pos-1L,pos)]
      d <- d[cpg_pos>=lo & cpg_pos<=hi]
      if(!nrow(d)) next
      if(any(!d$cpg_pos %in% cpg_reference_positions)) stop('Non-CpG record after strand normalization: ',samples$sample[i],', ',chr_name)
      cpg <- d[,.(coverage=sum(as.numeric(coverage))),by=cpg_pos][coverage>=min_coverage]
      if(!nrow(cpg)) next
      # Aggregate prevalence directly, not via a huge sample x whole-genome matrix.
      g <- samples$group_index[i]
      z <- data.table(cpg_pos=cpg$cpg_pos)
      for(j in seq_len(nrow(groups))) set(z,j=paste0('g',j),value=rep(as.integer(j==g),nrow(z)))
      chunk_counts <- if(is.null(chunk_counts)) z else rbindlist(list(chunk_counts,z))[,lapply(.SD,sum),by=cpg_pos]
      cpg_gr <- GRanges(chr_name,IRanges(cpg$cpg_pos,width=1L))
      for(ds in names(region_gr)) {
        hits <- findOverlaps(cpg_gr,region_gr[[ds]],ignore.strand=TRUE)
        if(length(hits)) region_presence[[ds]][unique(subjectHits(hits)),i] <- TRUE
      }
    }
    if(!is.null(chunk_counts)) {
      matrix_counts <- as.matrix(chunk_counts[,paste0('g',seq_len(nrow(groups))),with=FALSE])
      record_counts('single_cpg',paste('single_cpg',chr_name,chunk_counts$cpg_pos,sep=':'),matrix_counts)
    }
    cat('  through ',hi,' / ',lens[chr_name],'\n',sep='')
  }
  for(ds in names(rchr)) {
    r <- rchr[[ds]]
    if(!nrow(r)) next
    cm <- matrix(vapply(seq_len(nrow(groups)),function(j) rowSums(region_presence[[ds]][,samples$group_index==j,drop=FALSE]),numeric(nrow(r))),nrow=nrow(r),ncol=nrow(groups))
    record_counts(ds,r$feature_id,cm)
  }
  rm(seq,cpg_reference_positions,region_presence,rchr,region_gr);gc(verbose=FALSE)
}
close(fa)
# Explicit zero coverage for tissue candidates not encountered in any file.
grid <- copy(members[,.(dataset,feature_id)]);grid[,cross_key:=1L]
ps <- plans[,.(compartment,comparison)];ps[,cross_key:=1L]
grid <- merge(grid,ps,by='cross_key',allow.cartesian=TRUE);grid[,cross_key:=NULL]
flags <- if(length(flag_rows)) rbindlist(flag_rows) else data.table(dataset=character(),feature_id=character(),
  compartment=character(),comparison=character(),cfdna_coverage_eligible=logical(),n_observed_group_1=integer(),n_observed_group_2=integer())
stopifnot(!anyDuplicated(flags,by=c('dataset','feature_id','compartment','comparison')))
flags <- merge(grid,flags,by=c('dataset','feature_id','compartment','comparison'),all.x=TRUE)
flags[is.na(cfdna_coverage_eligible),`:=`(cfdna_coverage_eligible=FALSE,n_observed_group_1=0L,n_observed_group_2=0L)]
count_summary[,universe_scope:=ifelse(dataset=='single_cpg','All observed human GRCh38 reference CpGs before tissue selection',
  'All regions in full author-exported region_annotation.tsv; not significance selected')]
write_tsv <- function(x,name) fwrite(x,file.path(root,name),sep='\t',na='NA')
write_tsv(count_summary,'cfdna_universe_counts.tsv');write_tsv(flags,'tissue_feature_coverage_eligibility.tsv')
write_tsv(plans,'comparison_requirements.tsv');write_tsv(samples,'samples.tsv')
if(!identical(small_start$md5,unname(tools::md5sum(small_start$path))) ||
   !identical(large_start$size_bytes,file.info(large_start$path)$size) ||
   !identical(large_start$mtime_numeric,as.numeric(file.info(large_start$path)$mtime)))
  stop('Inputs changed during the audit; rerun before using denominators')
write_tsv(small_start,'small_input_manifest.tsv')
write_tsv(large_start,'large_input_inventory.tsv')
outputs <- file.path(root,c('cfdna_universe_counts.tsv','tissue_feature_coverage_eligibility.tsv',
  'small_input_manifest.tsv','large_input_inventory.tsv','comparison_requirements.tsv','samples.tsv'))
write_tsv(data.table(path=outputs,md5=unname(tools::md5sum(outputs))),'output_manifest.tsv')
writeLines(c('Availability audit only. Coverage eligibility is not a valid-model-test guarantee or differential methylation.',
  'Independent cfDNA universe is counted before filtering by significant tissue membership.',
  'CpG scope: UCSC human GRCh38 chr1-22/X/Y/M plus alternate/unplaced chr sequences in the reference/databases; no lambda, pUC19 or viral spike-ins.',
  'Regions: ALL exported author-defined tiles/promoters, preserving regionID and native inclusive coordinates.',
  'Regions are tissue-defined feature boundaries, not an independent de novo tiling of the cfDNA genome.',
  'CpG strand-collapse by summed counts, dyad coverage >=5, subject to upstream per-strand filtering in existing databases.',
  'A region is measured if it contains >=1 such CpG in a sample; CpG composition may differ by sample.',
  'Coverage eligibility requires >=2 specimens and >=50% of EACH contrast group.',
  'No new tests or FDR adjustment; no change in original targeted testing family.',
  'Original tissue repeat mask is not applied to cfDNA; consistent with script 15.',
  'Large input identity recorded as size/mtime (not a cryptographic checksum); small inputs MD5 checked.',
  paste('Reference:',reference),paste('Chunk size:',chunk_bp)),file.path(root,'settings.txt'))
capture.output(sessionInfo(),file=file.path(root,'sessionInfo.txt'))
writeLines('Complete',completed)
print(count_summary)
cat('\nAvailability audit complete. Next rerun script 19, then upload.\n')
