library(data.table)
library(GenomicRanges)

# Run after scripts 18 and 20, from radnec_sig. No models or P values are changed.
# Script 20 supplies the FULL coverage-eligible cfDNA universe, not a tissue-targeted denominator.
# Usage: Rscript scripts/19.annotate_cfdna_loci.R [gencode.v47.annotation.gtf.gz]
args <- commandArgs(trailingOnly=TRUE)
if(length(args)>1L) stop('Usage: Rscript scripts/19.annotate_cfdna_loci.R [gencode.v47.annotation.gtf.gz]')
root <- 'results/cfdna_report'
if(!file.exists(file.path(root,'independent_availability','COMPLETE')))
  stop('Run scripts/20.count_independent_cfdna_features.R reference.fa first; a targeted extract cannot supply the independent cfDNA denominator.')
release <- 'GENCODE_v47_GRCh38.p14'
url <- 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz'
gtf <- if(length(args)) args[1] else 'resources/annotation/gencode.v47.annotation.gtf.gz'
loci_file <- file.path(root,'unique_positive_loci.tsv')
loci <- fread(loci_file)
stopifnot(all(c('feature_id','chr','start','end','dataset') %in% names(loci)),
  !anyDuplicated(loci$feature_id),!anyNA(loci$chr),
  all(loci$start>=0 & loci$end>=pmax(1L,loci$start)))
if(!file.exists(gtf)) {
  if(length(args)) stop('Supplied GTF does not exist: ',gtf)
  dir.create(dirname(gtf),recursive=TRUE,showWarnings=FALSE)
  options(timeout=max(600,getOption('timeout')))
  download.file(url,paste0(gtf,'.download'),mode='wb')
  if(!file.rename(paste0(gtf,'.download'),gtf)) stop('Could not finalize GTF download')
}
checksum <- unname(tools::md5sum(gtf))
checksum_file <- paste0(gtf,'.md5')
if(file.exists(checksum_file) && trimws(readLines(checksum_file,warn=FALSE)[1])!=checksum)
  stop('Cached GTF checksum changed; resolve reference provenance before proceeding')
cache <- paste0(gtf,'.genes.rds')
saved <- if(file.exists(cache)) readRDS(cache) else NULL
if(!is.null(saved) && identical(saved$gtf_md5,checksum)) {
  genes <- saved$genes
} else {
  con <- gzfile(gtf,'rt'); parts <- list(); headers <- character()
  repeat {
    lines <- readLines(con,n=100000L,warn=FALSE)
    if(!length(lines)) break
    headers <- c(headers,lines[startsWith(lines,'#')])
    x <- lines[!startsWith(lines,'#') & grepl('^[^\t]+\t[^\t]+\tgene\t',lines)]
    if(length(x)) parts[[length(parts)+1L]] <- fread(text=paste(x,collapse='\n'),sep='\t',header=FALSE,quote='')
  }
  close(con)
  if(!length(parts) || !any(grepl('GRCh38',headers)) ||
     !any(grepl('version 47|v47|release.?47',headers,ignore.case=TRUE)))
    stop('GTF must contain genes and establish GENCODE v47/GRCh38')
  raw <- rbindlist(parts); stopifnot(ncol(raw)==9L)
  attribute_value <- function(x,key) {
    h <- regmatches(x,regexec(paste0('(?:^|;[ ]*)',key,' "([^"]+)"'),x,perl=TRUE))
    vapply(h,function(a) if(length(a)>=2L) a[2] else NA_character_,character(1))
  }
  genes <- raw[,.(chr=V1,gene_start=as.integer(V4),gene_end=as.integer(V5),gene_strand=V7,
    gene_id_versioned=attribute_value(V9,'gene_id'),gene_name=attribute_value(V9,'gene_name'),
    gene_type=attribute_value(V9,'gene_type'))]
  genes[,gene_id:=sub('\\.[0-9]+$','',gene_id_versioned)]
  genes[,gene_tss:=ifelse(gene_strand=='+',gene_start,gene_end)]
  stopifnot(!anyNA(genes$gene_id),!anyDuplicated(genes$gene_id_versioned),all(genes$gene_strand %in% c('+','-')))
  saveRDS(list(gtf_md5=checksum,genes=genes),cache)
}
writeLines(checksum,checksum_file)

# Positional associations, not validated regulatory relationships.
gene_gr <- GRanges(genes$chr,IRanges(genes$gene_start,genes$gene_end))
promoter_gr <- GRanges(genes$chr,IRanges(
  pmax(1L,ifelse(genes$gene_strand=='+',genes$gene_tss-2000L,genes$gene_tss-500L)),
  ifelse(genes$gene_strand=='+',genes$gene_tss+500L,genes$gene_tss+2000L)))
loci[,annotation_start:=pmax(1L,start)]
query <- GRanges(loci$chr,IRanges(loci$annotation_start,loci$end))
rows <- list()
add_mapping <- function(q,g,relationship,dist) {
  if(!length(q)) return(invisible(NULL))
  z <- copy(genes[g])
  z[,`:=`(feature_id=loci$feature_id[q],relationship=relationship,
    distance_bp=as.numeric(dist),annotation_release=release)]
  rows[[length(rows)+1L]] <<- z
}
for(kind in c('gene_span_overlap','gene_boundary_promoter_overlap')) {
  h <- findOverlaps(query,if(kind=='gene_span_overlap') gene_gr else promoter_gr,ignore.strand=TRUE)
  add_mapping(queryHits(h),subjectHits(h),kind,rep(0,length(h)))
}
for(i in seq_len(nrow(loci))) {
  same_chr <- which(genes$chr==loci$chr[i])
  for(kind in c('nearest_gene_boundary_tss','nearest_protein_coding_gene_boundary_tss')) {
    idx <- same_chr
    if(kind=='nearest_protein_coding_gene_boundary_tss') idx <- idx[genes$gene_type[idx]=='protein_coding']
    if(!length(idx)) next
    dist <- pmax(loci$annotation_start[i]-genes$gene_tss[idx],genes$gene_tss[idx]-loci$end[i],0L)
    keep <- which(dist==min(dist))
    add_mapping(rep(i,length(keep)),idx[keep],kind,dist[keep])
  }
}
empty <- data.table(feature_id=character(),relationship=character(),distance_bp=numeric(),
  gene_id=character(),gene_id_versioned=character(),gene_name=character(),gene_type=character(),annotation_release=character())
mapping <- if(length(rows)) unique(rbindlist(rows)) else empty
setorder(mapping,feature_id,relationship,distance_bp,gene_id_versioned)
stopifnot(!anyDuplicated(mapping,by=c('feature_id','relationship','gene_id_versioned')))
annotated <- copy(loci)
annotated[,annotation_status:=ifelse(chr %in% genes$chr,'mapped_contig','contig_not_in_reference')]
for(kind in c('gene_span_overlap','gene_boundary_promoter_overlap',
              'nearest_gene_boundary_tss','nearest_protein_coding_gene_boundary_tss')) {
  selected <- mapping[relationship==kind]
  z <- if(nrow(selected)) selected[,.(genes=paste(sort(unique(paste0(
    ifelse(is.na(gene_name),gene_id,gene_name),' [',gene_id,']'))),collapse=';'),
    distance=min(distance_bp)),by=feature_id] else data.table(feature_id=character(),genes=character(),distance=numeric())
  annotated[,(kind):=z$genes[match(feature_id,z$feature_id)]]
  if(startsWith(kind,'nearest')) annotated[,(paste0(kind,'_distance_bp')):=z$distance[match(feature_id,z$feature_id)]]
}
annotated[,annotation_release:=release]
annotation_cols <- setdiff(names(annotated),c('dataset','chr','start','end','gene_name','ensG','tissue_analyses',
  'n_positive_findings','n_fdr_findings','positive_comparisons','fdr_comparisons'))
for(name in c('nominal_positive','fdr_positive')) {
  tab <- fread(file.path(root,paste0(name,'_results.tsv'))); before <- nrow(tab)
  tab <- merge(tab,annotated[,..annotation_cols],by='feature_id',all.x=TRUE,sort=FALSE)
  stopifnot(nrow(tab)==before,!anyDuplicated(tab,by=c('feature_id','analysis_id')),
    all(tab$feature_id %in% annotated$feature_id))
  fwrite(tab,file.path(root,paste0(name,'_annotated.tsv')),sep='\t',na='NA')
}
fwrite(annotated,file.path(root,'genes_by_positive_locus.tsv'),sep='\t',na='NA')
fwrite(mapping,file.path(root,'locus_gene_mapping.tsv'),sep='\t',na='NA')
fwrite(data.table(annotation_release=release,gtf_url=url,gtf_path=normalizePath(gtf),gtf_md5=checksum,
  loci_md5=unname(tools::md5sum(loci_file)),n_genes=nrow(genes),n_positive_features=nrow(loci)),
  file.path(root,'annotation_provenance.tsv'),sep='\t')
writeLines(c('Positional gene annotation only; none of these relationships establishes regulation.',
  'Supplied promoter gene_name/ensG assignments are preserved separately.',
  'Native endpoints retained; annotation_start clips coordinate 0 to 1. No BED shift.',
  'Gene overlap means gene-span overlap, not necessarily an exon.',
  'Promoter overlap: strand-aware 2000 bp upstream through 500 bp downstream of gene-boundary TSS, inclusive.',
  'Nearest TSS uses gene boundaries, not all alternative transcript TSSs; exact ties retained.',
  'Nearest genes have no distance cutoff; inspect distance before interpretation.',
  'All biotypes retained; nearest protein-coding gene also reported separately.',
  'Unmatched contigs flagged; fixed-release annotation may differ from live Ensembl lookups.'),
  file.path(root,'annotation_settings.txt'))
capture.output(sessionInfo(),file=file.path(root,'annotation_sessionInfo.txt'))
print(annotated[,.(n_features=.N),by=.(dataset,annotation_status)])

# -------------------------------------------------------------------------
# Concordance and pre-cfDNA exported-tissue-signature denominators.
# -------------------------------------------------------------------------
concordance <- local({
  out <- file.path(root,'concordance'); input_files <- character()
  read_input <- function(path) {
    if(!file.exists(path)) stop('Missing input: ',path)
    input_files <<- unique(c(input_files,path))
    fread(path,na.strings=c('NA',''))
  }
  need <- function(d,cols,path) {
    missing <- setdiff(cols,names(d))
    if(length(missing)) stop('Missing columns in ',path,': ',paste(missing,collapse=', '))
  }
  definitions <- data.table(
    canonical_analysis=c('rn_diagnosis','rn_vs_neither','rn_vs_pseudopalisading',
      'pseudopalisading_vs_neither','high_necrosis_rn_vs_neither','high_necrosis_rn_vs_pseudopalisading',
      'high_necrosis_pseudopalisading_vs_neither','continuous_rn','continuous_pseudopalisading','continuous_combined'),
    regional_analysis=c('radnec_diagnosis_vs_recurrent','radnec_vs_neither','radnec_vs_pseudopalisading',
      'pseudopalisading_vs_neither','high_necrosis_radnec_vs_neither','high_necrosis_radnec_vs_pseudopalisading',
      'high_necrosis_pseudopalisading_vs_neither','rn_exclusive_with_zeros',
      'pseudopalisading_exclusive_with_zeros','combined_measured_necrosis'),
    tissue_model_type=c(rep('categorical',7),rep('continuous',3)),
    tissue_positive_direction=c('Higher in RN diagnosis than recurrent tumor without annotated RN',
      'Higher in exclusive RN than neither','Higher in exclusive RN than exclusive pseudopalisading necrosis',
      'Higher in exclusive pseudopalisading necrosis than neither',
      'Higher in exclusive RN >=5% than neither (no cutoff on neither)',
      'Higher in exclusive RN >=5% than exclusive pseudopalisading >=5%',
      'Higher in exclusive pseudopalisading >=5% than neither (no cutoff on neither)',
      'Increasing with measured necrosis in exclusive RN plus all measured zeros',
      'Increasing with measured necrosis in exclusive pseudopalisading plus all measured zeros',
      'Increasing with measured necrosis in all specimens with measured necrosis'))
  result_file <- file.path(root,'all_tested_results.tsv'); r <- read_input(result_file)
  need(r,c('dataset','feature_id','analysis_id','compartment','comparison','group_1','group_2',
    'effect_beta','pvalue','targeted_fdr','valid_test','nominal_positive','fdr_positive'),result_file)
  stopifnot(nrow(r)>0L,!anyNA(r$feature_id),!anyNA(r$dataset),
    !anyDuplicated(r,by=c('dataset','feature_id','analysis_id')),
    is.logical(r$valid_test),is.logical(r$nominal_positive),is.logical(r$fdr_positive),
    !anyNA(r$valid_test),!anyNA(r$nominal_positive),!anyNA(r$fdr_positive))
  stopifnot(identical(r$valid_test,is.finite(r$pvalue)&r$pvalue>=0&r$pvalue<=1),
    identical(r$nominal_positive,r$valid_test&r$pvalue<.05),
    identical(r$fdr_positive,r$valid_test&is.finite(r$targeted_fdr)&r$targeted_fdr<.05))
  expected_groups <- data.table(comparison=c('rn_vs_recurrent','rn_vs_primary','recurrent_vs_primary'),
    expected_group_1=c('Radionecrosis','Radionecrosis','Recurrent GBM'),
    expected_group_2=c('Recurrent GBM','Primary GBM','Primary GBM'))
  g <- match(r$comparison,expected_groups$comparison)
  stopifnot(!anyNA(g),!anyNA(r$group_1),!anyNA(r$group_2),
    all(r$group_1==expected_groups$expected_group_1[g]),all(r$group_2==expected_groups$expected_group_2[g]),
    all(r$compartment %in% c('CSF','Plasma')))
  bases <- c(single_cpg='results/cfdna_validation',
    tiles_5kb='results/regional_cfdna/tissue_fdr05/tiles_5kb',promoters='results/regional_cfdna/tissue_fdr05/promoters')
  stopifnot(setequal(unique(r$dataset),names(bases)))
  manifest <- read_input(file.path(root,'report_input_manifest.tsv'))
  need(manifest,c('path','md5'),'report_input_manifest.tsv')
  memberships <- list()
  for(ds in names(bases)) {
    path <- file.path(bases[[ds]],'tissue_candidate_membership.tsv'); m <- read_input(path)
    j <- match(path,manifest$path)
    if(is.na(j)||is.na(manifest$md5[j])||unname(tools::md5sum(path))!=manifest$md5[j])
      stop('Membership changed since script 18 ran. Rerun 18 and 19 first: ',path)
    if(ds=='single_cpg') {
      need(m,c('source_chr','source_pos','discovery_analysis','tissue_methylation_difference',
        'tissue_continuous_statistic','tissue_direction','tissue_pvalue','tissue_fdr'),path)
      m[,feature_id:=paste('single_cpg',source_chr,source_pos,sep=':')]
      setnames(m,'discovery_analysis','tissue_analysis')
      idx <- match(m$tissue_analysis,definitions$canonical_analysis)
      if(anyNA(idx)) stop('Unknown CpG tissue analysis')
      continuous <- definitions$tissue_model_type[idx]=='continuous'
      effect <- m$tissue_methylation_difference; statistic <- m$tissue_continuous_statistic
      direction <- sign(ifelse(continuous,statistic,effect))
      if(any(!is.finite(direction))||anyNA(m$tissue_direction)||any(direction!=m$tissue_direction))
        stop('Missing or inconsistent tissue directions: ',path)
      measure <- ifelse(continuous,'Signed DSS Wald statistic (not effect size)',
        'Methylation fraction difference: group 1 minus group 2')
    } else {
      need(m,c('regionID','tissue_analysis','tissue_effect_beta','tissue_pvalue','tissue_fdr'),path)
      m[,feature_id:=paste(ds,regionID,sep=':')]
      idx <- match(m$tissue_analysis,definitions$regional_analysis)
      if(anyNA(idx)) stop('Unknown regional tissue analysis')
      continuous <- definitions$tissue_model_type[idx]=='continuous'
      effect <- m$tissue_effect_beta; statistic <- rep(NA_real_,nrow(m)); direction <- sign(effect)
      measure <- ifelse(continuous,'Methylation fraction slope per 10-percentage-point increase in necrosis',
        'Methylation fraction difference: group 1 minus group 2')
    }
    stopifnot(!anyDuplicated(m,by=c('feature_id','tissue_analysis')),!anyNA(m$feature_id),all(is.finite(direction)),
      all(is.finite(m$tissue_pvalue)&m$tissue_pvalue>=0&m$tissue_pvalue<.05),
      all(is.finite(m$tissue_fdr)&m$tissue_fdr>=0&m$tissue_fdr<.05))
    memberships[[ds]] <- data.table(dataset=ds,feature_id=m$feature_id,tissue_analysis=m$tissue_analysis,
      canonical_analysis=definitions$canonical_analysis[idx],tissue_model_type=definitions$tissue_model_type[idx],
      tissue_positive_direction=definitions$tissue_positive_direction[idx],tissue_effect_measure=measure,
      tissue_effect_beta=effect,tissue_wald_statistic=statistic,tissue_sign=direction,
      tissue_pvalue=m$tissue_pvalue,tissue_fdr=m$tissue_fdr)
  }
  m <- rbindlist(memberships)
  counts <- m[,.(n_memberships=.N),by=.(dataset,feature_id)]
  audit <- merge(unique(r[,.(dataset,feature_id)]),counts,by=c('dataset','feature_id'),all.x=TRUE)
  stopifnot(!anyNA(audit$n_memberships))
  expected_n <- sum(counts$n_memberships[match(paste(r$dataset,r$feature_id),paste(counts$dataset,counts$feature_id))])
  d <- merge(r,m,by=c('dataset','feature_id'),all.x=TRUE,allow.cartesian=TRUE,sort=FALSE)
  stopifnot(nrow(d)==expected_n,!anyDuplicated(d,by=c('dataset','feature_id','analysis_id','tissue_analysis')))
  setnames(d,c('effect_beta','pvalue','targeted_fdr'),c('cfdna_effect_beta','cfdna_pvalue','cfdna_targeted_fdr'))
  d[,`:=`(cfdna_sign=sign(cfdna_effect_beta),cfdna_effect_percentage_points=100*cfdna_effect_beta,
    tissue_effect_percentage_points=100*tissue_effect_beta)]
  scope <- function(canonical,comparison) {
    fcase(canonical=='rn_diagnosis' & comparison=='rn_vs_recurrent','matched_clinical_contrast',
      comparison %in% c('rn_vs_recurrent','rn_vs_primary') & canonical %in% c('rn_diagnosis','rn_vs_neither',
        'rn_vs_pseudopalisading','high_necrosis_rn_vs_neither','high_necrosis_rn_vs_pseudopalisading','continuous_rn'),
      'rn_related_cross_contrast_exploratory',default='different_endpoint_no_direct_replication')
  }
  d[,comparison_scope:=scope(canonical_analysis,comparison)]
  d[,raw_sign_agreement:=fcase(!valid_test|!is.finite(cfdna_effect_beta)|!is.finite(tissue_sign),'unavailable',
    tissue_sign==0|cfdna_sign==0,'zero_effect',tissue_sign==cfdna_sign,'same_sign',default='opposite_sign')]
  d[,concordance_status:='not_directly_comparable']
  d[comparison_scope=='matched_clinical_contrast',concordance_status:=fcase(
    raw_sign_agreement=='same_sign','concordant',raw_sign_agreement=='opposite_sign','discordant',
    raw_sign_agreement=='zero_effect','zero_effect',default='unavailable')]
  annotation_file <- file.path(root,'genes_by_positive_locus.tsv')
  a <- read_input(annotation_file); stopifnot(!anyDuplicated(a$feature_id))
  cols <- unique(c('feature_id',grep('^gene_span_overlap$|^gene_boundary_promoter_overlap$|^nearest_|^annotation_',names(a),value=TRUE)))
  cols <- setdiff(cols,intersect(setdiff(cols,'feature_id'),names(d)))
  before <- nrow(d); d <- merge(d,a[,..cols],by='feature_id',all.x=TRUE,sort=FALSE)
  stopifnot(nrow(d)==before)
  setorder(d,dataset,compartment,comparison,tissue_analysis,cfdna_pvalue,feature_id)

  # Denominator from FULL imported memberships, before joining to cfDNA tests.
  # It describes the exported tissue signature, not loci excluded before export.
  signature_counts <- m[,.(n_tissue_signature_features=uniqueN(feature_id)),
    by=.(dataset,tissue_analysis,canonical_analysis)]
  planned <- CJ(compartment=c('CSF','Plasma'),comparison=expected_groups$comparison)
  signature_counts[,join_key:=1L]
  planned[,join_key:=1L]
  availability <- merge(signature_counts,planned,by='join_key',allow.cartesian=TRUE)
  availability[,join_key:=NULL]
  availability[,comparison_scope:=scope(canonical_analysis,comparison)]
  keys <- c('dataset','compartment','comparison','tissue_analysis','canonical_analysis','comparison_scope')
  tested_counts <- d[valid_test==TRUE,.(n_valid_cfdna_tests=uniqueN(feature_id)),by=keys]
  availability <- merge(availability,tested_counts,by=keys,all.x=TRUE,sort=FALSE)
  availability[is.na(n_valid_cfdna_tests),n_valid_cfdna_tests:=0L]
  availability[,`:=`(n_not_testable_in_cfdna=n_tissue_signature_features-n_valid_cfdna_tests,
    fraction_tissue_signature_testable=n_valid_cfdna_tests/n_tissue_signature_features)]
  stopifnot(all(availability$n_valid_cfdna_tests<=availability$n_tissue_signature_features),
    !anyDuplicated(availability,by=keys))
  # Two independently defined sets: A = exported significant tissue signature;
  # B = ALL coverage-eligible cfDNA features in this representation/contrast.
  # B is not restricted to tissue-significant features and is not an FDR set.
  universe_dir <- file.path(root,'independent_availability')
  output_manifest <- read_input(file.path(universe_dir,'output_manifest.tsv'))
  need(output_manifest,c('path','md5'),'independent output manifest')
  if(any(!file.exists(output_manifest$path)) || anyNA(output_manifest$md5) ||
     any(unname(tools::md5sum(output_manifest$path))!=output_manifest$md5))
    stop('Independent availability outputs changed; rerun script 20')
  source_manifest <- read_input(file.path(universe_dir,'small_input_manifest.tsv'))
  if(any(!file.exists(source_manifest$path)) || anyNA(source_manifest$md5) ||
     any(unname(tools::md5sum(source_manifest$path))!=source_manifest$md5))
    stop('Independent availability small inputs changed; rerun script 20')
  large_inputs <- read_input(file.path(universe_dir,'large_input_inventory.tsv'))
  info <- file.info(large_inputs$path)
  if(anyNA(info$size) || any(info$size!=large_inputs$size_bytes) ||
     any(abs(as.numeric(info$mtime)-large_inputs$mtime_numeric)>.001))
    stop('Full cfDNA databases/reference changed or became unavailable; rerun script 20')
  universe <- read_input(file.path(universe_dir,'cfdna_universe_counts.tsv'))
  eligible <- read_input(file.path(universe_dir,'tissue_feature_coverage_eligibility.tsv'))
  extra_counts <- intersect(c('n_observed_group_1','n_observed_group_2'),names(eligible))
  if(length(extra_counts)) setnames(eligible,extra_counts,paste0('universe_',extra_counts))
  set_keys <- c('dataset','compartment','comparison')
  feature_keys <- c('dataset','feature_id','compartment','comparison')
  need(universe,c(set_keys,'n_cfdna_coverage_eligible_features','n_cfdna_features_observed_any','universe_scope'),'universe counts')
  need(eligible,c(feature_keys,'cfdna_coverage_eligible'),'tissue coverage eligibility')
  stopifnot(!anyDuplicated(universe,by=set_keys),!anyDuplicated(eligible,by=feature_keys),
    is.logical(eligible$cfdna_coverage_eligible),!anyNA(eligible$cfdna_coverage_eligible),
    all(universe$n_cfdna_coverage_eligible_features>=0),
    all(universe$n_cfdna_features_observed_any>=universe$n_cfdna_coverage_eligible_features))
  membership_coverage <- merge(m[,.(dataset,feature_id,tissue_analysis,canonical_analysis)],
    eligible,by=c('dataset','feature_id'),all.x=TRUE,allow.cartesian=TRUE)
  stopifnot(!anyNA(membership_coverage$cfdna_coverage_eligible),
    nrow(membership_coverage)==nrow(m)*6L,
    !anyDuplicated(membership_coverage,by=c(feature_keys,'tissue_analysis')))
  # Verify valid targeted tests belong to the independently eligible set.
  checked <- merge(unique(d[valid_test==TRUE,..feature_keys]),eligible,by=feature_keys,all.x=TRUE)
  stopifnot(!anyNA(checked$cfdna_coverage_eligible),all(checked$cfdna_coverage_eligible))
  overlap <- membership_coverage[,.(n_overlap_coverage_eligible=uniqueN(feature_id[cfdna_coverage_eligible])),
    by=.(dataset,compartment,comparison,tissue_analysis,canonical_analysis)]
  before <- nrow(availability)
  availability <- merge(availability,universe,by=set_keys,all.x=TRUE,sort=FALSE)
  availability <- merge(availability,overlap,by=c(set_keys,'tissue_analysis','canonical_analysis'),all.x=TRUE,sort=FALSE)
  stopifnot(nrow(availability)==before,!anyNA(availability$n_cfdna_coverage_eligible_features),
    !anyNA(availability$n_overlap_coverage_eligible),
    all(availability$n_valid_cfdna_tests<=availability$n_overlap_coverage_eligible),
    all(availability$n_overlap_coverage_eligible<=availability$n_tissue_signature_features),
    all(availability$n_overlap_coverage_eligible<=availability$n_cfdna_coverage_eligible_features))
  availability[,`:=`(
    n_tissue_only_coverage=n_tissue_signature_features-n_overlap_coverage_eligible,
    n_cfdna_only_coverage=n_cfdna_coverage_eligible_features-n_overlap_coverage_eligible,
    n_union_tissue_cfdna_coverage=n_tissue_signature_features+n_cfdna_coverage_eligible_features-n_overlap_coverage_eligible,
    fraction_tissue_signature_coverage_eligible=n_overlap_coverage_eligible/n_tissue_signature_features)]
  # Join independent universe flags onto detail for transparent auditability.
  before <- nrow(d)
  d <- merge(d,eligible,by=feature_keys,all.x=TRUE,sort=FALSE)
  stopifnot(nrow(d)==before,!anyNA(d$cfdna_coverage_eligible))
  summary_tables <- list()
  count_cols <- c('n_membership_findings','n_unique_features','n_same_sign','n_opposite_sign','n_zero_effect','n_unavailable')
  for(subset_name in c('all_valid_tests','nominal_p05','targeted_fdr05')) {
    z <- switch(subset_name,all_valid_tests=d[valid_test==TRUE],
      nominal_p05=d[nominal_positive==TRUE],targeted_fdr05=d[fdr_positive==TRUE])
    s <- z[,.(n_membership_findings=.N,n_unique_features=uniqueN(feature_id),
      n_same_sign=sum(raw_sign_agreement=='same_sign'),n_opposite_sign=sum(raw_sign_agreement=='opposite_sign'),
      n_zero_effect=sum(raw_sign_agreement=='zero_effect'),n_unavailable=sum(raw_sign_agreement=='unavailable')),by=keys]
    # Preserve zero-test/zero-positive signatures. Availability is constant across subsets.
    s <- merge(availability,s,by=keys,all.x=TRUE,sort=FALSE)
    for(col in count_cols) set(s,which(is.na(s[[col]])),col,0L)
    s[,`:=`(cfdna_subset=subset_name,n_direction_evaluable=n_same_sign+n_opposite_sign)]
    s[,same_sign_fraction:=ifelse(n_direction_evaluable>0,n_same_sign/n_direction_evaluable,NA_real_)]
    s[,direct_concordance_fraction:=ifelse(comparison_scope=='matched_clinical_contrast',same_sign_fraction,NA_real_)]
    stopifnot(all(s$n_unique_features<=s$n_valid_cfdna_tests),
      all(s$n_membership_findings==s$n_same_sign+s$n_opposite_sign+s$n_zero_effect+s$n_unavailable))
    if(subset_name=='all_valid_tests') stopifnot(all(s$n_unique_features==s$n_valid_cfdna_tests))
    summary_tables[[subset_name]] <- s
  }
  summary <- rbindlist(summary_tables)
  findings <- d[,.(n_tissue_memberships=.N,n_same_sign_memberships=sum(raw_sign_agreement=='same_sign'),
    n_opposite_sign_memberships=sum(raw_sign_agreement=='opposite_sign'),
    mixed_tissue_signs=uniqueN(tissue_sign[tissue_sign!=0])>1L,
    matched_contrast_status=if(any(comparison_scope=='matched_clinical_contrast'))
      concordance_status[comparison_scope=='matched_clinical_contrast'][1L] else 'no_matched_tissue_membership'),
    by=.(dataset,feature_id,analysis_id,compartment,comparison,nominal_positive,fdr_positive)]
  stopifnot(nrow(findings)==nrow(r))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write_table <- function(x,name) fwrite(x,file.path(out,name),sep='\t',na='NA')
  write_table(d,'all_tested_concordance.tsv')
  write_table(d[nominal_positive==TRUE],'nominal_positive_concordance.tsv')
  write_table(d[fdr_positive==TRUE],'fdr_positive_concordance.tsv')
  write_table(d[nominal_positive==TRUE & concordance_status=='concordant'],'matched_concordant_nominal.tsv')
  write_table(d[fdr_positive==TRUE & concordance_status=='concordant'],'matched_concordant_fdr.tsv')
  write_table(summary,'concordance_summary.tsv')
  write_table(availability,'tissue_signature_availability.tsv')
  write_table(availability,'tissue_cfdna_set_overlap.tsv')
  write_table(findings,'finding_level_summary.tsv')
  write_table(definitions,'tissue_direction_definitions.tsv')
  write_table(unique(availability[,.(canonical_analysis,comparison,comparison_scope)]),'comparison_scope.tsv')
  write_table(data.table(path=input_files,md5=unname(tools::md5sum(input_files))),'input_manifest.tsv')
  notes <- c('Directional assessment only; no models refitted or P values changed.',
    'Tissue denominator: distinct features in each full exported tissue_candidate_membership.tsv analysis.',
    'This does not recover significant tissue loci removed by any earlier export filter.',
    'Valid cfDNA tests are counted irrespective of nominal/FDR positivity.',
    'Set A is the full exported significant tissue signature. Set B is the independently coverage-eligible cfDNA universe.',
    'Coverage intersection A/B, A-only, B-only and union counts are supplied; no Venn figure is generated.',
    'Independent cfDNA coverage eligibility is NOT the same as a valid statistical test or cfDNA differential methylation.',
    'A valid model can fail despite adequate coverage; original targeted tests are not refitted across the expanded universe.',
    'Region universe uses ALL author-exported windows before significance selection; CpG universe is human GRCh38 reference loci, excluding spike-ins.',
    'Not testable = exported tissue signature minus valid cfDNA tests: includes missing and invalid results.',
    'Not testable does not establish absence of methylation or absence of tumor-derived DNA.',
    'No validity of a failed/missing test is inferred from coverage in other contrasts.',
    'Availability is constant across all-valid, nominal and FDR rows; positive counts are nested subsets.',
    'Zero-test and zero-positive rows retained for each exported signature, both compartments and all three contrasts.',
    'Matched clinical labels do not imply identical cohorts, specimen composition or assays.',
    'Concordant/discordant labels reserved for tissue RN diagnosis vs recurrent tumor and cfDNA RN vs recurrent GBM.',
    'Other raw sign matches are descriptive, not direct replication.',
    'DSS continuous tissue signs come from signed Wald statistics, not effect sizes.',
    'Regional continuous effects are per 10-percentage-point increase in necrosis.',
    'Regional tissue/cfDNA may sample different CpGs; tiles also differ in repeat masking.',
    'Nominal and targeted FDR values retained; no post-filter BH recalculation.',
    'No binomial concordance test: overlapping loci and repeated memberships are not independent.',
    'Same-sign fractions do not establish validation or clinical performance.',
    'Gene annotations are positional, not evidence that a locus regulates a gene.')
  writeLines(c(notes,capture.output(print(summary[comparison_scope=='matched_clinical_contrast']))),file.path(out,'report.txt'))
  writeLines(notes,file.path(out,'summary_settings.txt'))
  capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
  cat('\nMatched clinical contrast (RN diagnosis vs recurrent tumor):\n')
  print(summary[comparison_scope=='matched_clinical_contrast'])
  cat('\nAll nominal-positive findings by scope and raw sign:\n')
  print(d[nominal_positive==TRUE,.N,by=.(dataset,comparison_scope,raw_sign_agreement)])
  list(detail=d,findings=findings,summary=summary,availability=availability,notes=notes)
})

summary_cols <- c('dataset','feature_id','analysis_id','n_tissue_memberships',
  'n_same_sign_memberships','n_opposite_sign_memberships','mixed_tissue_signs','matched_contrast_status')
for(name in c('nominal_positive','fdr_positive')) {
  path <- file.path(root,paste0(name,'_annotated.tsv')); tab <- fread(path); before <- nrow(tab)
  tab <- merge(tab,concordance$findings[,..summary_cols],by=c('dataset','feature_id','analysis_id'),all.x=TRUE,sort=FALSE)
  stopifnot(nrow(tab)==before,!anyNA(tab$n_tissue_memberships),!anyDuplicated(tab,by=c('dataset','feature_id','analysis_id')))
  fwrite(tab,path,sep='\t',na='NA')
  fwrite(concordance$detail[get(name)==TRUE],file.path(root,paste0(name,'_annotated_concordance.tsv')),sep='\t',na='NA')
}
fwrite(concordance$summary,file.path(root,'concordance_summary.tsv'),sep='\t',na='NA')
fwrite(concordance$availability,file.path(root,'tissue_signature_availability.tsv'),sep='\t',na='NA')
fwrite(concordance$availability,file.path(root,'tissue_cfdna_set_overlap.tsv'),sep='\t',na='NA')
positive_counts <- fread(file.path(root,'positive_counts.tsv'))
feature_counts <- fread(file.path(root,'unique_feature_counts.tsv'))
writeLines(c('COMBINED GENE ANNOTATION AND TISSUE-cfDNA DIRECTIONAL REPORT',
  paste('Annotation:',release),paste('Reference MD5:',checksum),
  '', 'EXPORTED TISSUE SIGNATURE AND cfDNA TESTABILITY',capture.output(print(concordance$availability)),
  '', 'POSITIVE COUNTS (feature-comparison findings)',capture.output(print(positive_counts)),
  '', 'UNIQUE FEATURES BY REPRESENTATION',capture.output(print(feature_counts)),
  '', 'CONCORDANCE SUMMARY BY TISSUE MEMBERSHIP',capture.output(print(concordance$summary)),
  '', 'INTERPRETATION',concordance$notes,
  'Main *_annotated.tsv tables retain one row per cfDNA finding.',
  '*_annotated_concordance.tsv tables expand findings over significant tissue memberships.'),
  file.path(root,'annotation_concordance_report.txt'))
cat('\nIntegrated annotation, signature availability and concordance complete: ',root,'\n',sep='')
