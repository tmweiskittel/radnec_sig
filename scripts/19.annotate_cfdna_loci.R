library(data.table)
library(GenomicRanges)

# Run after script 18 from radnec_sig. No live per-locus API calls.
# Usage: Rscript scripts/19.annotate_cfdna_loci.R
# Downloads and caches the fixed GENCODE v47 reference-chromosome annotation.
# Optional argument supplies an existing copy of that exact GTF instead.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>1L) stop('Usage: Rscript scripts/19.annotate_cfdna_loci.R [gencode.v47.annotation.gtf.gz]')
release <- 'GENCODE_v47_GRCh38.p14'
url <- paste0('https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/',
              'release_47/gencode.v47.annotation.gtf.gz')
gtf <- if(length(args)) args[[1]] else 'resources/annotation/gencode.v47.annotation.gtf.gz'
root <- 'results/cfdna_report'
loci_file <- file.path(root,'unique_positive_loci.tsv')
loci <- fread(loci_file)
stopifnot(!anyDuplicated(loci$feature_id),
  all(c('feature_id','chr','start','end','dataset') %in% names(loci)),
  !anyNA(loci$chr),all(loci$start>=0 & loci$end>=pmax(1L,loci$start)))
if (!file.exists(gtf)) {
  if(length(args)) stop('Supplied GTF does not exist: ',gtf)
  dir.create(dirname(gtf),recursive=TRUE,showWarnings=FALSE)
  temporary <- paste0(gtf,'.download')
  options(timeout=max(600,getOption('timeout')))
  download.file(url,temporary,mode='wb')
  if (!file.rename(temporary,gtf)) stop('Could not finalize GTF download')
}
checksum <- unname(tools::md5sum(gtf))
checksum_file <- paste0(gtf,'.md5')
if (file.exists(checksum_file) && trimws(readLines(checksum_file,warn=FALSE)[1])!=checksum) {
  stop('Cached GTF checksum has changed. Resolve reference provenance before proceeding.')
}
cache <- paste0(gtf,'.genes.rds')
if (file.exists(cache)) {
  saved <- readRDS(cache)
} else saved <- NULL
if (!is.null(saved) && identical(saved$gtf_md5,checksum)) {
  genes <- saved$genes
} else {
  # Read only gene records, avoiding import of every exon in the full GTF.
  con <- gzfile(gtf,'rt')
  parts <- list(); headers <- character()
  repeat {
    lines <- readLines(con,n=100000L,warn=FALSE)
    if(!length(lines)) break
    headers <- c(headers,lines[startsWith(lines,'#')])
    gene_lines <- lines[!startsWith(lines,'#') & grepl('^[^\t]+\t[^\t]+\tgene\t',lines)]
    if(length(gene_lines)) parts[[length(parts)+1L]] <- fread(
      text=paste(gene_lines,collapse='\n'),sep='\t',header=FALSE,quote='')
  }
  close(con)
  if(!length(parts)) stop('No gene records in GTF')
  if(!any(grepl('GRCh38',headers)) || !any(grepl('version 47|v47|release.?47',headers,ignore.case=TRUE))) {
    stop('GTF header does not establish GENCODE v47/GRCh38. Use the fixed reference URL.')
  }
  raw <- rbindlist(parts)
  stopifnot(ncol(raw)==9L)
  attribute_value <- function(x,key) {
    pattern <- paste0('(?:^|;[ ]*)',key,' "([^"]+)"')
    hit <- regexec(pattern,x,perl=TRUE)
    z <- regmatches(x,hit)
    vapply(z,function(a) if(length(a)>=2L) a[2] else NA_character_,character(1))
  }
  genes <- raw[,.(chr=V1,gene_start=as.integer(V4),gene_end=as.integer(V5),
    gene_strand=V7,gene_id_versioned=attribute_value(V9,'gene_id'),
    gene_name=attribute_value(V9,'gene_name'),gene_type=attribute_value(V9,'gene_type'))]
  genes[,gene_id:=sub('\\.[0-9]+$','',gene_id_versioned)]
  genes[,gene_tss:=ifelse(gene_strand=='+',gene_start,gene_end)]
  stopifnot(!anyNA(genes$gene_id),!anyDuplicated(genes$gene_id_versioned),
    all(genes$gene_strand %in% c('+','-')))
  saveRDS(list(gtf_md5=checksum,genes=genes),cache)
}
writeLines(checksum,checksum_file)

# Windows are explicitly operational gene-boundary promoter windows, not
# validated enhancers or a catalogue of all transcript-specific promoters.
gene_gr <- GRanges(genes$chr,IRanges(genes$gene_start,genes$gene_end))
pr_start <- pmax(1L,ifelse(genes$gene_strand=='+',genes$gene_tss-2000L,genes$gene_tss-500L))
pr_end <- ifelse(genes$gene_strand=='+',genes$gene_tss+500L,genes$gene_tss+2000L)
promoter_gr <- GRanges(genes$chr,IRanges(pr_start,pr_end))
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
for (relationship in c('gene_span_overlap','gene_boundary_promoter_overlap')) {
  reference <- if(relationship=='gene_span_overlap') gene_gr else promoter_gr
  h <- findOverlaps(query,reference,ignore.strand=TRUE)
  add_mapping(queryHits(h),subjectHits(h),relationship,rep(0,length(h)))
}
# Distance is measured from the closest interval endpoint to the gene-boundary
# TSS (0 if TSS lies inside). All exact nearest-distance ties are retained.
for(i in seq_len(nrow(loci))) {
  same_chr <- which(genes$chr==loci$chr[i])
  for (kind in c('nearest_gene_boundary_tss','nearest_protein_coding_gene_boundary_tss')) {
    idx <- same_chr
    if(kind=='nearest_protein_coding_gene_boundary_tss') idx <- idx[genes$gene_type[idx]=='protein_coding']
    if(!length(idx)) next
    dist <- pmax(loci$annotation_start[i]-genes$gene_tss[idx],genes$gene_tss[idx]-loci$end[i],0L)
    keep <- which(dist==min(dist))
    add_mapping(rep(i,length(keep)),idx[keep],kind,dist[keep])
  }
}
empty <- data.table(feature_id=character(),relationship=character(),distance_bp=numeric(),
  gene_id=character(),gene_id_versioned=character(),gene_name=character(),
  gene_type=character(),annotation_release=character())
mapping <- if(length(rows)) unique(rbindlist(rows)) else empty
setorder(mapping,feature_id,relationship,distance_bp,gene_id_versioned)
stopifnot(!anyDuplicated(mapping,by=c('feature_id','relationship','gene_id_versioned')))
annotated <- copy(loci)
annotated[,annotation_status:=ifelse(chr %in% genes$chr,'mapped_contig','contig_not_in_reference')]
for (kind in c('gene_span_overlap','gene_boundary_promoter_overlap',
  'nearest_gene_boundary_tss','nearest_protein_coding_gene_boundary_tss')) {
  selected <- mapping[relationship==kind]
  z <- if(nrow(selected)) selected[,.(genes=paste(sort(unique(
    paste0(ifelse(is.na(gene_name),gene_id,gene_name),' [',gene_id,']'))),collapse=';'),
    distance=min(distance_bp)),by=feature_id] else data.table(feature_id=character(),genes=character(),distance=numeric())
  annotated[, (kind):=z$genes[match(feature_id,z$feature_id)]]
  if(startsWith(kind,'nearest')) annotated[, (paste0(kind,'_distance_bp')):=z$distance[match(feature_id,z$feature_id)]]
}
annotated[,annotation_release:=release]
# One row per feature-comparison remains one row after annotation.
annotation_cols <- setdiff(names(annotated),c('dataset','chr','start','end','gene_name','ensG','tissue_analyses',
  'n_positive_findings','n_fdr_findings','positive_comparisons','fdr_comparisons'))
for (name in c('nominal_positive','fdr_positive')) {
  d <- fread(file.path(root,paste0(name,'_results.tsv')))
  before <- nrow(d)
  d <- merge(d,annotated[,..annotation_cols],by='feature_id',all.x=TRUE,sort=FALSE)
  stopifnot(nrow(d)==before,!anyDuplicated(d,by=c('feature_id','analysis_id')),
    all(d$feature_id %in% annotated$feature_id))
  fwrite(d,file.path(root,paste0(name,'_annotated.tsv')),sep='\t',na='NA')
}
fwrite(annotated,file.path(root,'genes_by_positive_locus.tsv'),sep='\t',na='NA')
fwrite(mapping,file.path(root,'locus_gene_mapping.tsv'),sep='\t',na='NA')
fwrite(data.table(annotation_release=release,gtf_url=url,gtf_path=normalizePath(gtf),
  gtf_md5=checksum,loci_md5=unname(tools::md5sum(loci_file)),n_genes=nrow(genes),
  n_positive_features=nrow(loci)),file.path(root,'annotation_provenance.tsv'),sep='\t')
writeLines(c('Positional gene annotation only; none of these relationships establishes regulation.',
  'Supplied promoter gene_name/ensG assignments are preserved separately.',
  'Native endpoints retained; annotation_start clips coordinate 0 to 1 as in extraction script 15. No BED shift.',
  'Gene overlap means gene-span overlap, not necessarily an exon.',
  'Promoter overlap: strand-aware 2000 bp upstream through 500 bp downstream of gene-boundary TSS, inclusive.',
  'Nearest TSS uses annotated gene boundaries, not all alternative transcript TSSs.',
  'Nearest distance: minimum coordinate separation from feature interval to gene-boundary TSS; ties retained.',
  'Nearest genes have no maximum distance cutoff; inspect distance before interpretation.',
  'All biotypes retained; nearest protein-coding gene also reported separately.',
  'Reference CHR annotation does not cover every scaffold/alternate contig; unmatched contigs flagged.',
  'Annotations may differ from prior live Ensembl lookups because this release is fixed.'),
  file.path(root,'annotation_settings.txt'))
capture.output(sessionInfo(),file=file.path(root,'annotation_sessionInfo.txt'))
print(annotated[,.(n_features=.N),by=.(dataset,annotation_status)])
cat('\nAnnotation complete: ',root,'\nNo files deleted.\n',sep='')
