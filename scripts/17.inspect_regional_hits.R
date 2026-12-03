library(data.table)

# Run from radnec_sig. Optional argument selects the tissue candidate directory:
# Rscript scripts/17.inspect_regional_hits.R [tissue_fdr05|tissue_nominal05]
# Inspects single-CpG and regional cfDNA FDR-significant results. No refitting.
args <- commandArgs(trailingOnly = TRUE)
selection <- if (length(args)) args[[1]] else 'tissue_fdr05'
if (length(args) > 1L || !selection %in% c('tissue_fdr05','tissue_nominal05')) {
  stop('Usage: Rscript scripts/17.inspect_regional_hits.R [tissue_fdr05|tissue_nominal05]')
}
root <- file.path('results/regional_cfdna', selection)
out_dir <- file.path(root, 'inspection_with_cpg')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
comparisons <- c(
  'csf_rn_vs_recurrent','csf_rn_vs_primary','csf_recurrent_vs_primary',
  'plasma_rn_vs_recurrent','plasma_rn_vs_primary','plasma_recurrent_vs_primary'
)
fdr_threshold <- 0.05

# Gather and check all inputs before writing outputs. No partial missing analyses.
inputs <- list()
input_paths <- character()
for (dataset in c('tiles_5kb','promoters')) {
  base <- file.path(root, dataset)
  filenames <- c(
    file.path(base,'sample_region_methylation.tsv'),
    file.path(base,'tissue_candidate_membership.tsv'),
    file.path(base,'differential_methylation',paste0(comparisons,'_results.tsv')),
    file.path(base,'differential_methylation',paste0(comparisons,'_samples.tsv'))
  )
  missing <- filenames[!file.exists(filenames)]
  if (length(missing)) stop('Missing input files:\n',paste(missing,collapse='\n'))
  values <- fread(filenames[1])
  membership <- fread(filenames[2])
  stopifnot(
    all(c('sample','regionID','methyl','n_cpg','methylated_reads','total_reads') %in% names(values)),
    all(c('regionID','tissue_analysis','tissue_effect_beta') %in% names(membership)),
    !anyDuplicated(values,by=c('sample','regionID')),
    !anyDuplicated(membership,by=c('regionID','tissue_analysis'))
  )
  inputs[[dataset]] <- list(values=values,membership=membership)
  input_paths <- c(input_paths,filenames)
}

# Normalize the single-CpG files to the inspection interface. The character
# feature key is only an inspection identifier, never a genomic region boundary.
cpg_root <- 'results/cfdna_validation'
cpg_base <- file.path(cpg_root,'differential_methylation')
cpg_paths <- c(
  file.path(cpg_root,'cfdna_candidate_cpg_counts.tsv'),
  file.path(cpg_root,'tissue_candidate_membership.tsv'),
  file.path(cpg_base,paste0(comparisons,'_results.tsv')),
  file.path(cpg_base,paste0(comparisons,'_samples.tsv'))
)
missing <- cpg_paths[!file.exists(cpg_paths)]
if (length(missing)) stop('Missing single-CpG inputs:\n',paste(missing,collapse='\n'))
v <- fread(cpg_paths[1])
stopifnot(all(c('source_chr','source_pos','sample','coverage','methylated_reads') %in% names(v)),
          !anyDuplicated(v,by=c('sample','source_chr','source_pos')))
v <- v[is.finite(coverage) & coverage>=5]
v[, `:=`(regionID=paste(source_chr,source_pos,sep=':'),
          methyl=methylated_reads/coverage,n_cpg=1L,total_reads=coverage)]
m <- fread(cpg_paths[2])
stopifnot(all(c('source_chr','source_pos','discovery_analysis') %in% names(m)))
m[, regionID:=paste(source_chr,source_pos,sep=':')]
setnames(m,'discovery_analysis','tissue_analysis')
# Do not convert continuous DSS statistics into methylation effect sizes.
m[, tissue_effect_beta:=tissue_methylation_difference]
inputs[['single_cpg']] <- list(values=v,membership=m)
input_paths <- c(input_paths,cpg_paths)

all_hits <- list()
all_tissue <- list()
all_samples <- list()
all_loo <- list()
all_stability <- list()
report <- c(
  'SINGLE-CpG AND REGIONAL cfDNA HIT INSPECTION',
  paste('Run:',format(Sys.time(),tz='UTC',usetz=TRUE)),
  paste('Input directory:',root),
  paste('cfDNA selection: targeted_fdr <',fdr_threshold),
  'No models refitted; no additional significance tests performed.',
  'Leave-one-out calculations are descriptive changes in group means.',
  'They do not establish stability of P-values or FDR.',
  'Regional averages do not establish that the same CpGs were observed.',
  'Single-CpG inputs: results/cfdna_validation; not reselected by the regional tissue selection option.',
  'Single-CpG DSS model differences may differ from unweighted arithmetic group differences.',
  'Continuous tissue DSS statistics are not methylation effect sizes.',
  'Effect signs across unlike tissue/cfDNA contrasts are not automatic replication.',
  ''
)
for (dataset in names(inputs)) {
  values <- inputs[[dataset]]$values
  membership <- copy(inputs[[dataset]]$membership)
  values <- copy(values)
  values[, regionID:=as.character(regionID)]
  membership[, regionID:=as.character(regionID)]
  base <- if (dataset=='single_cpg') cpg_base else file.path(root,dataset,'differential_methylation')
  for (comparison_name in comparisons) {
    result <- fread(file.path(base,paste0(comparison_name,'_results.tsv')))
    if (dataset=='single_cpg') {
      stopifnot(all(c('chr','pos','diff','pval','targeted_fdr') %in% names(result)))
      result[, `:=`(regionID=paste(chr,pos,sep=':'), difference=diff, pvalue=pval)]
    }
    result[, regionID:=as.character(regionID)]
    stopifnot(all(c('regionID','group_1','group_2','targeted_fdr','difference') %in% names(result)),
              !anyDuplicated(result$regionID))
    hits <- result[is.finite(targeted_fdr) & targeted_fdr < fdr_threshold]
    if (!nrow(hits)) next
    md <- fread(file.path(base,paste0(comparison_name,'_samples.tsv')))
    stopifnot(all(c('sample','condition') %in% names(md)),!anyDuplicated(md$sample))
    for (region_id in hits$regionID) {
      hit <- copy(hits[regionID==region_id])
      hit[,`:=`(dataset=dataset,inspection_comparison=comparison_name)]
      all_hits[[length(all_hits)+1L]] <- hit
      tissue <- copy(membership[regionID==region_id])
      tissue[,`:=`(dataset=dataset,inspection_comparison=comparison_name,
                   tissue_effect_percentage_points=100*tissue_effect_beta)]
      all_tissue[[length(all_tissue)+1L]] <- tissue
      v <- values[regionID==region_id & sample %in% md$sample,
        .(sample,methylation_pct=100*methyl,n_cpg,methylated_reads,total_reads)]
      details <- merge(md[,.(sample,condition)],v,by='sample',all.x=TRUE,sort=FALSE)
      details[,`:=`(dataset=dataset,inspection_comparison=comparison_name,
                    regionID=region_id,mean_depth_per_cpg=total_reads/n_cpg)]
      setorder(details,condition,methylation_pct)
      all_samples[[length(all_samples)+1L]] <- details
      obs <- details[is.finite(methylation_pct)]
      g1 <- hit$group_1[[1]]
      g2 <- hit$group_2[[1]]
      stopifnot(all(md$condition %in% c(g1,g2)))
      x <- obs[condition==g1,methylation_pct]
      y <- obs[condition==g2,methylation_pct]
      if (!length(x) || !length(y)) stop('No observations in a hit group')
      full_difference <- mean(x)-mean(y)
      loo <- rbindlist(lapply(obs$sample,function(omitted) {
        remaining <- obs[sample!=omitted]
        a <- remaining[condition==g1,methylation_pct]
        b <- remaining[condition==g2,methylation_pct]
        data.table(dataset=dataset,inspection_comparison=comparison_name,
          regionID=region_id,omitted_sample=omitted,
          omitted_condition=obs[sample==omitted,condition],
          difference_percentage_points=if(length(a)&&length(b)) mean(a)-mean(b) else NA_real_)
      }))
      all_loo[[length(all_loo)+1L]] <- loo
      l <- loo$difference_percentage_points
      stability <- data.table(
        dataset=dataset,inspection_comparison=comparison_name,regionID=region_id,
        group_1=g1,group_2=g2,n_observed_group_1=length(x),n_observed_group_2=length(y),
        group_1_min_pct=min(x),group_1_max_pct=max(x),
        group_2_min_pct=min(y),group_2_max_pct=max(y),
        strict_sample_separation=(max(x)<min(y) || min(x)>max(y)),
        difference_percentage_points=full_difference,
        model_difference_percentage_points=100*hit$difference[[1]],
        n_samples_one_cpg=sum(obs$n_cpg==1,na.rm=TRUE),
        min_contributing_cpgs=min(obs$n_cpg),max_contributing_cpgs=max(obs$n_cpg),
        min_mean_depth_per_cpg=min(obs$mean_depth_per_cpg),
        max_mean_depth_per_cpg=max(obs$mean_depth_per_cpg),
        loo_min_difference=if(any(is.finite(l))) min(l,na.rm=TRUE) else NA_real_,
        loo_max_difference=if(any(is.finite(l))) max(l,na.rm=TRUE) else NA_real_,
        loo_all_estimable=all(is.finite(l)),
        loo_all_same_direction=if(all(is.finite(l))) all(sign(l)==sign(full_difference)) else NA
      )
      all_stability[[length(all_stability)+1L]] <- stability
      report <- c(report,
        paste('==================================================',dataset,comparison_name,region_id),
        'REGION AND cfDNA RESULT',capture.output(print(as.data.frame(hit),row.names=FALSE)),
        'TISSUE MEMBERSHIP',capture.output(print(as.data.frame(tissue),row.names=FALSE)),
        'SAMPLE VALUES (NA = unavailable)',capture.output(print(as.data.frame(details),row.names=FALSE)),
        'DESCRIPTIVE STABILITY',capture.output(print(as.data.frame(stability),row.names=FALSE)),
        'LEAVE-ONE-OUT ARITHMETIC DIFFERENCES (NO REFITTING)',capture.output(print(as.data.frame(loo),row.names=FALSE)),
        '')
    }
  }
}
outputs <- list(hit_results=all_hits,tissue_membership=all_tissue,
                sample_values=all_samples,leave_one_out=all_loo,
                descriptive_stability=all_stability)
for (nm in names(outputs)) {
  tab <- if(length(outputs[[nm]])) rbindlist(outputs[[nm]],fill=TRUE) else {
    data.table(dataset=character(),inspection_comparison=character(),regionID=integer())
  }
  fwrite(tab,file.path(out_dir,paste0(nm,'.tsv')),sep='\t',na='NA')
}
if (!length(all_hits)) report <- c(report,'No cfDNA hits passed the selection rule.')
writeLines(report,file.path(out_dir,'inspection_report.txt'))
fwrite(data.table(input_file=input_paths,md5=unname(tools::md5sum(input_paths))),
       file.path(out_dir,'input_manifest.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(out_dir,'sessionInfo.txt'))
cat('Inspection complete: ',length(all_hits),' feature-comparison findings.\n',
    'Saved tables and report: ',out_dir,'\n',sep='')
