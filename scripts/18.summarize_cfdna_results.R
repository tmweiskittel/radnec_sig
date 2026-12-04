library(data.table)

# Run from radnec_sig. No fitting, new candidate selection, or deletion.
# Inputs: existing full results from scripts 11 and 16 (tissue_fdr05 only).
# All cfDNA P<0.05 results are included, regardless of effect size.
out <- 'results/cfdna_report'
contrasts <- c('rn_vs_recurrent','rn_vs_primary','recurrent_vs_primary')
bases <- c(single_cpg='results/cfdna_validation',
  tiles_5kb='results/regional_cfdna/tissue_fdr05/tiles_5kb',
  promoters='results/regional_cfdna/tissue_fdr05/promoters')
need <- function(d, cols, file) {
  if (!all(cols %in% names(d))) stop('Missing columns in ', file, ': ',
    paste(setdiff(cols,names(d)),collapse=', '))
}
input_files <- character()
read_input <- function(file) {
  if (!file.exists(file)) stop('Missing input: ', file)
  input_files <<- unique(c(input_files,file))
  fread(file)
}
all_results <- all_memberships <- all_details <- all_loo <- list()
all_stability <- count_tables <- list()
for (dataset_name in names(bases)) {
  base <- bases[[dataset_name]]
  membership <- read_input(file.path(base,'tissue_candidate_membership.tsv'))
  if (dataset_name=='single_cpg') {
    need(membership,c('source_chr','source_pos','discovery_analysis'),base)
    membership[,feature_id:=paste('single_cpg',source_chr,source_pos,sep=':')]
    setnames(membership,'discovery_analysis','tissue_analysis')
    values <- read_input(file.path(base,'cfdna_candidate_cpg_counts.tsv'))
    need(values,c('source_chr','source_pos','sample','coverage','methylated_reads'),base)
    stopifnot(!anyDuplicated(values,by=c('source_chr','source_pos','sample')))
    values <- values[is.finite(coverage) & coverage>=5 & is.finite(methylated_reads)]
    stopifnot(all(values$methylated_reads>=0 & values$methylated_reads<=values$coverage))
    values[,`:=`(feature_id=paste('single_cpg',source_chr,source_pos,sep=':'),
      methyl=methylated_reads/coverage,n_cpg=1L,total_reads=coverage)]
  } else {
    need(membership,c('regionID','tissue_analysis'),base)
    membership[,feature_id:=paste(dataset_name,regionID,sep=':')]
    values <- read_input(file.path(base,'sample_region_methylation.tsv'))
    need(values,c('regionID','sample','methyl','n_cpg','total_reads','methylated_reads'),base)
    values[,feature_id:=paste(dataset_name,regionID,sep=':')]
  }
  stopifnot(!anyDuplicated(values,by=c('feature_id','sample')),
    !anyDuplicated(membership,by=c('feature_id','tissue_analysis')),
    all(is.finite(values$methyl) & values$methyl>=0 & values$methyl<=1))
  membership[,dataset:=dataset_name]
  all_memberships[[dataset_name]] <- membership
  for (comp in c('CSF','Plasma')) for (comparison_name in contrasts) {
    name <- paste(tolower(comp),comparison_name,sep='_')
    prefix <- file.path(base,'differential_methylation',name)
    result <- read_input(paste0(prefix,'_results.tsv'))
    md <- read_input(paste0(prefix,'_samples.tsv'))
    need(md,c('sample','condition'),prefix)
    stopifnot(!anyDuplicated(md$sample),!anyNA(md$condition))
    need(result,c('chr','group_1','group_2','compartment','comparison','targeted_fdr'),prefix)
    stopifnot(nrow(result)>0,all(result$compartment==comp),
      all(result$comparison==comparison_name),uniqueN(result$group_1)==1,
      uniqueN(result$group_2)==1)
    if (dataset_name=='single_cpg') {
      need(result,c('pos','pval','diff'),prefix)
      stopifnot(!anyNA(result$pos),all(result$pos>=1))
      result[,`:=`(feature_id=paste('single_cpg',chr,pos,sep=':'),
        start=pos,end=pos,pvalue=pval,effect_beta=diff,model='DSS_unsmoothed')]
    } else {
      need(result,c('regionID','start','end','pvalue','difference'),prefix)
      result[,`:=`(feature_id=paste(dataset_name,regionID,sep=':'),
        effect_beta=difference,model='limma_trend')]
    }
    stopifnot(!anyDuplicated(result$feature_id),!anyNA(result$chr),
      !anyNA(result$start),!anyNA(result$end),all(result$start>=0 & result$end>=pmax(1L,result$start)),
      all(result$feature_id %in% membership$feature_id))
    result[,`:=`(dataset=dataset_name,analysis_id=name,
      effect_percentage_points=100*effect_beta,
      valid_test=is.finite(pvalue) & pvalue>=0 & pvalue<=1)]
    valid <- which(result$valid_test)
    # Audit the stored BH values but do not replace or re-adjust them.
    expected <- p.adjust(result$pvalue[valid],method='BH')
    stopifnot(all(is.finite(result$targeted_fdr[valid])),
      all(abs(result$targeted_fdr[valid]-expected)<1e-7),
      !any(is.finite(result$targeted_fdr[!result$valid_test])))
    result[,`:=`(nominal_positive=valid_test & pvalue<0.05,
      fdr_positive=valid_test & is.finite(targeted_fdr) & targeted_fdr<0.05,
      abs_effect_ge10=is.finite(effect_beta) & abs(effect_beta)>=0.10)]
    stopifnot(!any(result$fdr_positive & !result$nominal_positive))
    g1 <- result$group_1[[1]]; g2 <- result$group_2[[1]]
    stopifnot(all(md$condition %in% c(g1,g2)),all(c(g1,g2) %in% md$condition))
    result[,`:=`(n_group_1=sum(md$condition==g1),n_group_2=sum(md$condition==g2))]
    all_results[[paste(dataset_name,name)]] <- result
    count_tables[[paste(dataset_name,name)]] <- result[,.(
      dataset=dataset_name,compartment=comp,comparison=comparison_name,
      group_1=g1,n_group_1=sum(md$condition==g1),group_2=g2,n_group_2=sum(md$condition==g2),
      n_result_rows=.N,n_valid_tests=sum(valid_test),
      n_nominal_p05=sum(nominal_positive),
      n_nominal_p05_delta10=sum(nominal_positive & abs_effect_ge10),
      n_fdr05=sum(fdr_positive),n_fdr05_delta10=sum(fdr_positive & abs_effect_ge10))]
    for (id in result[nominal_positive==TRUE,feature_id]) {
      hit <- result[feature_id==id]
      v <- values[feature_id==id & sample %in% md$sample,
        .(sample,methylation_pct=100*methyl,n_cpg,methylated_reads,total_reads)]
      detail <- merge(md[,.(sample,condition)],v,by='sample',all.x=TRUE,sort=FALSE)
      detail[,`:=`(dataset=dataset_name,feature_id=id,analysis_id=name,
        compartment=comp,comparison=comparison_name,fdr_positive=hit$fdr_positive[[1]],
        mean_depth_per_cpg=total_reads/n_cpg)]
      all_details[[length(all_details)+1L]] <- detail
      obs <- detail[is.finite(methylation_pct)]
      a <- obs[condition==g1,methylation_pct]; b <- obs[condition==g2,methylation_pct]
      stopifnot(length(a)>=2,length(b)>=2)
      loo <- rbindlist(lapply(obs$sample,function(omitted) {
        keep <- obs[sample!=omitted]
        data.table(dataset=dataset_name,feature_id=id,analysis_id=name,
          omitted_sample=omitted,omitted_condition=obs[sample==omitted,condition],
          arithmetic_difference_pp=mean(keep[condition==g1,methylation_pct])-
            mean(keep[condition==g2,methylation_pct]))
      }))
      all_loo[[length(all_loo)+1L]] <- loo
      all_stability[[length(all_stability)+1L]] <- data.table(
        dataset=dataset_name,feature_id=id,analysis_id=name,
        fdr_positive=hit$fdr_positive[[1]],
        model_difference_pp=100*hit$effect_beta[[1]],
        arithmetic_difference_pp=mean(a)-mean(b),
        n_observed_group_1=length(a),n_observed_group_2=length(b),
        strict_sample_separation=max(a)<min(b) || min(a)>max(b),
        min_cpg=min(obs$n_cpg),max_cpg=max(obs$n_cpg),
        n_single_cpg_samples=sum(obs$n_cpg==1),
        loo_min_difference_pp=min(loo$arithmetic_difference_pp),
        loo_max_difference_pp=max(loo$arithmetic_difference_pp),
        loo_same_arithmetic_direction=all(sign(loo$arithmetic_difference_pp)==sign(mean(a)-mean(b))))
    }
  }
}
results <- rbindlist(all_results,fill=TRUE)
stopifnot(!anyDuplicated(results,by=c('feature_id','analysis_id')))
setorder(results,dataset,compartment,comparison,pvalue,feature_id)
positive <- results[nominal_positive==TRUE]
coordinates <- unique(results[,.(feature_id,dataset,chr,start,end)])
stopifnot(!anyDuplicated(coordinates$feature_id))
# Features retain their representation: overlapping CpGs/tiles are not the same test.
loci <- positive[,.(
  n_positive_findings=.N,n_fdr_findings=sum(fdr_positive),
  positive_comparisons=paste(sort(unique(analysis_id)),collapse=';'),
  fdr_comparisons=paste(sort(unique(analysis_id[fdr_positive])),collapse=';')
),by=feature_id]
loci <- merge(coordinates,loci,by='feature_id')
# Keep original promoter assignments separate from newly computed annotations.
if ('gene_name' %in% names(results)) {
  supplied_cols <- intersect(c('feature_id','gene_name','ensG'),names(results))
  supplied <- unique(results[dataset=='promoters',..supplied_cols])
  stopifnot(!anyDuplicated(supplied$feature_id))
  loci <- merge(loci,supplied,by='feature_id',all.x=TRUE)
}
members <- rbindlist(all_memberships,fill=TRUE)
discovery <- members[,.(tissue_analyses=paste(sort(unique(tissue_analysis)),collapse=';')),by=feature_id]
results <- merge(results,discovery,by='feature_id',all.x=TRUE,sort=FALSE)
positive <- merge(positive,discovery,by='feature_id',all.x=TRUE,sort=FALSE)
loci <- merge(loci,discovery,by='feature_id',all.x=TRUE,sort=FALSE)
members <- members[feature_id %in% positive$feature_id]
counts <- rbindlist(count_tables)
unique_counts <- results[,.(n_unique_tested=uniqueN(feature_id),
  n_unique_nominal=uniqueN(feature_id[nominal_positive]),
  n_unique_fdr=uniqueN(feature_id[fdr_positive]),
  n_nominal_findings=sum(nominal_positive),n_fdr_findings=sum(fdr_positive)),by=dataset]
# Write only after every input has passed schema, uniqueness and BH audits.
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write <- function(d,name) fwrite(d,file.path(out,name),sep='\t',na='NA')
write(results,'all_tested_results.tsv')
write(positive,'nominal_positive_results.tsv')
write(results[fdr_positive==TRUE],'fdr_positive_results.tsv')
write(loci,'unique_positive_loci.tsv')
write(members,'positive_tissue_membership.tsv')
write(counts,'positive_counts.tsv')
write(unique_counts,'unique_feature_counts.tsv')
empty <- data.table(dataset=character(),feature_id=character(),analysis_id=character())
write(if(length(all_details)) rbindlist(all_details,fill=TRUE) else empty,'sample_values.tsv')
write(if(length(all_loo)) rbindlist(all_loo,fill=TRUE) else empty,'leave_one_out.tsv')
write(if(length(all_stability)) rbindlist(all_stability,fill=TRUE) else empty,'descriptive_stability.tsv')
write(data.table(path=input_files,md5=unname(tools::md5sum(input_files))),'report_input_manifest.tsv')
writeLines(c('Unified cfDNA report; no models refitted and no FDR recomputed for reporting.',
  'Tissue candidate selection remains unchanged (regional tissue_fdr05).',
  'Nominal P<0.05 is exploratory; targeted FDR<0.05 is a nested subset.',
  'BH was checked against each original full comparison, not just positive rows.',
  'CpG model: DSS; regional model: limma. Their effect estimators need not match arithmetic averages.',
  'Leave-one-out differences are descriptive, not refitted inference.',
  'Regional coordinate endpoints preserved as supplied; no BED conversion.',
  'Unique feature counts retain representation; overlapping features are not deduplicated into one test.',
  'No inference of direction replication across unlike tissue and cfDNA contrasts.',
  capture.output(print(counts)),capture.output(print(unique_counts))),
  file.path(out,'report.txt'))
capture.output(sessionInfo(),file=file.path(out,'report_sessionInfo.txt'))
print(counts); print(unique_counts)
cat('\nReporting complete: ',out,'\nNo files deleted. Next run script 19.\n',sep='')
