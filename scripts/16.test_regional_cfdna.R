library(data.table)
library(limma)

# Run from radnec_sig after script 15.
# Usage: Rscript scripts/16.test_regional_cfdna.R [fdr|nominal]
# Argument refers to TISSUE selection only. All cfDNA outputs include raw P
# and targeted BH FDR regardless of tissue selection mode.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>1L) stop('Usage: Rscript scripts/16.test_regional_cfdna.R [fdr|nominal]')
selection <- if (length(args)) args[1] else 'fdr'
if (!selection %in% c('fdr','nominal')) stop('Selection must be fdr or nominal')
root <- file.path('results/regional_cfdna',paste0('tissue_',selection,'05'))
samples <- fread(file.path(root,'samples.tsv'))
stopifnot(!anyDuplicated(samples$sample), !anyNA(samples$condition),
          all(samples$compartment %in% c('CSF','Plasma')))
contrasts <- data.table(
  comparison=c('rn_vs_recurrent','rn_vs_primary','recurrent_vs_primary'),
  group_1=c('Radionecrosis','Radionecrosis','Recurrent GBM'),
  group_2=c('Recurrent GBM','Primary GBM','Primary GBM'))
all_summaries <- list()
for (dataset in c('tiles_5kb','promoters')) {
  base <- file.path(root,dataset)
  targets <- fread(file.path(base,'candidate_regions.tsv'))
  if (!nrow(targets)) next
  values <- fread(file.path(base,'sample_region_methylation.tsv'))
  membership <- fread(file.path(base,'tissue_candidate_membership.tsv'))
  stopifnot(!anyDuplicated(values,by=c('sample','regionID')),
            all(values$sample %in% samples$sample),
            all(values$regionID %in% targets$regionID),
            all(is.finite(values$methyl)),all(values$methyl>=0 & values$methyl<=1))
  out <- file.path(base,'differential_methylation')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  for (comp in c('CSF','Plasma')) {
    for (i in seq_len(nrow(contrasts))) {
      ct <- contrasts[i]
      name <- paste(tolower(comp),ct$comparison,sep='_')
      md <- samples[compartment==comp &
        condition %in% c(ct$group_1,ct$group_2),.(sample,condition)]
      group1 <- md$condition==ct$group_1
      n1 <- sum(group1)
      n2 <- sum(!group1)
      if (min(n1,n2)<2L) stop('Insufficient independent samples in ',name)
      d <- values[sample %in% md$sample]
      y <- matrix(NA_real_,nrow=nrow(targets),ncol=nrow(md),
                  dimnames=list(as.character(targets$regionID),md$sample))
      y[cbind(match(d$regionID,targets$regionID),match(d$sample,md$sample))] <- d$methyl
      observed1 <- rowSums(is.finite(y[,group1,drop=FALSE]))
      observed2 <- rowSums(is.finite(y[,!group1,drop=FALSE]))
      keep <- observed1>=max(2L,ceiling(.50*n1)) &
              observed2>=max(2L,ceiling(.50*n2))
      rows <- which(keep)
      summary_row <- data.table(dataset=dataset,compartment=comp,
        comparison=ct$comparison,group_1=ct$group_1,n_group_1=n1,
        group_2=ct$group_2,n_group_2=n2,n_candidates=nrow(targets),
        n_eligible_regions=length(rows),n_valid_tests=0L,n_nominal_p05=0L,
        n_nominal_p05_delta10=0L,n_targeted_fdr05=0L,
        n_targeted_fdr05_delta10=0L,n_higher_nominal=0L,n_lower_nominal=0L,
        status='complete')
      fwrite(md,file.path(out,paste0(name,'_samples.tsv')),sep='\t')
      if (length(rows)<2L) {
        summary_row[,status:='Fewer than 2 eligible regions; no moderated fit']
        all_summaries[[length(all_summaries)+1L]] <- summary_row
        next
      }
      y <- y[rows,,drop=FALSE]
      design <- cbind(intercept=1,group1=as.integer(group1))
      fit <- limma::eBayes(limma::lmFit(y,design),trend=TRUE)
      result <- copy(targets[rows])
      result[,`:=`(compartment=comp,comparison=ct$comparison,
        group_1=ct$group_1,group_2=ct$group_2,
        mean_group_1=rowMeans(y[,group1,drop=FALSE],na.rm=TRUE),
        mean_group_2=rowMeans(y[,!group1,drop=FALSE],na.rm=TRUE),
        difference=as.numeric(fit$coefficients[,2]),
        t_statistic=as.numeric(fit$t[,2]),pvalue=as.numeric(fit$p.value[,2]),
        n_observed_group_1=observed1[rows],n_observed_group_2=observed2[rows],
        targeted_fdr=NA_real_)]
      valid <- which(is.finite(result$pvalue) & result$pvalue>=0 & result$pvalue<=1)
      result[valid,targeted_fdr:=p.adjust(pvalue,method='BH')]
      result[,difference_percentage_points:=100*difference]
      setorder(result,targeted_fdr,pvalue)
      fwrite(result,file.path(out,paste0(name,'_results.tsv')),sep='\t',na='NA')
      fwrite(result[is.finite(pvalue) & pvalue<.05],
        file.path(out,paste0(name,'_nominal_p05.tsv')),sep='\t',na='NA')
      fwrite(result[is.finite(targeted_fdr) & targeted_fdr<.05],
        file.path(out,paste0(name,'_targeted_fdr05.tsv')),sep='\t',na='NA')
      annotated <- merge(result,membership,by='regionID',all.x=TRUE,
                         allow.cartesian=TRUE,sort=FALSE)
      fwrite(annotated,file.path(out,paste0(name,'_tissue_membership.tsv')),
             sep='\t',na='NA')
      # Counts refer to unique regions, never annotation-expanded rows.
      summary_row[,`:=`(
        n_valid_tests=length(valid),
        n_nominal_p05=sum(result$pvalue<.05,na.rm=TRUE),
        n_nominal_p05_delta10=sum(result$pvalue<.05 &
          abs(result$difference)>=.10,na.rm=TRUE),
        n_targeted_fdr05=sum(result$targeted_fdr<.05,na.rm=TRUE),
        n_targeted_fdr05_delta10=sum(result$targeted_fdr<.05 &
          abs(result$difference)>=.10,na.rm=TRUE),
        n_higher_nominal=sum(result$pvalue<.05 & result$difference>0,na.rm=TRUE),
        n_lower_nominal=sum(result$pvalue<.05 & result$difference<0,na.rm=TRUE))]
      all_summaries[[length(all_summaries)+1L]] <- summary_row
      print(summary_row)
      fwrite(rbindlist(all_summaries),file.path(root,'summary.tsv'),sep='\t')
    }
  }
}
if (length(all_summaries)) {
  summary_table <- rbindlist(all_summaries)
  fwrite(summary_table,file.path(root,'summary.tsv'),sep='\t')
  print(summary_table)
} else cat('No tissue candidates in either representation. No cfDNA tests performed.\n')
writeLines(c(
  'Independent specimens within compartment; plasma/CSF pairing not modeled across compartments.',
  'Three pairwise comparisons per compartment; metastasis/unclassified not tested.',
  'Response: equally weighted average of available CpG dyad fractions per sample-region.',
  'Model: sample-level unweighted limma; eBayes(trend=TRUE); no covariates.',
  'At least 50% of each group and at least 2 measured samples per group.',
  'At least 2 eligible regions for empirical Bayes fit.',
  'Targeted BH correction per comparison and representation across the eligible candidate union.',
  'Raw P<0.05 is exploratory and not multiplicity controlled.',
  'Same region boundaries do not guarantee the same CpGs measured across specimens/platforms.',
  'Do not infer direction replication across non-equivalent tissue and cfDNA contrasts.'
),file.path(root,'testing_settings.txt'))
capture.output(sessionInfo(),file=file.path(root,'testing_sessionInfo.txt'))
