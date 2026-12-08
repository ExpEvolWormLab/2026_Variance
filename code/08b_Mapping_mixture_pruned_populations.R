rm(list=ls());gc()
library(vcfR)
#library(ggplot2)
#install.packages("~/Downloads/rutilstimflutre-0.170.0.tar.gz")
#library(rutilstimflutre)
#library(ASRgenomics)
#devtools::install_github('deruncie/GridLMM')
library(GridLMM)
library(data.table)
#library(matrixStats)
#library(performance)
#library(lme4)
library(AGHmatrix)
#library(qqman)

## Map the original and the mixture-based area traits
## Same model and same filters as in 04b
load('RData/Preparatory_GLMM_corrected.RData')

## Remove the N2 line
all_data_genotyped_NGM=subset(all_data_genotyped_NGM,pop_label!="N2")
all_data_genotyped_NaCl=subset(all_data_genotyped_NaCl,pop_label!="N2")

## Keep only movies with n_alive >20
all_data_genotyped_NGM=subset(all_data_genotyped_NGM,n_alive>=20)
all_data_genotyped_NaCl=subset(all_data_genotyped_NaCl,n_alive>=20)

## Take the ln (log function) values for positive size and variance traits
## prop_small and relative_size_small are kept on their original scale.
## Zero means no detected small component, NA means an unsuccessful/ambiguous fit.
## relative_size_small is only defined on movies with a detected small component.
log_positive <- function(x){
  x[!is.finite(x) | x<=0]=NA_real_
  log(x)
}

vect_log_traits=c("area.F","var_area.F","CV2_area","area_adult","var_area_adult","CV2_area_adult","var_area_main")
vect_P_traits=c(paste0("ln_",vect_log_traits),"prop_small","relative_size_small")
stopifnot(all(c(vect_log_traits,"prop_small","relative_size_small") %in% names(all_data_genotyped_NGM)),
          all(c(vect_log_traits,"prop_small","relative_size_small") %in% names(all_data_genotyped_NaCl)))

for(traitID in vect_log_traits){
  all_data_genotyped_NGM[,paste0("ln_",traitID)]=log_positive(all_data_genotyped_NGM[,traitID])
  all_data_genotyped_NaCl[,paste0("ln_",traitID)]=log_positive(all_data_genotyped_NaCl[,traitID])
}

## Optional sensitivity analysis with the lognormal mixtures (same movie filters).
## Change to TRUE to also map the corresponding lognormal traits.
map_lognormal=FALSE
if(map_lognormal){
  vect_log_sensitivity=paste0(c("area_adult","var_area_adult","CV2_area_adult","var_area_main"),"_lognormal")
  for(traitID in vect_log_sensitivity){
    all_data_genotyped_NGM[,paste0("ln_",traitID)]=log_positive(all_data_genotyped_NGM[,traitID])
    all_data_genotyped_NaCl[,paste0("ln_",traitID)]=log_positive(all_data_genotyped_NaCl[,traitID])
  }
  vect_P_traits=c(vect_P_traits,paste0("ln_",vect_log_sensitivity),"prop_small_lognormal","relative_size_small_lognormal")
}

# Write to a new directory to keep the results of 04a/b unchanged
outdir="GridLMM_results_mixed_perCHR_pruned_population_mixture"
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)

# Prune the genotype matrix
genotype_pruned_08 <- read.vcfR('plink_pruning/pruning08/CeMEE.pruned.0.8.vcf.gz')
kept_pos_prune08 = genotype_pruned_08@fix[,3]
length(kept_pos_prune08) # 22,434

genotype_matrix = genotype_matrix[,colnames(genotype_matrix)%in%kept_pos_prune08]
CHR_genotype_matrix = tstrsplit(colnames(genotype_matrix),"_")[[1]]
CHR_genotype_matrix_pruned = tstrsplit(colnames(genotype_pruned_matrix),"_")[[1]]

## Keep the original data frames unchanged: the available movies differ between traits.
## Report the sample sizes before standardizing each trait in each environment.
summary_mapping=list();k=0
for(traitID in vect_P_traits){
  for(envID in c("NGM","NaCl")){
    d=if(envID=="NGM") all_data_genotyped_NGM else all_data_genotyped_NaCl
    y=d[,traitID]; keep=is.finite(y)
    k=k+1
    summary_mapping[[k]]=data.frame(trait=traitID,env_label=envID,n_movies=sum(keep),
                                    n_lines=length(unique(d$pop_label[keep])),
                                    n_phenotyped_lines=length(unique(d$phenotyped_line_ID[keep])),
                                    n_dates=length(unique(d$date_str[keep])),
                                    n_excluded=sum(!keep),mean=mean(y[keep]),sd=sd(y[keep]),
                                    n_zero=sum(y[keep]==0))
  }
}
summary_mapping=do.call(rbind,summary_mapping)
write.table(summary_mapping,file.path(outdir,"mapping_sample_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(summary_mapping)

## Reduced the pruned genotype matrix

for(traitID in vect_P_traits){
  print(traitID)
  data_NGM=droplevels(subset(all_data_genotyped_NGM,is.finite(all_data_genotyped_NGM[,traitID])))
  data_NaCl=droplevels(subset(all_data_genotyped_NaCl,is.finite(all_data_genotyped_NaCl[,traitID])))
  data_NGM$y=data_NGM[,traitID]
  data_NaCl$y=data_NaCl[,traitID]

  map_NGM=nrow(data_NGM)>1 && length(unique(data_NGM$pop_label))>1 && is.finite(sd(data_NGM$y)) && sd(data_NGM$y)>0
  map_NaCl=nrow(data_NaCl)>1 && length(unique(data_NaCl$pop_label))>1 && is.finite(sd(data_NaCl$y)) && sd(data_NaCl$y)>0
  if(map_NGM){data_NGM$y=as.numeric(scale(data_NGM$y))}else{warning(paste(traitID,"NGM: insufficient data or no variation"))}
  if(map_NaCl){data_NaCl$y=as.numeric(scale(data_NaCl$y))}else{warning(paste(traitID,"NaCl: insufficient data or no variation"))}
  if(!map_NGM && !map_NaCl) next

  for(chrID in c("I","II","III","IV","V","X")){
    
    genotype_matrix_CHR = genotype_matrix[,CHR_genotype_matrix==chrID]
    CHR_genotype_matrix_pruned_CHR=genotype_pruned_matrix[,!CHR_genotype_matrix_pruned==chrID]
    GRM_CHR <- Gmatrix(CHR_genotype_matrix_pruned_CHR, method="VanRaden")/2

    is.NA=colSums(is.na(genotype_matrix_CHR))
    
    if(map_NGM){
      gwas.NGM.CHR = GridLMM_GWAS(formula = y ~ 1 + logD + rel_humidity + temperature + population + session_id + (1|date_str) + (1|phenotyped_line_ID) + (1|pop_label),
                            test_formula = ~1, reduced_formula = ~0,
                            data = data_NGM, X = genotype_matrix_CHR[,is.NA==0,drop=FALSE],
                            X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 1 ,method = 'REML')
      NGM_results <- (gwas.NGM.CHR$results)
      write.table(NGM_results,file.path(outdir,paste0("gwas_results_",traitID,"_CHR_",chrID,"_NGM.txt")),quote=FALSE,row.names=FALSE)
    }

    if(map_NaCl){
      gwas.NaCl.CHR = GridLMM_GWAS(formula = y ~ 1 +logD + rel_humidity + temperature + population + session_id +(1|date_str) + (1|phenotyped_line_ID) + (1|pop_label),
                             test_formula = ~1, reduced_formula = ~0,
                             data = data_NaCl, X = genotype_matrix_CHR[,is.NA==0,drop=FALSE],
                             X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 1 ,method = 'REML')
      NaCl_results <- (gwas.NaCl.CHR$results)
      write.table(NaCl_results,file.path(outdir,paste0("gwas_results_",traitID,"_CHR_",chrID,"_NaCl.txt")),quote=FALSE,row.names=FALSE)
    }
  }
}
