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

## Repeat the old pipeline with the mean/variance but now correctly
load('RData/Preparatory_GLMM_corrected.RData')

all_data_genotyped = rbind(all_data_genotyped_NGM,all_data_genotyped_NaCl)
## Remove the N2 line
all_data_genotyped=subset(all_data_genotyped,pop_label!="N2")
## Keep only movies with n_alive >20
all_data_genotyped=subset(all_data_genotyped,n_alive>=20)

## Take the ln (log function) values
all_data_genotyped$ln_area.F = log(all_data_genotyped$area.F)
all_data_genotyped$ln_var_area.F = log(all_data_genotyped$var_area.F)
all_data_genotyped$ln_CV2_area = log(all_data_genotyped$CV2_area)

vect_P_traits = c("ln_area.F","ln_var_area.F","ln_CV2_area")

# Prune the genotype matrix
genotype_pruned_08 <- read.vcfR('plink_pruning/pruning08/CeMEE.pruned.0.8.vcf.gz')
kept_pos_prune08 = genotype_pruned_08@fix[,3]
length(kept_pos_prune08) # 22,434

genotype_matrix = genotype_matrix[,colnames(genotype_matrix)%in%kept_pos_prune08]
CHR_genotype_matrix = tstrsplit(colnames(genotype_matrix),"_")[[1]]
CHR_genotype_matrix_pruned = tstrsplit(colnames(genotype_pruned_matrix),"_")[[1]]

## Phenotyped line times environment as random effect
all_data_genotyped$phenotyped_line_ID_env = paste(all_data_genotyped$phenotyped_line_ID,all_data_genotyped$env_label,sep='_')

## Reduced the pruned genotype matrix

for(traitID in vect_P_traits){
  print(traitID)
  all_data_genotyped$y=all_data_genotyped[,traitID]
  all_data_genotyped$y= scale(all_data_genotyped$y)
  
  for(chrID in c("I","II","III","IV","V","X")){
    print(chrID)
    genotype_matrix_CHR = genotype_matrix[,CHR_genotype_matrix==chrID]
    CHR_genotype_matrix_pruned_CHR=genotype_pruned_matrix[,!CHR_genotype_matrix_pruned==chrID]
    GRM_CHR <- Gmatrix(CHR_genotype_matrix_pruned_CHR, method="VanRaden")/2

    is.NA=colSums(is.na(genotype_matrix_CHR))
    

    gwas.combined.CHR = GridLMM_GWAS(formula = y ~ 1 + logD + rel_humidity + temperature + env_label + session_id + (1|date_str) + (1|phenotyped_line_ID_env) + (1|pop_label),
                            test_formula = ~1, reduced_formula = ~0,
                            data = all_data_genotyped, X = genotype_matrix_CHR[,is.NA==0],
                            X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 1 ,method = 'REML')


    combined_results <- (gwas.combined.CHR$results)
    write.table(combined_results,paste0("GridLMM_results_mixed_perCHR_combined_pruned/gwas_results_",traitID,"_CHR_",chrID,".txt"),quote=FALSE,row.names=FALSE)

    gwas.combined.CHR.with.pop = GridLMM_GWAS(formula = y ~ 1 + logD + rel_humidity + temperature + env_label + session_id + population + (1|date_str) + (1|phenotyped_line_ID_env) + (1|pop_label),
                                     test_formula = ~1, reduced_formula = ~0,
                                     data = all_data_genotyped, X = genotype_matrix_CHR[,is.NA==0],
                                     X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 1 ,method = 'REML')
    
    combined_with_pop_results <- (gwas.combined.CHR.with.pop$results)
    write.table(combined_with_pop_results,paste0("GridLMM_results_mixed_perCHR_combined_pruned_with_pop/gwas_results_",traitID,"_CHR_",chrID,".txt"),quote=FALSE,row.names=FALSE)

    }
  
}
