rm(list=ls());gc()
#library(vcfR)
#library(ggplot2)
#install.packages("~/Downloads/rutilstimflutre-0.170.0.tar.gz")
#library(rutilstimflutre)
#library(ASRgenomics)
#devtools::install_github('deruncie/GridLMM')
#library(GridLMM)
#library(data.table)
#library(matrixStats)
#library(performance)
#library(lme4)
#library(AGHmatrix)
#library(qqman)

## Repeat the old pipeline with the mean/variance but now correctly
load('RData/Preparatory_GLMM_corrected.RData')

## Remove the N2 line
all_data_genotyped_NGM=subset(all_data_genotyped_NGM,pop_label!="N2")
all_data_genotyped_NaCl=subset(all_data_genotyped_NaCl,pop_label!="N2")

## Keep only movies with n_alive >20
all_data_genotyped_NGM=subset(all_data_genotyped_NGM,n_alive>=20)
all_data_genotyped_NaCl=subset(all_data_genotyped_NaCl,n_alive>=20)

## Take the ln (log function) values
all_data_genotyped_NaCl$ln_area.F = log(all_data_genotyped_NaCl$area.F)
all_data_genotyped_NaCl$ln_var_area.F = log(all_data_genotyped_NaCl$var_area.F)
all_data_genotyped_NaCl$ln_CV2_area = log(all_data_genotyped_NaCl$CV2_area)

all_data_genotyped_NGM$ln_area.F = log(all_data_genotyped_NGM$area.F)
all_data_genotyped_NGM$ln_var_area.F = log(all_data_genotyped_NGM$var_area.F)
all_data_genotyped_NGM$ln_CV2_area = log(all_data_genotyped_NGM$CV2_area)

vect_P_traits = c("ln_area.F","ln_var_area.F","ln_CV2_area")

CHR_genotype_matrix = tstrsplit(colnames(genotype_matrix),"_")[[1]]
CHR_genotype_matrix_pruned = tstrsplit(colnames(genotype_pruned_matrix),"_")[[1]]

## Reduced the pruned genotype matrix

for(traitID in vect_P_traits){
  print(traitID)
  all_data_genotyped_NGM$y=all_data_genotyped_NGM[,traitID]
  all_data_genotyped_NaCl$y=all_data_genotyped_NaCl[,traitID]
  
  all_data_genotyped_NGM$y= scale(all_data_genotyped_NGM$y)
  all_data_genotyped_NaCl$y= scale(all_data_genotyped_NaCl$y)
  
  for(chrID in c("I","II","III","IV","V","X")){
    
    genotype_matrix_CHR = genotype_matrix[,CHR_genotype_matrix==chrID]
    CHR_genotype_matrix_pruned_CHR=genotype_pruned_matrix[,!CHR_genotype_matrix_pruned==chrID]
    GRM_CHR <- Gmatrix(CHR_genotype_matrix_pruned_CHR, method="VanRaden")/2

    is.NA=colSums(is.na(genotype_matrix_CHR))
    
    if(traitID %in% c("area.F","area.F.CV")){
    gwas.NGM.CHR = GridLMM_GWAS(formula = y ~ 1 + logD + rel_humidity + temperature + (1|date_str) + (1|pop_label) + (1|session_id),
                            test_formula = ~1, reduced_formula = ~0,
                            data = all_data_genotyped_NGM, X = genotype_matrix_CHR[,is.NA==0],
                            X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 15 ,method = 'REML')
    
    
    gwas.NaCl.CHR = GridLMM_GWAS(formula = y ~ 1 +logD + rel_humidity + temperature + (1|date_str) + (1|pop_label) + (1|session_id),
                             test_formula = ~1, reduced_formula = ~0,
                             data = all_data_genotyped_NaCl, X = genotype_matrix_CHR[,is.NA==0],
                             X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 15 ,method = 'REML')
    }else{
      
      gwas.NGM.CHR = GridLMM_GWAS(formula = y ~ 1 + area.F + logD + rel_humidity + temperature + (1|date_str) + (1|pop_label) + (1|session_id),
                                  test_formula = ~1, reduced_formula = ~0,
                                  data = all_data_genotyped_NGM, X = genotype_matrix_CHR[,is.NA==0],
                                  X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 15 ,method = 'REML')
      
      
      gwas.NaCl.CHR = GridLMM_GWAS(formula = y ~ 1 + area.F + logD + rel_humidity + temperature + (1|date_str) + (1|pop_label) + (1|session_id),
                                   test_formula = ~1, reduced_formula = ~0,
                                   data = all_data_genotyped_NaCl, X = genotype_matrix_CHR[,is.NA==0],
                                   X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 15 ,method = 'REML')
      
    }
    
    NGM_results <- (gwas.NGM.CHR$results)
    write.table(NGM_results,paste0("GridLMM_results_mixed_perCHR/gwas_results_",traitID,"_CHR_",chrID,"_NGM.txt"),quote=FALSE,row.names=FALSE)
    NaCl_results <- (gwas.NaCl.CHR$results)
    write.table(NaCl_results,paste0("GridLMM_results_mixed_perCHR/gwas_results_",traitID,"_CHR_",chrID,"_NaCl.txt"),quote=FALSE,row.names=FALSE)
    
  }
  
}