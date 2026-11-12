rm(list=ls());gc()
library(vcfR)
library(ggplot2)
#install.packages("~/Downloads/rutilstimflutre-0.170.0.tar.gz")
library(rutilstimflutre)
library(ASRgenomics)
#devtools::install_github('deruncie/GridLMM')
library(GridLMM)
library(data.table)
library(matrixStats)
library(performance)
library(lme4)
library(AGHmatrix)
library(qqman)

## Repeat the old pipeline with the mean/variance but now correctly
#load('RData/Preparatory_GLMM_corrected.RData')

#all_data_genotyped_NaCl$ID=paste(all_data_genotyped_NaCl$date_str,all_data_genotyped_NaCl$pop_label,sep='_')
#plateMean = tapply(all_data_genotyped_NaCl$area.F,all_data_genotyped_NaCl$ID,mean,na.rm=TRUE)
#plateMed = tapply(all_data_genotyped_NaCl$area.F,all_data_genotyped_NaCl$ID,median,na.rm=TRUE)
#plateVar = tapply(all_data_genotyped_NaCl$area.F,all_data_genotyped_NaCl$ID,var,na.rm=TRUE)
#plateSd = tapply(all_data_genotyped_NaCl$area.F,all_data_genotyped_NaCl$ID,sd,na.rm=TRUE)
#plateNb = tapply(all_data_genotyped_NaCl$area.F,all_data_genotyped_NaCl$ID,length)

#rownames(cor_NaCl)=NULL
#cor_NaCl=merge(cor_NaCl,unique(all_data_genotyped_NaCl[,2:9]))
#dim(cor_NaCl)

#all_data_genotyped_NGM$ID=paste(all_data_genotyped_NGM$date_str,all_data_genotyped_NGM$pop_label,sep='_')
#plateMean = tapply(all_data_genotyped_NGM$area.F,all_data_genotyped_NGM$ID,mean,na.rm=TRUE)
#plateMed = tapply(all_data_genotyped_NGM$area.F,all_data_genotyped_NGM$ID,median,na.rm=TRUE)
#plateVar = tapply(all_data_genotyped_NGM$area.F,all_data_genotyped_NGM$ID,var,na.rm=TRUE)
#plateSd = tapply(all_data_genotyped_NGM$area.F,all_data_genotyped_NGM$ID,sd,na.rm=TRUE)
#plateNb = tapply(all_data_genotyped_NGM$area.F,all_data_genotyped_NGM$ID,length)

#cor_NGM=data.frame(ID=names(plateMed),area.F=plateMed,area.F.var=plateVar,area.F.sd=plateSd,area.F.CV=plateSd/plateMean,nb_tracks=plateNb)
#rownames(cor_NGM)=NULL
#cor_NGM=merge(cor_NGM,unique(all_data_genotyped_NGM[,2:9]))
#dim(cor_NGM)

### Replace :
#all_data_genotyped_NaCl=cor_NaCl
#all_data_genotyped_NGM=cor_NGM
  
#rm(plateMean,plateMed,plateSd,plateVar,plateNb,cor_NaCl,cor_NGM)
#save(list=ls(),file='RData/Preparatory_GLMM_corrected_averaged.RData')

load('RData/Preparatory_GLMM_corrected_averaged.RData')

vect_P_traits = c("area.F","area.F.var","area.F.sd","area.F.CV")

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
    GRM_CHR <- Gmatrix(CHR_genotype_matrix_pruned_CHR, method="VanRaden") 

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