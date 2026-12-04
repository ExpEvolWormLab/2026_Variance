rm(list=ls())
gc()
library(data.table)
library(cluster)
library(dplyr)
library(igraph)
library(parallel)
library(qqman)


vect_P_traits = c("ln_area.F","ln_var_area.F","ln_CV2_area")
vect_P_traits_bothEnv <- c(paste0(vect_P_traits,"_NGM"),paste0(vect_P_traits,"_NaCl"))

trait_ID=0

### Load all results and concatenate them
for(env_label in c("NGM","NaCl")){
  print(env_label)
  for(traitJ in vect_P_traits){
    print(traitJ)
    trait_ID=trait_ID+1
    # concatenate all the CHR
    all_GWAS.temp=NULL
    for(i in c("I","II","III","IV","V","X")){
      
        temp.file=read.table(paste0("GridLMM_results_mixed_perCHR_population/gwas_results_",traitJ,"_CHR_",i,"_",env_label,".txt"),h=TRUE)
        max_beta= max(as.numeric(tstrsplit(names(temp.file),"beta.")[[2]]),na.rm=TRUE)
        all_GWAS.temp=rbind(all_GWAS.temp,temp.file[,c("X_ID",paste0("beta.",max_beta),"p_value_REML")])
        

    }
    
    names(all_GWAS.temp)=c("rs",paste0("beta_T",trait_ID),paste0("pvalue_T",trait_ID))
    
    all_GWAS.temp$chr = factor(tstrsplit(all_GWAS.temp$rs,"_")[[1]],levels=c("I","II","III","IV","V","X","MtDNA"))
    all_GWAS.temp$ps = as.numeric(tstrsplit(all_GWAS.temp$rs,"_")[[2]])
    all_GWAS.temp=all_GWAS.temp[order(all_GWAS.temp$chr,all_GWAS.temp$ps),]
    
    data_manhattan = data.frame(CHR=as.numeric(all_GWAS.temp$chr),BP=all_GWAS.temp$ps,SNP=c(1:nrow(all_GWAS.temp)),
                                P=-log10(p.adjust(all_GWAS.temp[,paste0("pvalue_T",trait_ID)],method="BH")))
    
    data_manhattan=subset(data_manhattan,CHR!=7)
    
    pdf(paste0("plots_mapping/03A/Manhattan_GWAS_Trait_",traitJ,"_",env_label,".pdf"),w=10)
    manhattan(data_manhattan, chr="CHR", bp="BP", snp="SNP", p="P" ,logp=FALSE,
              highlight=data_manhattan$SNP[data_manhattan$is_sign],cex=.6,suggestiveline=-log10(0.2),genomewideline= -log10(0.3))
    abline(h=-log10(0.05),col="red")
    dev.off()
    
    if(trait_ID==1){
      all_GWAS=all_GWAS.temp
    }else{
      all_GWAS=merge(all_GWAS,all_GWAS.temp)
    }
    
  }
}
dim(all_GWAS)
save(list=c("all_GWAS"),file='RData/03B_All_Gwas.RData')

