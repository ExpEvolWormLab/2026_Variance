## Run from 2026_Variance via 03b or 04b.
library(data.table)
library(GridLMM)
library(AGHmatrix)
load("RData/Preparatory_GLMM_noLarge.RData")
set.seed(18122026)

outdir="GridLMM_results_mixed_perCHR_population"
if(pruned){
  library(vcfR)
  genotype_pruned_08=read.vcfR("plink_pruning/pruning08/CeMEE.pruned.0.8.vcf.gz")
  kept_pos_prune08=genotype_pruned_08@fix[,3]
  genotype_matrix=genotype_matrix[,colnames(genotype_matrix) %in% kept_pos_prune08,drop=FALSE]
  outdir="GridLMM_results_mixed_perCHR_pruned_population"
}
dir.create(outdir,showWarnings=FALSE)
stopifnot(ncol(genotype_matrix)>0,
          identical(rownames(genotype_matrix),rownames(genotype_pruned_matrix)))

## Same movies for mean, variance and CV2 in each medium.
datasets=list(NGM=all_data_genotyped_NGM,NaCl=all_data_genotyped_NaCl)
vect_P_traits=c("ln_area.F","ln_var_area.F","ln_CV2_area")
scan_traits=if(Sys.getenv("CV2_ONLY","0")=="1") "ln_CV2_area" else vect_P_traits
for(env in names(datasets)){
  d=datasets[[env]]
  d=subset(d,pop_label!="N2" & n_alive>=20 &
             is.finite(area.F) & area.F>0 & is.finite(var_area.F) & var_area.F>0)
  for(v in c("population","session_id","date_str","phenotyped_line_ID","pop_label"))
    d[[v]]=factor(d[[v]])
  stopifnot(nrow(d)>1,all(d$pop_label %in% rownames(genotype_matrix)),
            !anyDuplicated(d$exper_data_id),
            all(complete.cases(d[,c("population","session_id","date_str","phenotyped_line_ID","pop_label")])))
  for(v in c("logD","temperature","rel_humidity")){
    d[[v]]=as.numeric(d[[v]])
    stopifnot(all(is.finite(d[[v]])))
  }
  d$ln_area.F=log(d$area.F)
  d$ln_var_area.F=log(d$var_area.F)
  stopifnot("CV2_area" %in% names(d),all(is.finite(d$CV2_area) & d$CV2_area>0),
            isTRUE(all.equal(d$CV2_area,d$var_area.F/d$area.F^2,check.attributes=FALSE)))
  d$ln_CV2_area=log(d$CV2_area)
  datasets[[env]]=d
  fwrite(d[,c("file_id","exper_data_id","phenotyped_line_ID","pop_label","population",
              "n_alive","n_tracks_used",vect_P_traits)],
         file.path(outdir,paste0("noLarge_movies_",env,".tsv")),sep="\t")
  cat(env,nrow(d),"movies and",nlevels(d$phenotyped_line_ID),"lines\n")
}

CHR_genotype_matrix=sub("_.*","",colnames(genotype_matrix))
CHR_genotype_matrix_pruned=sub("_.*","",colnames(genotype_pruned_matrix))

## Compute the leave-one-chromosome-out kinship once per chromosome.
for(chrID in c("I","II","III","IV","V","X")){
  X=genotype_matrix[,CHR_genotype_matrix==chrID,drop=FALSE]
  X=X[,colSums(is.na(X))==0,drop=FALSE]
  stopifnot(ncol(X)>0,any(CHR_genotype_matrix_pruned==chrID))
  GRM_CHR=Gmatrix(genotype_pruned_matrix[,CHR_genotype_matrix_pruned!=chrID,drop=FALSE],
                  method="VanRaden")/2
  stopifnot(identical(rownames(X),rownames(GRM_CHR)),
            identical(rownames(X),colnames(GRM_CHR)),all(is.finite(GRM_CHR)))

  for(traitID in scan_traits){
    for(env in names(datasets)){
      cat("Starting",traitID,chrID,env,"\n")
      d=datasets[[env]]
      d$y=as.numeric(scale(d[[traitID]]))
      stopifnot(all(is.finite(d$y)))

      gwas.CHR=GridLMM_GWAS(
        formula = y ~ 1 + logD + rel_humidity + temperature + population + session_id +
          (1|date_str) + (1|phenotyped_line_ID) + (1|pop_label),
        test_formula = ~1, reduced_formula = ~0,
        data = d, X = X, X_ID = "pop_label",
        relmat = list(pop_label = GRM_CHR), mc.cores = 1, method = "REML")
      stopifnot(NROW(gwas.CHR$results)>0)
      outfile=file.path(outdir,paste0("gwas_results_",traitID,"_CHR_",chrID,"_",env,"_noLarge.txt"))
      write.table(gwas.CHR$results,outfile,quote=FALSE,row.names=FALSE)
    }
  }
}
capture.output(sessionInfo(),file=file.path(outdir,"noLarge_session.txt"))
