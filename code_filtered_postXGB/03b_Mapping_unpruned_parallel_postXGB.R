## Linux. From 2026_Variance, run with Rscript, one BLAS thread per worker.
stopifnot(.Platform$OS.type=="unix")
library(parallel)
library(data.table)
library(GridLMM)
library(AGHmatrix)
load("RData/Preparatory_GLMM_postXGB.RData")
set.seed(18122026)

outdir="GridLMM_results_mixed_perCHR_population"
setDTthreads(1L)
dir.create(outdir,showWarnings=FALSE)
stopifnot(ncol(genotype_matrix)>0,
          identical(rownames(genotype_matrix),rownames(genotype_pruned_matrix)))

## Same movies for mean, variance and CV2 in each medium.
datasets=list(NGM=all_data_genotyped_NGM,NaCl=all_data_genotyped_NaCl)
vect_P_traits=c("ln_area.F","ln_var_area.F","ln_CV2_area")
logs=setNames(paste0("output_03b_postXGB_",vect_P_traits,".txt"),vect_P_traits)
for(f in logs) cat("Starting unpruned scans",as.character(Sys.time()),"\n",file=f)
completed=0L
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
         file.path(outdir,paste0("postXGB_movies_",env,".tsv")),sep="\t")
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

  cat("Chromosome",chrID,"-",ncol(X),"markers. Starting three traits in parallel.\n")
  flush(stdout())
  run_trait=function(traitID){
    con=file(logs[[traitID]],open="at")
    sink(con)
    sink(con,type="message")
    on.exit({sink(type="message");sink();close(con)},add=TRUE)
    set.seed(18122026L + match(traitID,vect_P_traits) + 10L*match(chrID,c("I","II","III","IV","V","X")))
    tryCatch({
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
      outfile=file.path(outdir,paste0("gwas_results_",traitID,"_CHR_",chrID,"_",env,"_postXGB.txt"))
      tmp=tempfile(tmpdir=outdir)
      write.table(gwas.CHR$results,tmp,quote=FALSE,row.names=FALSE)
      stopifnot(file.rename(tmp,outfile))
      cat("Completed",traitID,chrID,env,"\n")
      flush(con)
      rm(gwas.CHR)
    }
    TRUE
    },error=function(e){
      cat("ERROR",conditionMessage(e),"\n")
      FALSE
    })
  }
  ok=mclapply(vect_P_traits,run_trait,mc.cores=3L,mc.preschedule=FALSE)
  failed=!vapply(ok,isTRUE,logical(1))
  if(any(failed)) stop("Failed on ",chrID,". Inspect ",paste(logs[failed],collapse=", "))
  completed=completed+6L
  cat(completed,"/ 36 scans completed\n")
  flush(stdout())
  rm(X,GRM_CHR);gc()
}
capture.output(sessionInfo(),file=file.path(outdir,"postXGB_session.txt"))
