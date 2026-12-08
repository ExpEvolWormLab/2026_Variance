rm(list=ls());gc()
## Parallelize independent GWAS, not the SNP tests inside each GWAS.
## Set GWAS_CORES=32 before running the script to use all 32 cores.
n.cores=as.integer(Sys.getenv("GWAS_CORES","16"))
stopifnot(length(n.cores)==1,!is.na(n.cores),n.cores>=1)
if(.Platform$OS.type=="windows" && n.cores>1){
  warning("mclapply requires Linux/macOS; using one core")
  n.cores=1L
}
## Avoid nested BLAS/OpenMP threads when running several GridLMM models.
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1",BLIS_NUM_THREADS="1",OMP_THREAD_LIMIT="1")
library(parallel)
library(vcfR)
#library(ggplot2)
#install.packages("~/Downloads/rutilstimflutre-0.170.0.tar.gz")
#library(rutilstimflutre)
#library(ASRgenomics)
#devtools::install_github('deruncie/GridLMM')
library(GridLMM)
library(data.table)
setDTthreads(1)
if(requireNamespace("RhpcBLASctl",quietly=TRUE)){
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
}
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

## Calculate the LOCO GRM and keep the SNPs without NA once per chromosome
vect_CHR=c("I","II","III","IV","V","X")
list_GRM_CHR=list();list_genotype_CHR=list()
for(chrID in vect_CHR){
  genotype_matrix_CHR = genotype_matrix[,CHR_genotype_matrix==chrID,drop=FALSE]
  CHR_genotype_matrix_pruned_CHR=genotype_pruned_matrix[,!CHR_genotype_matrix_pruned==chrID,drop=FALSE]
  GRM_CHR <- Gmatrix(CHR_genotype_matrix_pruned_CHR, method="VanRaden")/2
  is.NA=colSums(is.na(genotype_matrix_CHR))
  list_genotype_CHR[[chrID]]=genotype_matrix_CHR[,is.NA==0,drop=FALSE]
  list_GRM_CHR[[chrID]]=GRM_CHR
}
rm(genotype_pruned_08,genotype_matrix_CHR,CHR_genotype_matrix_pruned_CHR,GRM_CHR)
gc()

## Prepare the data once for each trait and environment
## The standardization and the movies kept are the same as in the serial script.
list_data=list()
for(traitID in vect_P_traits){
  for(envID in c("NGM","NaCl")){
    d=if(envID=="NGM") all_data_genotyped_NGM else all_data_genotyped_NaCl
    d=droplevels(d[is.finite(d[,traitID]),,drop=FALSE])
    d$y=d[,traitID]
    map=nrow(d)>1 && length(unique(d$pop_label))>1 && is.finite(sd(d$y)) && sd(d$y)>0
    if(map){
      d$y=as.numeric(scale(d$y))
      list_data[[paste(traitID,envID,sep="_")]]=d
    }else{
      warning(paste(traitID,envID,": insufficient data or no variation"))
    }
  }
}

## One job = one trait, one chromosome and one environment
jobs=expand.grid(envID=c("NGM","NaCl"),chrID=vect_CHR,traitID=vect_P_traits,stringsAsFactors=FALSE)
logdir=file.path(outdir,"logs")
dir.create(logdir,showWarnings=FALSE,recursive=TRUE)

run_GWAS <- function(i){
  traitID=jobs$traitID[i];chrID=jobs$chrID[i];envID=jobs$envID[i]
  key=paste(traitID,chrID,envID,sep="_")
  start=Sys.time()
  status <- function(state,info=""){
    data.frame(traitID=traitID,chrID=chrID,envID=envID,status=state,
               elapsed_min=as.numeric(difftime(Sys.time(),start,units="mins")),message=info,
               stringsAsFactors=FALSE)
  }
  data=list_data[[paste(traitID,envID,sep="_")]]
  if(is.null(data)) return(status("skipped","Insufficient data or no variation"))

  message("Starting ",key)
  log_file=file.path(logdir,paste0(key,".log"))
  log_con=file(log_file,open="wt")
  sink(log_con)
  sink(log_con,type="message")
  old_warn=options(warn=1)
  result_file=file.path(outdir,paste0("gwas_results_",traitID,"_CHR_",chrID,"_",envID,".txt"))
  temp_file=paste0(result_file,".tmp.",Sys.getpid())
  on.exit({
    options(old_warn)
    sink(type="message")
    sink()
    close(log_con)
    if(file.exists(temp_file)) unlink(temp_file)
  },add=TRUE)

  tryCatch({
    cat("Starting",key,as.character(start),"\n")
    genotype_matrix_CHR=list_genotype_CHR[[chrID]]
    GRM_CHR=list_GRM_CHR[[chrID]]
    if(ncol(genotype_matrix_CHR)==0) stop("No SNPs without NA")

    if(envID=="NGM"){
      gwas.CHR = GridLMM_GWAS(formula = y ~ 1 + logD + rel_humidity + temperature + population + session_id + (1|date_str) + (1|phenotyped_line_ID) + (1|pop_label),
                             test_formula = ~1, reduced_formula = ~0,
                             data = data, X = genotype_matrix_CHR,
                             X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 1 ,method = 'REML')
    }else{
      gwas.CHR = GridLMM_GWAS(formula = y ~ 1 +logD + rel_humidity + temperature + population + session_id +(1|date_str) + (1|phenotyped_line_ID) + (1|pop_label),
                             test_formula = ~1, reduced_formula = ~0,
                             data = data, X = genotype_matrix_CHR,
                             X_ID = 'pop_label', relmat = list(pop_label = GRM_CHR), mc.cores = 1 ,method = 'REML')
    }
    results <- (gwas.CHR$results)
    if(is.null(results) || NROW(results)==0) stop("GridLMM returned no results")
    write.table(results,temp_file,quote=FALSE,row.names=FALSE)
    ## Publish the result only once the full file has been written.
    if(!file.rename(temp_file,result_file)) stop("Could not rename the result file")
    cat("Finished",key,as.character(Sys.time()),"\n")
    status("ok")
  },error=function(e){
    message(conditionMessage(e))
    status("failed",conditionMessage(e))
  })
}

## Run the independent scans in parallel (Linux/macOS).
## Dynamic scheduling: a new scan starts as soon as a core becomes available.
## Keep mc.cores=1 inside GridLMM_GWAS to avoid nested parallelism.
n.cores=min(n.cores,nrow(jobs))
cat(nrow(jobs),"GWAS jobs with",n.cores,"parallel workers\n")
results_parallel=mclapply(seq_len(nrow(jobs)),run_GWAS,
                          mc.cores=n.cores,mc.preschedule=FALSE)

## Detect workers that failed or were killed (e.g. because of insufficient RAM).
for(i in seq_len(nrow(jobs))){
  if(!is.data.frame(results_parallel[[i]]) || nrow(results_parallel[[i]])!=1){
    results_parallel[[i]]=data.frame(traitID=jobs$traitID[i],chrID=jobs$chrID[i],envID=jobs$envID[i],
                                     status="failed",elapsed_min=NA_real_,
                                     message="Worker returned no valid status; check the log and RAM",
                                     stringsAsFactors=FALSE)
  }
}
results_parallel=do.call(rbind,results_parallel)
write.table(results_parallel,file.path(outdir,"mapping_job_status.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(table(results_parallel$status))
if(any(results_parallel$status=="failed")) stop("Some GWAS failed; see mapping_job_status.tsv and logs")
