rm(list=ls());gc()
library(data.table)
library(AGHmatrix)
library(vcfR)
source("code_filtered_postXGB/track_selection_postXGB.R")

for(folder in c("output","RData","plots")) dir.create(folder,showWarnings=FALSE)
stan_file=Sys.getenv("CEMEE_HEADER",unset="/kingdoms/gev/workspace3/locomotion_behavior/all_data_for_Stan/Final_estimates_July2024_with_lst_v3.txt")
raw_file="data_filtered/Raw_extracted_track_filtered.RData"
ref_file="data_filtered/postXGB_reference.tsv"
stopifnot(all(file.exists(c(raw_file,ref_file,stan_file,"data/removed_isotypes_Cemee_2025.txt",
  "data/correspondance_isotypes.csv","RData/Genotype_info_Cemee.RData",
  "plink_pruning/pruning01/CeMEE.pruned.0.1.vcf.gz"))))

load(raw_file)
reference=fread(ref_file,na.strings="NA",data.table=FALSE)
stopifnot(!anyDuplicated(reference$file_id),nrow(reference)==5713,
          sum(reference$n_keep)==9580326,sum(reference$review_60)==60)
complete_movie_indices=which(vapply(lst_all,function(x)
  is.list(x) && !is.null(x$trackStats) && NROW(x$trackStats)>0,logical(1)))
movie_ids=vapply(lst_all[complete_movie_indices],function(x) basename(x$file_base),character(1))
stopifnot(!anyDuplicated(movie_ids),setequal(movie_ids,reference$file_id))
reference=reference[match(movie_ids,reference$file_id),]
movies=list();audit=list();removed=list()
for(k in seq_along(complete_movie_indices)){
  if(k%%250==0) cat(k,"/",length(complete_movie_indices),"movies\n")
  x=lst_all[[complete_movie_indices[k]]]
  ref=reference[k,]
  z=select_tracks(x$trackStats,ref)
  ts=z$kept
  audit[[k]]=z$qc
  if(length(z$removed)) removed[[k]]=data.frame(file_id=ref$file_id,worm=as.character(z$removed))
  if(nrow(ts)>=2){
    T_movie=max(ts$trackStartTime+ts$persistence)-300
    w_mean = weighted.mean(ts$area.F,ts$persistence)
    r <- ts$area.F / w_mean
    ## Secondary core summaries only. Neither tail rule below enters mapping.
    small <- r < 0.65; big <- r > 1.5; core <- !small & !big
    temp.weighted_mean.core = weighted.mean(ts$area.F[core],ts$persistence[core])
    
    movies[[k]] <- data.frame(file_id = ref$file_id, N_tracks_pass = nrow(ts), n_tracks_used = nrow(ts),
                              T_movie = T_movie, n_alive = ref$n_alive,                      # mean number of tracks alive at one time, the number of worms seen at once
                              area.F = mean(ts$area.F, na.rm = TRUE),n_tracks_core = sum(core),
                              area.F.var = mean(ts$area.F.var, na.rm = TRUE),   # mean track and within track variance
                              var_area.F=var(ts$area.F),
                              weighted_mean = w_mean,                                       # duration-weighted mean track sizes
                              mean_core = mean(ts$area.F[core]),
                              var_area.F.core=var(ts$area.F[core]),
                              weighted_mean_core = weighted.mean(ts$area.F[core],ts$persistence[core]),    # duration-weighted mean track sizes / without the tails
                              weighted_var_area_core = weighted.mean((ts$area.F[core] -temp.weighted_mean.core)^2, ts$persistence[core]), # weighted variance core
                              weighted_var_area = weighted.mean((ts$area.F - w_mean)^2, ts$persistence), # weighted variance all
                              frac_small = sum(ts$persistence[small]) / sum(ts$persistence), frac_big = sum(ts$persistence[big]) / sum(ts$persistence),      # share of tracked time in each tail
                              within_var_core = weighted.mean(ts$area.F.var[core],ts$persistence[core],na.rm=TRUE),
                              length_mean = mean(ts$length.F,na.rm = TRUE),
                              width_mean = mean(ts$width.F,na.rm = TRUE),
                              width_mean_core = mean(ts$width.F[core],na.rm = TRUE),
                              length_mean_core = mean(ts$length.F[core],na.rm = TRUE),
                              weighted.length_mean = weighted.mean(ts$length.F,ts$persistence,na.rm = TRUE),
                              weighted.width_mean = weighted.mean(ts$width.F,ts$persistence,na.rm = TRUE),
                              weighted.width_mean_core = weighted.mean(ts$width.F[core],ts$persistence[core],na.rm = TRUE),
                              weighted.length_mean_core = weighted.mean(ts$length.F[core],ts$persistence[core],na.rm = TRUE),
                              # Coefficient of variation squared: relative among-track variance
                              CV2_area = var(ts$area.F) / mean(ts$area.F)^2
    )
    movies[[k]]$movie_index=complete_movie_indices[k]
    movies[[k]]$exper_data_id=ref$token
    
  }
}

audit=rbindlist(audit)
stopifnot(all(audit$n_input==audit$n_large+audit$n_other_excluded+audit$n_used))
## Only the post-XGBoost values before size trimming should be identical to the earlier run.
stopifnot(isTRUE(all.equal(audit$mean_before,reference$check_mean,tolerance=1e-9)),
          isTRUE(all.equal(audit$var_before,reference$check_var,tolerance=1e-9)))
audit[,change_in_n_large:=n_large-old_n_large]
fwrite(audit[review_60==TRUE],"output/postXGB_60_NGM.tsv",sep="\t",na="NA")
print(audit[review_60==TRUE,.(movies=.N,old_removed=sum(old_n_large),new_removed=sum(n_large))])
print(audit[,lapply(.SD,sum),.SDcols=c("n_input","n_large","n_other_excluded","n_used")])
fwrite(audit,"output/postXGB_large_track_QC.tsv",sep="\t",na="NA")
fwrite(rbindlist(removed),"output/postXGB_removed_large_tracks.tsv",sep="\t")
movies=do.call(rbind,movies)
fwrite(movies,"output/movie_size_traits_postXGB.tsv",sep="\t",na="NA")
rm(lst_all,removed,x,z);gc()

stan_data=read.table(stan_file,sep="\t",h=TRUE)
vect_h_names=c("exper_data_id","date_str","time_str","temperature","rel_humidity","pop_label","env_label","logD")
header=stan_data[,vect_h_names]

stopifnot(!anyDuplicated(header$exper_data_id),
          !anyDuplicated(movies$exper_data_id[movies$exper_data_id %in% header$exper_data_id]))
movies_merged=merge(movies,header,by="exper_data_id")
stopifnot(all(is.finite(movies_merged$n_alive)))
movies_merged$block_id = tstrsplit(movies_merged$exper_data_id,"-")[[1]]
#### Create the session ID
movies_merged$session_id <- substring(movies_merged$date_str,1,4)
movies_merged$session_id[movies_merged$session_id=="2014"] <- "2013"
movies_merged$session_id[substring(movies_merged$block_id,1,1)=="F"] <- "F"
movies_merged$session_id[substring(movies_merged$block_id,1,2)=="SB"] <- "SB"

## Set the env. covariates as numeric
for(i in c("temperature","rel_humidity","logD")){
  movies_merged[,i]=as.numeric(movies_merged[,i])
}

movies_merged=subset(movies_merged,!is.na(movies_merged$pop_label))  # Mostly MA lines and populations
movies_merged=subset(movies_merged,!is.na(movies_merged$area.F))
dim(movies_merged)
sav.df_movies_merged=movies_merged

# Remove additonal populations
movies_merged=subset(movies_merged,!movies_merged$block_id%in%paste0("B",300:350))
movies_merged=subset(movies_merged,!movies_merged$pop_label=="A00")
movies_merged=subset(movies_merged,!movies_merged$pop_label=="CX12311L0")
movies_merged=subset(movies_merged,!movies_merged$pop_label=="LSJ2L0")
dim(movies_merged)

## Create the population ID
movies_merged$population = tstrsplit(movies_merged$pop_label,"L")[[1]]
movies_merged$population[movies_merged$population==""]=paste0("L",tstrsplit(movies_merged$pop_label,"L")[[2]])[movies_merged$population==""]
movies_merged$population[movies_merged$population=="S"]="SL3"

movies_merged$population2=movies_merged$population
movies_merged$population2=substring(movies_merged$population,1,2)
movies_merged$population2[movies_merged$population=="EEV1401"]="A6"

movies_merged$date_str = as.factor(as.character(movies_merged$date_str))

### Remove NA values
movies_merged=subset(movies_merged,!is.na(movies_merged$temperature))
movies_merged=subset(movies_merged,!is.na(movies_merged$rel_humidity))
movies_merged=subset(movies_merged,!is.na(movies_merged$logD))

for(i in c("temperature","rel_humidity","logD")){
  movies_merged[,i]= scale(movies_merged[,i])
}

## Select the traits by name. Keep the original line before replacing isotypes.
all_data=movies_merged
## Store original Line ID in a separate column
all_data$phenotyped_line_ID=all_data$pop_label

## Load the isotype data
removed_isotypes <- read.table("data/removed_isotypes_Cemee_2025.txt")
corr_isotypes <- read.csv("data/correspondance_isotypes.csv")
### Remove the additional name info
removed_isotypes$V1 <- gsub('CeMee', '', removed_isotypes$V1)
removed_isotypes$V1 <- gsub('_sorted', '', removed_isotypes$V1)
removed_isotypes=unique(removed_isotypes)
corr_isotypes$Line <- gsub('CeMee', '', corr_isotypes$Line)
corr_isotypes$Line <- gsub('_sorted', '', corr_isotypes$Line)
corr_isotypes$Representant_line <- gsub('CeMee', '', corr_isotypes$Representant_line)
corr_isotypes$Representant_line <- gsub('_sorted', '', corr_isotypes$Representant_line)
corr_isotypes <- corr_isotypes[,c(1,3)]
corr_isotypes=subset(corr_isotypes,Line!=Representant_line)
table(removed_isotypes$V1%in%corr_isotypes$Representant_line)
replaced_iso <- subset(corr_isotypes,Line%in%removed_isotypes$V1)

## First load the genotypes
## Load Cemee data

load('RData/Genotype_info_Cemee.RData')

snp_positions=as.data.frame(snp_positions)
snp_positions$CHROM=factor(snp_positions$CHROM,levels=c("I","II","III","IV","V","X","MtDNA"))
snp_positions$POS=as.numeric(as.character(snp_positions$POS))

## Order the genotypes
genotype_info <- genotype_info[order(snp_positions$CHROM,snp_positions$POS),]
snp_positions <- snp_positions[order(snp_positions$CHROM,snp_positions$POS),]

### Simply replace the isotype lines
to_replace= data.frame(pop_label=unique(all_data$pop_label))
to_replace$old_pop_label=to_replace$pop_label

non.isotype=NULL;pbm.line=NULL
for(i in 1:nrow(to_replace)){
  temp.iso=subset(replaced_iso,Line==to_replace$old_pop_label[i] | Representant_line==to_replace$old_pop_label[i])
  if(length(unique(temp.iso$Representant_line))==1){
    to_replace$pop_label[i]=unique(temp.iso$Representant_line)
  }else if(nrow(temp.iso)==0){
    non.isotype=c(non.isotype,to_replace$old_pop_label[i])
  }else{
    pbm.line=c(pbm.line,to_replace$old_pop_label[i])
  }
}
if(length(pbm.line)) stop("Ambiguous isotypes: ",paste(pbm.line,collapse=", "))
for(i in 1:nrow(to_replace)){
  if(to_replace$pop_label[i]!=to_replace$old_pop_label[i]){
    all_data$pop_label[all_data$pop_label==to_replace$old_pop_label[i]]=to_replace$pop_label[i]
  }
}

## Order the genotype - keep shared lines
genotyped_lines <- colnames(genotype_info)

all_data_genotyped=subset(all_data,pop_label%in%genotyped_lines)
dim(all_data);dim(all_data_genotyped)
phenotyped_lines=unique(all_data_genotyped$pop_label)
genotype_info_kept <- genotype_info[,colnames(genotype_info)%in%phenotyped_lines]
dim(genotype_info_kept)

bimbam <- data.frame(id=snp_positions$ID,major=snp_positions$REF,minor=snp_positions$ALT)
bimbam <- cbind(bimbam,genotype_info_kept)
genotype_matrix=t(bimbam[,4:ncol(bimbam)])
colnames(genotype_matrix)=bimbam$id

## Load the kinship matrix

genotype_pruned <- read.vcfR('plink_pruning/pruning01/CeMEE.pruned.0.1.vcf.gz')
sample_cols=seq.int(2L,ncol(genotype_pruned@gt))
strainID=tstrsplit(colnames(genotype_pruned@gt)[sample_cols],"_")[[1]]
stopifnot(!anyDuplicated(strainID),all(rownames(genotype_matrix) %in% strainID))
j=sample_cols[match(rownames(genotype_matrix),strainID)]
## Keep the historical first-allele coding for the inbred panel.
genotype_pruned_matrix=2*t(matrix(as.numeric(substring(genotype_pruned@gt[,j,drop=FALSE],1,1)),
                                 nrow=nrow(genotype_pruned@gt)))
rownames(genotype_pruned_matrix)=rownames(genotype_matrix)
colnames(genotype_pruned_matrix)=genotype_pruned@fix[,3]


stopifnot(identical(rownames(genotype_pruned_matrix),rownames(genotype_matrix)))
genotype_pruned_matrix <- genotype_pruned_matrix[rownames(genotype_matrix),,drop = FALSE]
GRM_sub <- Gmatrix((genotype_pruned_matrix), method="VanRaden") 
dim(GRM_sub)
stopifnot(identical(rownames(GRM_sub), rownames(genotype_matrix)),identical(colnames(GRM_sub), rownames(genotype_matrix)))
##############################

all_data_genotyped_NGM=subset(all_data_genotyped,env_label=="NGM")
all_data_genotyped_NaCl=subset(all_data_genotyped,env_label=="NaCl")

colnames(GRM_sub)=rownames(genotype_matrix)
rownames(GRM_sub)=rownames(genotype_matrix)

## Quantify SNPs with NAs
is.NA=colSums(is.na(genotype_matrix))
table(is.NA)

stopifnot(!anyDuplicated(rownames(genotype_matrix)),!anyDuplicated(colnames(genotype_matrix)))
for(env in c("NGM","NaCl")){
  d=subset(all_data_genotyped,env_label==env & pop_label!="N2" & n_alive>=20)
  cat(env,nrow(d),"movies,",length(unique(d$phenotyped_line_ID)),"phenotyped lines,",
      length(unique(d$pop_label)),"genotyped representatives\n")
}
save(all_data_genotyped_NGM,all_data_genotyped_NaCl,genotype_matrix,
     genotype_pruned_matrix,is.NA,GRM_sub,file="RData/Preparatory_GLMM_postXGB.RData")
