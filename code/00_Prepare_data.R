rm(list=ls());gc()
#library(vcfR)
#library(ggplot2)
#install.packages("~/Downloads/rutilstimflutre-0.170.0.tar.gz")
#library(rutilstimflutre)
#library(ASRgenomics)
#devtools::install_github('deruncie/GridLMM')
#library(GridLMM)
library(data.table)
#library(matrixStats)
#library(performance)
#library(lme4)
library(AGHmatrix)
#library(qqman)
##### Load the phenotypic data - raw track data
load("data/Raw_extracted_data.RData")
# list - each element is a movie / we extract only the area.F information and the name of the File
## remove incomplete data
length_lst = unlist(lapply(lst_all,length))
cat(sum(length_lst==11), "movies with track statistics of", length(lst_all), "\n")

lst_all_complet= lst_all[length_lst==11]
#x=lst_all_complet[[1]]
tracks=list();movies=list();k=0
for(x in lst_all_complet){
  k=k+1
  ts <- x$trackStats
  # remove NA
  ts = ts[!is.na(ts$area.F) & !is.na(ts$persistence) & !is.na(ts$trackStartTime) & ts$persistence > 0, ]
  if (nrow(ts) >= 2){
    # Use all tracks with valid timing, independently of size measurements
    ts_time <- x$trackStats[
      is.finite(x$trackStats$trackStartTime) &
        is.finite(x$trackStats$persistence) &
        x$trackStats$persistence > 0,
    ]
    # First 5 mn are already removed
    t_end <- max(ts$trackStartTime + ts$persistence, na.rm = TRUE)
    T_movie <- t_end - 300
    tracks[[k]] = data.frame(file_id = x$file_base,ts[,c("area.F","area.F.var","length.F",'width.F','persistence',"trackStartTime")])
    w_mean = weighted.mean(ts$area.F,ts$persistence)
    r <- ts$area.F / w_mean
    small <- r < 0.65; big <- r > 1.5; core <- !small & !big
    temp.weighted_mean.core = weighted.mean(ts$area.F[core],ts$persistence[core])
    
    movies[[k]] <- data.frame(file_id = x$file_base, N_tracks_pass = nrow(x$trackStats), n_tracks_used = nrow(ts),
                              T_movie = T_movie, n_alive = n_alive <- sum(ts_time$persistence) / T_movie,                      # mean number of tracks alive at one time, the number of worms seen at once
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
    
    
  }
}

movies <- do.call(rbind, movies); tracks <- do.call(rbind, tracks)
write.table(movies, file.path("output/movie_size_traits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(tracks, file.path("output/tracks_size.rds"), compress = "xz")
cat(nrow(movies), "movies and", nrow(tracks), "tracks written to", "output", "\n")

stan_data=read.table('/kingdoms/gev/workspace3/locomotion_behavior/all_data_for_Stan/Final_estimates_July2024_with_lst_v3.txt',sep='\t',h=TRUE)
vect_h_names=c("exper_data_id","date_str","time_str","temperature","rel_humidity","pop_label","env_label","logD")
header=stan_data[,vect_h_names]

movies$exper_data_id=tstrsplit(tstrsplit(movies$file_id,'Parsed_data-')[[2]],'.RData')[[1]]
temp=tstrsplit(movies$exper_data_id,"-")
movies$exper_data_id=paste(temp[[1]],temp[[2]],sep='-')

table(unique(movies$exper_data_id)%in%header$exper_data_id)
table(header$exper_data_id%in%unique(movies$exper_data_id)) # some are missing

dim(movies)
dim(merge(movies,header))
movies_merged = merge(movies,header)
dim(movies_merged) # 5494 movies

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
dim(movies_merged) # 5335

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

kept_col=names(movies_merged)[7:28]
vect_P_traits=kept_col[c(1:10,13:22)]
# Mean factor in each environment ~38
kept_column <- unique(c(vect_P_traits,kept_col,
                        c("logD" , "rel_humidity" , "temperature" , "session_id",
                          "date_str","pop_label","population","n_tracks_used","n_alive")))

data_NaCl <- (subset(movies_merged,env_label=='NaCl')[,kept_column])
data_NGM <- (subset(movies_merged,env_label=='NGM')[,kept_column])

data_NaCl$env_label='NaCl';data_NGM$env_label='NGM'
all_data <- rbind(data_NGM,data_NaCl)
dim(all_data) # 5281 movies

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
for(i in 1:nrow(to_replace)){
  if(to_replace$pop_label[i]!=to_replace$old_pop_label[i]){
    all_data$pop_label[all_data$pop_label==to_replace$old_pop_label[i]]=to_replace$pop_label[i]
  }
}

## Order the genotype - keep shared lines
genotyped_lines <- colnames(genotype_info)

all_data_genotyped=subset(all_data,pop_label%in%genotyped_lines)
dim(all_data);dim(all_data_genotyped) # 5281 / 4337
phenotyped_lines=unique(all_data_genotyped$pop_label)
genotype_info_kept <- genotype_info[,colnames(genotype_info)%in%phenotyped_lines]
dim(genotype_info_kept) # 966 kept

bimbam <- data.frame(id=snp_positions$ID,major=snp_positions$REF,minor=snp_positions$ALT)
bimbam <- cbind(bimbam,genotype_info_kept)
genotype_matrix=t(bimbam[,4:ncol(bimbam)])
colnames(genotype_matrix)=bimbam$id

## Load the kinship matrix
library("vcfR")
genotype_pruned <- read.vcfR('plink_pruning/pruning01/CeMEE.pruned.0.1.vcf.gz')
genotype_pruned_matrix <- apply(genotype_pruned@gt[,2:1002],1,function(x){
  as.numeric(substring(x,1,1))
})
genotype_pruned_matrix=2*genotype_pruned_matrix
strainID <- tstrsplit(colnames(genotype_pruned@gt)[2:1002],'_')[[1]]
## Reduce 
genotype_pruned_matrix=genotype_pruned_matrix[strainID %in% colnames(genotype_info_kept),]
strainID_sub = strainID[strainID %in% colnames(genotype_info_kept)]
table(strainID_sub==rownames(genotype_matrix)) # Same order
strainID=strainID_sub
rm(strainID_sub)
colnames(genotype_pruned_matrix)=genotype_pruned@fix[,3]
rownames(genotype_pruned_matrix)=strainID

stopifnot(identical(rownames(genotype_pruned_matrix),rownames(genotype_matrix)))
genotype_pruned_matrix <- genotype_pruned_matrix[rownames(genotype_matrix),,drop = FALSE]
GRM_sub <- Gmatrix((genotype_pruned_matrix), method="VanRaden") 
dim(GRM_sub) # 966 / 966 ; OK
stopifnot(identical(rownames(GRM_sub), rownames(genotype_matrix)),identical(colnames(GRM_sub), rownames(genotype_matrix)))
##############################

all_data_genotyped_NGM=subset(all_data_genotyped,env_label=="NGM")
all_data_genotyped_NaCl=subset(all_data_genotyped,env_label=="NaCl")

colnames(GRM_sub)=rownames(genotype_matrix)
rownames(GRM_sub)=rownames(genotype_matrix)

## Quantify SNPs with NAs
is.NA=colSums(is.na(genotype_matrix))
table(is.NA)

save(list=c("all_data_genotyped_NGM","all_data_genotyped_NaCl","genotype_matrix","genotype_pruned_matrix","is.NA","GRM_sub"),file='RData/Preparatory_GLMM_corrected.RData')


# Number of movies and lines in each environment
sapply(
  list(NGM = all_data_genotyped_NGM,
       NaCl = all_data_genotyped_NaCl),
  function(d) c(
    n_movies = nrow(d),
    n_lines = length(unique(d$pop_label)),
    n_dates = length(unique(d$date_str))
  )
)

#NGM NaCl
#n_movies 2385 1952
#n_lines   966  940
#n_dates   303  271

# Verify correspondence between phenotypes and genotypes
stopifnot(
  all(all_data_genotyped_NGM$pop_label %in%
        rownames(genotype_matrix)),
  all(all_data_genotyped_NaCl$pop_label %in%
        rownames(genotype_matrix)),
  identical(rownames(GRM_sub), rownames(genotype_matrix))
)