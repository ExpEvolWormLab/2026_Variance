rm(list=ls());gc()
library(data.table)
library(AGHmatrix)
library(mclust)

##### Gaussian mixtures of the area of the tracks
# Fit on unweighted track areas, after the same filter as for area.F.
# Lognormal mixtures are kept for sensitivity analyses (suffix _lognormal).
# The thresholds below are provisional and must be checked on the diagnostic plots.

mixture_min_tracks = 100
mixture_Gmax = 3
mixture_ratio = c(0.40,0.75)
mixture_D = 2
mixture_min_prop = 0.05
mixture_valley_ratio = 0.90
mixture_small_density = 0.50
mixture_adult_density = 0.25
mixture_min_peak = 0.001

get_area_mixture_density <- function(x,comp,log_scale=FALSE){
  mu=comp$mean_fit_scale; v=comp$var_fit_scale; p=comp$proportion
  limits=c(mu-5*sqrt(v),mu+5*sqrt(v))
  if(log_scale) limits=exp(limits)
  grid=seq(max(.Machine$double.eps,min(c(x,limits))),max(c(x,limits)),length.out=4096)
  extra_grid=unlist(lapply(seq_along(mu),function(k){
    g=seq(mu[k]-4*sqrt(v[k]),mu[k]+4*sqrt(v[k]),length.out=500)
    if(log_scale) exp(g) else g
  }))
  grid=sort(unique(c(grid,extra_grid)))
  grid=grid[is.finite(grid) & grid>0]
  dens=vapply(seq_along(mu),function(k){
    if(log_scale){
      p[k]*dlnorm(grid,meanlog=mu[k],sdlog=sqrt(v[k]))
    }else{
      p[k]*dnorm(grid,mean=mu[k],sd=sqrt(v[k]))
    }
  },numeric(length(grid)))
  dens=matrix(dens,nrow=length(grid),ncol=length(mu))
  total_density=rowSums(dens)
  if(any(!is.finite(total_density)) || max(total_density)<=0) stop('Invalid mixture density')
  peaks=which(diff(sign(diff(total_density))) == -2)+1L
  peaks=peaks[total_density[peaks]>mixture_min_peak*max(total_density)]
  list(grid=grid,dens=dens,total_density=total_density,peaks=peaks)
}

# Identify a separate small mode, without assuming that adults are the most abundant.
# If different components qualify as small, do not choose arbitrarily: flag the fit.
classify_area_mixture <- function(x,comp,d){
  mu=comp$mean_fit_scale; v=comp$var_fit_scale; p=comp$proportion
  D=sqrt(2)*abs(outer(mu,mu,'-'))/sqrt(outer(v,v,'+'))
  grid=d$grid; dens=d$dens; total=d$total_density; peaks=d$peaks
  pairs=data.frame(small_peak=numeric(0),adult_peak=numeric(0),valley=numeric(0),
                   mode_ratio=numeric(0),valley_ratio=numeric(0),D=numeric(0),
                   prop_left=numeric(0),prop_right=numeric(0),small_component=integer(0),
                   adult_component=integer(0),small_density_at_small=numeric(0),
                   small_density_at_adult=numeric(0),qualifies=logical(0))
  if(length(peaks)>=2){
    for(a in seq_len(length(peaks)-1)){
      for(b in seq.int(a+1,length(peaks))){
        i=peaks[a]; j=peaks[b]
        k=which.max(dens[i,]); l=which.max(dens[j,])
        valley=i-1L+which.min(total[i:j])
        r=grid[i]/grid[j]
        vr=total[valley]/min(total[i],total[j])
        prop_left=mean(x<=grid[valley]); prop_right=1-prop_left
        ds=dens[i,k]/total[i]; da=dens[j,k]/total[j]
        qualifies=k!=l && comp$mean[k]<comp$mean[l] &&
          r>=mixture_ratio[1] && r<=mixture_ratio[2] && vr<=mixture_valley_ratio &&
          D[k,l]>=mixture_D && min(p[k],p[l],prop_left,prop_right)>=mixture_min_prop &&
          ds>=mixture_small_density && da<=mixture_adult_density
        pairs=rbind(pairs,data.frame(small_peak=grid[i],adult_peak=grid[j],valley=grid[valley],
                                    mode_ratio=r,valley_ratio=vr,D=D[k,l],prop_left=prop_left,
                                    prop_right=prop_right,small_component=k,adult_component=l,
                                    small_density_at_small=ds,small_density_at_adult=da,qualifies=qualifies))
      }
    }
  }
  small=integer(0); main=which.max(p); selected=NA_integer_
  candidates=which(pairs$qualifies)
  status=if(length(peaks)<=1) 'no_small_unimodal' else 'no_small_multimodal'
  if(length(candidates)>0){
    if(length(unique(pairs$small_component[candidates]))>1){
      status='ambiguous_small'; main=NA_integer_
    }else{
      # If the same small component qualifies against several adult peaks,
      # retain the pair with the deepest relative valley, then the largest D.
      selected=candidates[order(pairs$valley_ratio[candidates],-pairs$D[candidates])[1]]
      small=pairs$small_component[selected]; main=pairs$adult_component[selected]
      status='small_detected'
    }
  }
  if(length(peaks)==0){status='no_resolved_mode'; main=NA_integer_}
  pairs$selected=seq_len(nrow(pairs)) %in% selected
  list(small=small,main=main,status=status,pairs=pairs,selected=selected,D=D)
}

mixture_empty <- function(n,status,fit_scale,warnings='',error=''){
  data.frame(fit_scale=fit_scale,n_tracks=n,n_components=NA_integer_,n_modes=NA_integer_,
             model=NA_character_,BIC=NA_real_,BIC_area_scale=NA_real_,delta_BIC=NA_real_,
             status=status,warnings=warnings,error=error,n_qualifying_pairs=NA_integer_,
             area_mean=NA_real_,area_var=NA_real_,area_CV2=NA_real_,
             area_main=NA_real_,var_area_main=NA_real_,CV2_area_main=NA_real_,prop_main=NA_real_,
             prop_small=NA_real_,relative_size_small=NA_real_,mode_ratio_small=NA_real_,
             area_adult=NA_real_,var_area_adult=NA_real_,CV2_area_adult=NA_real_)
}

fit_area_mixture <- function(x,log_scale=FALSE){
  x=x[is.finite(x) & x>0]
  n=length(x); fit_scale=if(log_scale) 'log' else 'raw'
  plate=mixture_empty(n,'insufficient_data',fit_scale)
  if(n>1){plate$area_mean=mean(x); plate$area_var=var(x); plate$area_CV2=var(x)/mean(x)^2}
  if(n<mixture_min_tracks || length(unique(x))<3) return(list(plate=plate,components=NULL,pairs=NULL,modes=NULL))
  y=if(log_scale) log(x) else x
  warn=character(0)
  res=tryCatch(withCallingHandlers({
    fit=Mclust(y,G=seq_len(mixture_Gmax),modelNames=c('E','V'),verbose=FALSE)
    if(is.null(fit)) stop('Mclust returned NULL')
    K=fit$G
    p=if(K==1) 1 else as.numeric(fit$parameters$pro)
    mu=as.numeric(fit$parameters$mean)
    v=rep_len(fit$parameters$variance$sigmasq,K)
    if(length(mu)!=K || length(p)!=K || any(!is.finite(c(p,mu,v))) || any(v<=0) ||
       any(p<=0) || abs(sum(p)-1)>1e-6) stop('Invalid mixture parameters')
    area_mean=if(log_scale) exp(mu+v/2) else mu
    area_var=if(log_scale) expm1(v)*exp(2*mu+v) else v
    if(any(!is.finite(c(area_mean,area_var))) || any(area_mean<=0) || any(area_var<=0)) stop('Invalid area moments')
    ord=order(area_mean)
    p=p[ord]; mu=mu[ord]; v=v[ord]; area_mean=area_mean[ord]; area_var=area_var[ord]
    comp=data.frame(component=seq_len(K),proportion=p,mean=area_mean,variance=area_var,
                    sd=sqrt(area_var),CV2=area_var/area_mean^2,mean_fit_scale=mu,var_fit_scale=v)
    d=get_area_mixture_density(x,comp,log_scale)
    cls=classify_area_mixture(x,comp,d)
    main=cls$main; small=cls$small
    comp$is_main=seq_len(K) %in% main
    comp$candidate_small=seq_len(K) %in% small
    comp$retained_adult=if(cls$status %in% c('ambiguous_small','no_resolved_mode')) rep(NA,K) else !comp$candidate_small
    comp$relative_mean=if(is.na(main)) rep(NA_real_,K) else area_mean/area_mean[main]
    comp$D_from_main=if(is.na(main)) rep(NA_real_,K) else cls$D[,main]
    bic1=as.numeric(fit$BIC['1',]); bic1=bic1[is.finite(bic1)]
    plate$status=cls$status; plate$n_components=K; plate$n_modes=length(d$peaks)
    plate$model=fit$modelName; plate$BIC=fit$bic
    # Jacobian for comparing raw and lognormal densities on the same area scale
    plate$BIC_area_scale=fit$bic-(if(log_scale) 2*sum(log(x)) else 0)
    plate$delta_BIC=if(length(bic1)) fit$bic-max(bic1) else NA_real_
    plate$n_qualifying_pairs=sum(cls$pairs$qualifies)
    if(!is.na(main)){
      plate$area_main=area_mean[main]; plate$var_area_main=area_var[main]
      plate$CV2_area_main=comp$CV2[main]; plate$prop_main=p[main]
    }
    if(cls$status=='small_detected'){
      adult=setdiff(seq_len(K),small)
      w=p[adult]/sum(p[adult])
      plate$area_adult=sum(w*area_mean[adult])
      plate$var_area_adult=sum(w*(area_var[adult]+(area_mean[adult]-plate$area_adult)^2))
      plate$prop_small=sum(p[small])
      plate$relative_size_small=area_mean[small]/area_mean[main]
      plate$mode_ratio_small=cls$pairs$mode_ratio[cls$selected]
    }else if(cls$status %in% c('no_small_unimodal','no_small_multimodal')){
      # No distinct small class: retain the empirical distribution including its tails.
      plate$area_adult=mean(x); plate$var_area_adult=var(x); plate$prop_small=0
    }
    plate$CV2_area_adult=plate$var_area_adult/plate$area_adult^2
    list(plate=plate,components=comp,pairs=cls$pairs,modes=d$grid[d$peaks])
  },warning=function(w){
    warn<<-c(warn,conditionMessage(w)); invokeRestart('muffleWarning')
  }),error=function(e){
    # Reset all mixture phenotypes in case the error occurred after a partial fit.
    failed=mixture_empty(n,'fit_failed',fit_scale,error=conditionMessage(e))
    failed$area_mean=mean(x); failed$area_var=var(x); failed$area_CV2=var(x)/mean(x)^2
    list(plate=failed,components=NULL,pairs=NULL,modes=NULL)
  })
  res$plate$warnings=paste(unique(warn),collapse=' | ')
  res
}

# Return exactly the original subset of tracks (plus finite positive area for the fit).
get_mixture_tracks <- function(z){
  ts=z$trackStats
  ts[!is.na(ts$area.F) & !is.na(ts$persistence) & !is.na(ts$trackStartTime) &
       ts$persistence>0 & is.finite(ts$area.F) & ts$area.F>0, ,drop=FALSE]
}

plot_area_mixture <- function(x,res,title){
  comp=res$components; plate=res$plate
  if(is.null(comp)){
    plot.new(); title(main=title); text(0.5,0.5,paste(plate$status,plate$error,sep='\n'),cex=0.8)
    return(invisible(NULL))
  }
  d=get_area_mixture_density(x,comp,plate$fit_scale=='log')
  cols=rep('purple3',nrow(comp)); cols[comp$is_main]='steelblue'; cols[comp$candidate_small]='orange3'
  # Show the same 99.5% interval in both panels, but fit ALL positive finite tracks.
  xmax=as.numeric(quantile(x,0.995)); h=hist(x[x<=xmax],breaks=seq(0,xmax,length.out=81),plot=FALSE)
  h$density=h$counts/(length(x)*diff(h$breaks))
  ymax=max(c(h$density,d$total_density[d$grid<=xmax]))
  plot(h,freq=FALSE,col='grey90',border='grey70',xlim=c(0,xmax),ylim=c(0,1.25*ymax),
       main=title,xlab='Track area',ylab='Density',cex.main=0.8)
  for(k in seq_len(nrow(comp))) lines(d$grid,d$dens[,k],col=cols[k],lwd=2,lty=2)
  lines(d$grid,d$total_density,lwd=2.5)
  abline(v=res$modes,lty=3)
  if(!is.null(res$pairs) && any(res$pairs$selected)) abline(v=res$pairs$valley[res$pairs$selected],col='grey40',lty=4)
  legend('topright',legend=sprintf('C%d: p=%.2f, mean=%.3f, SD=%.3f',comp$component,comp$proportion,comp$mean,comp$sd),
         col=cols,lty=2,lwd=2,bty='n',cex=0.65)
  mtext(sprintf('%s | %d modes | n=%d | p.small=%.3f',plate$status,plate$n_modes,plate$n_tracks,plate$prop_small),side=3,line=0.15,cex=0.62)
}


##### Load the phenotypic data - raw track data
load("data/Raw_extracted_data.RData")
# list - each element is a movie / we extract only the area.F information and the name of the File
## remove incomplete data
length_lst = unlist(lapply(lst_all,length))
cat(sum(length_lst==11), "movies with track statistics of", length(lst_all), "\n")

lst_all_complet= lst_all[length_lst==11]
complete_movie_indices=which(length_lst==11)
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
    movies[[k]]$movie_index=complete_movie_indices[k]
    
  }
}

movies <- do.call(rbind, movies); tracks <- do.call(rbind, tracks)
write.table(movies[,setdiff(names(movies),"movie_index")], file.path("output/movie_size_traits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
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
stopifnot(all(c("area.F","var_area.F","CV2_area") %in% kept_col),
          !any(c("movie_index","file_id","exper_data_id") %in% kept_col))
vect_P_traits=kept_col[c(1:10,13:22)]
# Mean factor in each environment ~38
kept_column <- unique(c(vect_P_traits,kept_col,
                        c("logD" , "rel_humidity" , "temperature" , "session_id",
                          "date_str","pop_label","population","n_tracks_used","n_alive")))

kept_column <- c(kept_column,"movie_index","file_id","exper_data_id")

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

##### Add the mixture phenotypes without modifying the original ones
# Each movie is fitted once per scale. The full fitted objects are not stored.
set.seed(123)
mixture_results=list(); mixture_summary=list(); mixture_components=list(); mixture_pairs=list()
for(i in movies$movie_index){
  if(i%%100==0) cat('Area mixtures - movie',i,'of',length(lst_all),'\n')
  ts=get_mixture_tracks(lst_all[[i]])
  x=ts$area.F
  for(log_scale in c(FALSE,TRUE)){
    scale_name=if(log_scale) 'log' else 'raw'
    key=paste(i,scale_name,sep='_')
    res=fit_area_mixture(x,log_scale=log_scale)
    mixture_results[[key]]=res
    mixture_summary[[key]]=data.frame(movie_index=i,res$plate)
    if(!is.null(res$components)) mixture_components[[key]]=data.frame(movie_index=i,fit_scale=scale_name,res$components)
    if(!is.null(res$pairs) && nrow(res$pairs)>0) mixture_pairs[[key]]=data.frame(movie_index=i,fit_scale=scale_name,res$pairs)
  }
}
mixture_summary=do.call(rbind,mixture_summary)
stopifnot(any(mixture_summary$status %in% c('small_detected','no_small_unimodal','no_small_multimodal')))
mixture_components=do.call(rbind,mixture_components)
mixture_pairs=do.call(rbind,mixture_pairs)
stopifnot(!anyDuplicated(mixture_summary[,c('movie_index','fit_scale')]))
print(with(mixture_summary,table(fit_scale,status)))

# Keep the raw Gaussian estimates under the names used in 08a/b.
# Retain the lognormal estimates with a suffix for sensitivity analyses.
mixture_traits=c('area_adult','var_area_adult','CV2_area_adult','prop_small','relative_size_small',
                 'area_main','var_area_main','CV2_area_main','prop_main','mode_ratio_small')
mixture_info=c('n_tracks','n_components','n_modes','status','n_qualifying_pairs','BIC_area_scale','delta_BIC')
add_mixture_traits <- function(d){
  stopifnot(all(d$movie_index %in% mixture_summary$movie_index))
  for(scale_name in c('raw','log')){
    temp=subset(mixture_summary,fit_scale==scale_name)
    idx=match(d$movie_index,temp$movie_index)
    stopifnot(!anyNA(idx))
    suf=if(scale_name=='log') '_lognormal' else ''
    for(traitID in mixture_traits) d[,paste0(traitID,suf)]=temp[idx,traitID]
    for(traitID in mixture_info) d[,paste0('mixture_',traitID,suf)]=temp[idx,traitID]
  }
  d
}
# Keep all original columns in their original order (including env_label and phenotyped_line_ID).
all_data_genotyped_NGM=all_data_genotyped_NGM[,c(setdiff(names(all_data_genotyped_NGM),c('movie_index','file_id','exper_data_id')),'movie_index','file_id','exper_data_id')]
all_data_genotyped_NaCl=all_data_genotyped_NaCl[,c(setdiff(names(all_data_genotyped_NaCl),c('movie_index','file_id','exper_data_id')),'movie_index','file_id','exper_data_id')]
all_data_genotyped_NGM=add_mixture_traits(all_data_genotyped_NGM)
all_data_genotyped_NaCl=add_mixture_traits(all_data_genotyped_NaCl)
movies=add_mixture_traits(movies)
write.table(movies,file.path('output/movie_size_traits_mixture.tsv'),sep='\t',quote=FALSE,row.names=FALSE)

# Verify the new phenotypes. Failures are NA, not zero; zero denotes no detected small class.
for(d in list(all_data_genotyped_NGM,all_data_genotyped_NaCl)){
  for(suf in c('','_lognormal')){
    p=d[,paste0('prop_small',suf)]; s=d[,paste0('mixture_status',suf)]
    vv=d[,paste0('var_area_adult',suf)]; mm=d[,paste0('area_adult',suf)]
    cv=d[,paste0('CV2_area_adult',suf)]
    stopifnot(all(p[!is.na(p)]>=0 & p[!is.na(p)]<=1),
              all(p[s %in% c('no_small_unimodal','no_small_multimodal')]==0),
              all(is.na(p[s %in% c('ambiguous_small','no_resolved_mode','insufficient_data','fit_failed')])),
              all(vv[!is.na(vv)]>0),all(mm[!is.na(mm)]>0),
              isTRUE(all.equal(cv,vv/mm^2,check.attributes=FALSE)))
    # Check that all valid track areas are retained when there is no distinct small mode.
    # The original variance is identical whenever all original areas are finite and positive.
    keep=s %in% c('no_small_unimodal','no_small_multimodal') &
      d[,paste0('mixture_n_tracks',suf)]==d$n_tracks_used
    stopifnot(isTRUE(all.equal(vv[keep],d$var_area.F[keep],check.attributes=FALSE)),
              isTRUE(all.equal(mm[keep],d$area.F[keep],check.attributes=FALSE)))
  }
}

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
##### Diagnostics for the final validation of the mixtures
# All fits in the mapping data are exported, with a stratified random sample of plots
# and extra plots for the most important/ambiguous cases.
outdir='output/Area_mixture_final_diagnostics'
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)
map_info=rbind(all_data_genotyped_NGM,all_data_genotyped_NaCl)
map_info=map_info[,c('movie_index','file_id','exper_data_id','env_label','pop_label','phenotyped_line_ID',
                     'population','session_id','date_str','n_alive','n_tracks_used','area.F','var_area.F','CV2_area')]
map_info$mapping_eligible=with(map_info,pop_label!='N2' & !is.na(n_alive) & n_alive>=20)
# The genotype of the lead SNP from Memo 22, if present in this genotype matrix.
lead_snp=intersect(as.character(snp_positions$ID[which(snp_positions$CHROM=='II' & snp_positions$POS==3224190)]),colnames(genotype_matrix))
map_info$lead_SNP_ID=if(length(lead_snp)==1) lead_snp else NA_character_
map_info$lead_SNP_dosage=NA_real_
if(length(lead_snp)==1) map_info$lead_SNP_dosage=as.numeric(genotype_matrix[match(map_info$pop_label,rownames(genotype_matrix)),lead_snp])
# Preserve metadata for every mapping row, including possible replicate entries.
map_info$mapping_row=seq_len(nrow(map_info))
write.csv(map_info,file.path(outdir,'mapping_movies.csv'),row.names=FALSE)
map_summary=merge(map_info,mixture_summary,by='movie_index',all.x=TRUE,sort=FALSE)
write.csv(map_summary,file.path(outdir,'movie_summary.csv'),row.names=FALSE)
write.csv(mixture_summary,file.path(outdir,'all_movie_fits.csv'),row.names=FALSE)
write.csv(mixture_components,file.path(outdir,'component_summary.csv'),row.names=FALSE)
write.csv(mixture_pairs,file.path(outdir,'mode_pairs.csv'),row.names=FALSE)
# Metadata also for movies outside the mapping panel, useful for finding the controls.
control_info=sav.df_movies_merged[,c('movie_index','file_id','exper_data_id','env_label','pop_label','block_id','date_str','n_alive')]
write.csv(control_info,file.path(outdir,'all_movie_metadata.csv'),row.names=FALSE)

set.seed(321)
random_ids <- function(x,n){
  x=unique(x)
  if(length(x)==0) return(integer(0))
  x[sample.int(length(x),min(n,length(x)))]
}
manifest=list()
for(envID in c('NGM','NaCl')){
  temp=subset(map_summary,env_label==envID & mapping_eligible & fit_scale=='raw')
  idx=random_ids(temp$movie_index,50)
  chosen=data.frame(movie_index=idx,env_label=rep(envID,length(idx)),sample_type=rep('random',length(idx)))
  # Include a few cases that are especially useful for validating the classification.
  logtemp=subset(mixture_summary,fit_scale=='log')
  logp=logtemp$prop_small[match(temp$movie_index,logtemp$movie_index)]
  candidates=list(large_small_class=temp$movie_index[which(temp$prop_small>=0.5)],
                  multimodal_no_small=temp$movie_index[which(temp$status=='no_small_multimodal')],
                  disagreement=temp$movie_index[which(abs(temp$prop_small-logp)>=0.10)],
                  ambiguous_or_failed=temp$movie_index[which(temp$status %in% c('ambiguous_small','no_resolved_mode','fit_failed','insufficient_data'))])
  for(reason in names(candidates)){
    idx=random_ids(setdiff(candidates[[reason]],chosen$movie_index),5)
    if(length(idx)>0) chosen=rbind(chosen,data.frame(movie_index=idx,env_label=envID,sample_type=reason))
  }
  manifest[[envID]]=chosen
}
manifest=do.call(rbind,manifest)
# Additional control movies from the B301-B305 blocks discussed in Memo 22.
# Do not assume their sex composition; the line labels are retained for inspection.
for(envID in c('NGM','NaCl')){
  idx=random_ids(setdiff(control_info$movie_index[which(control_info$env_label==envID &
                    control_info$block_id %in% paste0('B',301:305))],manifest$movie_index),10)
  if(length(idx)>0) manifest=rbind(manifest,data.frame(movie_index=idx,env_label=envID,sample_type='B301_B305_control'))
}
manifest=merge(manifest,unique(control_info[,c('movie_index','file_id','exper_data_id','env_label','pop_label')]),
               by=c('movie_index','env_label'),all.x=TRUE,sort=FALSE)
# A movie can have duplicate header entries; plot each unique movie/environment once.
manifest=manifest[!duplicated(manifest[,c('movie_index','env_label')]),]
manifest=manifest[order(manifest$env_label,manifest$sample_type!='random',manifest$movie_index),]
stopifnot(nrow(manifest)>0)
write.csv(manifest,file.path(outdir,'sample_manifest.csv'),row.names=FALSE)

# Export the original track summaries for these movies, not the full trajectories.
# Persistence and shape can help to assess the identity of the small class.
area_results=list()
pdf(file.path(outdir,'mixture_fits.pdf'),width=12,height=10)
par(mfrow=c(2,2),mar=c(4,4,4,1))
tryCatch({
  for(j in seq_len(nrow(manifest))){
    i=manifest$movie_index[j]
    ts=get_mixture_tracks(lst_all[[i]])
    x=ts$area.F
    if(nrow(ts)>0 && is.null(area_results[[as.character(i)]])){
      area_results[[as.character(i)]]=data.frame(movie_index=i,track_area=x,
        ts[,c('length.F','width.F','persistence','trackStartTime'),drop=FALSE])
    }
    for(scale_name in c('raw','log')){
      key=paste(i,scale_name,sep='_')
      res=mixture_results[[key]]
      plot_area_mixture(x,res,paste('Movie',i,'|',manifest$env_label[j],'|',manifest$pop_label[j],
                                   '|',scale_name,'|',manifest$sample_type[j]))
    }
  }
},finally=dev.off())
con=gzfile(file.path(outdir,'sampled_areas.csv.gz'),open='wt')
write.csv(do.call(rbind,area_results),con,row.names=FALSE)
close(con)
# Document the exact parameters used, including the random seeds.
capture.output(list(fit_seed=123,sample_seed=321,min_tracks=mixture_min_tracks,Gmax=mixture_Gmax,
                    mode_ratio=mixture_ratio,D=mixture_D,min_prop=mixture_min_prop,
                    valley_ratio=mixture_valley_ratio,small_density=mixture_small_density,
                    adult_density=mixture_adult_density,min_peak=mixture_min_peak),
               file=file.path(outdir,'mixture_parameters.txt'))
capture.output(sessionInfo(),file=file.path(outdir,'sessionInfo.txt'))
zipfile='output/Area_mixture_final_diagnostics.zip'
if(file.exists(zipfile)) unlink(zipfile)
zip_status=zip(zipfile,files=list.files(outdir,full.names=TRUE))
if(zip_status!=0 || !file.exists(zipfile)) stop('Could not create the diagnostic ZIP archive')
cat('Mixture diagnostics:',zipfile,'\n')
