## Run from the repository root with Rscript code_filtered/tests/check_tracks.R
source("code_filtered/track_selection.R")
a=c(2,1,1.3,1.5,NA,0.5)
ts=data.frame(area.F=a,worm=letters[1:6],persistence=c(1,1,1,1,1,0),trackStartTime=301)
ss=(a-mean(a,na.rm=TRUE))^2
ref=data.frame(file_id="example",token="t",n_keep=6,n_large_retained=2,
               large_ss_fraction=sum(ss[c(1,4)])/sum(ss,na.rm=TRUE),n_alive=25)
z=select_tracks(ts,ref)
stopifnot(identical(z$removed,c("a","d")),identical(z$kept$worm,c("b","c")),
          z$qc$n_used==2,z$qc$n_other_excluded==2,z$qc$n_alive==25,
          isTRUE(all.equal(z$qc$mean_after,1.15)),isTRUE(all.equal(z$qc$var_after,0.045)))
fails=function(expr) inherits(try(expr,silent=TRUE),"try-error")
stopifnot(fails(select_tracks(ts,transform(ref,large_ss_fraction=0))),
          fails(select_tracks(ts,transform(ref,n_keep=5))),
          fails(select_tracks(transform(ts,area.F=c(2,1,1.5,1.5,NA,0.5)),ref)),
          fails(select_tracks(transform(ts,worm=rep("a",6)),ref)))
z=select_tracks(ts,transform(ref,n_large_retained=0,large_ss_fraction=0))
stopifnot(nrow(z$kept)==4,!length(z$removed))
cat("Track selection checks passed.\n")
