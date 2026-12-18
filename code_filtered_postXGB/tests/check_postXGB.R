source("code_filtered/track_selection_postXGB.R")
run = function(a,old=0L,t=rep(301,length(a))){
  ref=data.frame(file_id="movie",token="m",n_keep=length(a),n_alive=52,
                 old_n_large=old,old_mean=1,old_var=1,review_60=FALSE)
  ts=data.frame(worm=seq_along(a),area.F=a,trackStartTime=t,persistence=10)
  select_tracks(ts,ref)
}
## Previously 85% trimmed. The prior count has no role in the new selection.
x=c(rep(.08,17),.04,.05,.14)
a=run(x,17)
stopifnot(identical(a$kept,run(x,0)$kept),identical(a$removed,20L),
          a$qc$postXGB_median==.08,a$qc$cutoff==.12,a$qc$n_used==19,
          a$qc$var_after==var(x[1:19]),a$qc$mean_after==mean(x[1:19]))
## Include ties at threshold. Omit undefined, zero and negative area.
b=run(c(1,2,2,3,3,NA,Inf,0,-1))
stopifnot(b$qc$cutoff==3,identical(b$removed,4:5),b$qc$n_other_excluded==4)
## No recursive trimming. Timing does not influence the reference.
z=run(c(1,1,2,3),t=c(301,301,301,NA))
stopifnot(z$qc$cutoff==2.25,z$qc$n_large==1,z$qc$n_used==3)
stopifnot(run(c(0,NA))$qc$n_used==0,run(c(2,2))$qc$n_large==0)
cat("Post-XGBoost selection checks passed.\n")
