## Input is the phenotype subset already retained by XGBoost.
## Estimate the cutoff once, separately in each movie, before timing QC.
select_tracks = function(ts, ref){
  ts = as.data.frame(ts)
  fid = ref$file_id
  if(nrow(ts)!=ref$n_keep || anyNA(ts$worm) || anyDuplicated(ts$worm))
    stop("Track identity or count mismatch for ",fid)
  a = ts$area.F
  ok = is.finite(a) & a>0
  med = if(any(ok)) median(a[ok]) else NA_real_
  cutoff = 1.5 * med
  large = ok & a >= cutoff
  valid_time = is.finite(ts$trackStartTime) & is.finite(ts$persistence) & ts$persistence>0
  before = ok & valid_time
  keep = before & !large
  stopifnot(2*sum(large)<=sum(ok),!anyNA(keep))
  ss = (a[ok]-mean(a[ok]))^2
  fraction = if(length(ss)>1 && sum(ss)>0) sum(ss[large[ok]])/sum(ss) else NA_real_
  qc = data.frame(file_id=fid,exper_data_id=ref$token,n_input=nrow(ts),
                  n_valid_area=sum(ok),postXGB_median=med,cutoff=cutoff,
                  n_large=sum(large),n_other_excluded=sum(!large & !before),
                  n_used=sum(keep),large_ss_fraction=fraction,n_alive=ref$n_alive,
                  mean_before=mean(a[before]),var_before=var(a[before]),
                  mean_after=mean(a[keep]),var_after=var(a[keep]),
                  old_n_large=ref$old_n_large,old_mean=ref$old_mean,old_var=ref$old_var,
                  review_60=ref$review_60)
  list(kept=ts[keep,,drop=FALSE],removed=ts$worm[large],qc=qc)
}
