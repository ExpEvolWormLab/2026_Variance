## Primary tracks have already been filtered by XGBoost.
## Reconstruct the upper tail from the production audit, before timing QC.
select_tracks = function(ts, ref){
  ts = as.data.frame(ts)
  fid = ref$file_id
  if(nrow(ts)!=ref$n_keep || anyNA(ts$worm) || anyDuplicated(ts$worm))
    stop("Track identity or count mismatch for ",fid)
  a = ts$area.F
  ok = is.finite(a) & a>0
  n = ref$n_large_retained
  if(!is.finite(n) || n<0 || n>sum(ok) || n!=as.integer(n))
    stop("Invalid large-track count for ",fid)
  large = rep(FALSE,length(a))
  if(n>0){
    ## A fixed threshold selects a contiguous upper tail, including all ties.
    ix = which(ok)
    ix = ix[order(a[ix],decreasing=TRUE)]
    large[ix[seq_len(n)]] = TRUE
    if(n<length(ix) && a[ix[n]]==a[ix[n+1]])
      stop("Tied values straddle the archived cutoff for ",fid)
  }
  ss = (a-mean(a[ok]))^2
  fraction = if(sum(ss[ok])>0) sum(ss[large])/sum(ss[ok]) else NA_real_
  if(!isTRUE(all.equal(fraction,ref$large_ss_fraction,tolerance=1e-9,
                       check.attributes=FALSE)))
    stop("Large-track sum of squares differs from 3d for ",fid)
  valid_time = is.finite(ts$trackStartTime) & is.finite(ts$persistence) & ts$persistence>0
  keep = !large & ok & valid_time
  qc = data.frame(file_id=fid,exper_data_id=ref$token,n_input=nrow(ts),
                  n_large=sum(large),n_other_excluded=sum(!large & !(ok & valid_time)),
                  n_used=sum(keep),large_ss_fraction=fraction,n_alive=ref$n_alive,
                  mean_before=mean(a[ok & valid_time]),var_before=var(a[ok & valid_time]),
                  mean_after=mean(a[keep]),var_after=var(a[keep]))
  list(kept=ts[keep,,drop=FALSE],removed=ts$worm[large],qc=qc)
}
