# From the per-track statistics already extracted (lst_all in Raw_extracted_data.RData, output of
# 3.Extract_phenotyped_from_Parsed_from_combined_Index.R) to
#   (1) a compact per-track table of size (one row per track), to keep,
#   (2) the per-movie table for mapping (location, dispersion, tails, number of worms alive at one time).
# Run on the lab server:  Rscript tracks_from_raw.R /path/Raw_extracted_data.RData /path/outdir
# Nothing is filtered out of (1). All choices of (2) can be redone from (1).
args <- commandArgs(trailingOnly = TRUE); dir.create(args[2], showWarnings = FALSE)
load(args[1])                                             # lst_all
wq <- function(x, w, q) { o <- order(x); x <- x[o]; w <- w[o]; approx(cumsum(w) - 0.5 * w, x, q * sum(w), rule = 2)$y }   # weighted quantile
wmadsd <- function(x, w) { m <- wq(x, w, 0.5); 1.4826 * wq(abs(x - m), w, 0.5) }                                           # robust SD, weighted
has <- sapply(lst_all, function(x) !is.null(x$trackStats) && nrow(x$trackStats) > 1)
cat(sum(has), "movies with track statistics of", length(lst_all), "\n")
tracks <- vector("list", sum(has)); movies <- vector("list", sum(has)); k <- 0
for (x in lst_all[has]) {
  k <- k + 1; ts <- x$trackStats
  ts <- ts[!is.na(ts$area.F) & !is.na(ts$persistence) & ts$persistence > 0, ]
  if (nrow(ts) < 2) next
  # time of each track after the first 5 minutes: persistence, cut at the end of the movie
  tend <- max(ts$trackStartTime + ts$persistence * (ts$trackStartTime > 301), na.rm = TRUE)
  dur <- pmin(ts$persistence, pmax(tend - ts$trackStartTime, 1)); Tmov <- tend - min(ts$trackStartTime)
  tracks[[k]] <- data.frame(movie = k, area.F = signif(ts$area.F, 6), area.F.var = signif(ts$area.F.var, 4), length.F = signif(ts$length.F, 5),
                            width.F = signif(ts$width.F, 5), dur = round(dur, 1), start = round(ts$trackStartTime, 1))
  a <- ts$area.F; la <- log(a); w <- dur
  med <- wq(a, w, 0.5); r <- a / med
  small <- r < 0.65; big <- r > 1.5; core <- !small & !big
  lmean <- sum(w[core] * la[core]) / sum(w[core])
  movies[[k]] <- data.frame(movie = k, file_id = x$file_base, N_tracks_pass = nrow(x$trackStats), n_tracks_used = length(a),
    T_movie = Tmov, n_alive = sum(w) / Tmov,                      # mean number of tracks alive at one time, the number of worms seen at once
    area.F = mean(x$trackStats$area.F, na.rm = TRUE), area.F.var = mean(x$trackStats$area.F.var, na.rm = TRUE),   # as in the present table
    size_median = med,                                            # location: duration-weighted median of track sizes
    lnsd_mad = log(wmadsd(la, w)),                                # dispersion: ln robust SD of ln size, all tracks, duration-weighted
    lnsd_mad_core = log(wmadsd(la[core], w[core])),               # same without the small and the large class
    lnsd_core = 0.5 * log(sum(w[core] * (la[core] - lmean)^2) / sum(w[core])),   # ln ordinary SD of ln size, core tracks
    lnvar_mad_raw = 2 * log(wmadsd(a, w)),                        # ln robust variance of size on the mm2 scale (for the scaling analysis)
    frac_small = sum(w[small]) / sum(w), frac_big = sum(w[big]) / sum(w),      # share of tracked time in each tail
    within_var_core = sum(w[core] * ts$area.F.var[core], na.rm = TRUE) / sum(w[core & !is.na(ts$area.F.var)]),
    length_median = wq(ts$length.F[!is.na(ts$length.F)], w[!is.na(ts$length.F)], 0.5), width_median = wq(ts$width.F[!is.na(ts$width.F)], w[!is.na(ts$width.F)], 0.5))
}
movies <- do.call(rbind, movies); tracks <- do.call(rbind, tracks)
write.table(movies, file.path(args[2], "movie_size_traits.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(tracks, file.path(args[2], "tracks_size.rds"), compress = "xz")
cat(nrow(movies), "movies and", nrow(tracks), "tracks written to", args[2], "\n")
