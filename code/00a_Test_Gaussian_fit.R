rm(list=ls());gc()
library(data.table)
library(AGHmatrix)
library(mclust)

##### Load the phenotypic data - raw track data
load("data/Raw_extracted_data.RData")

fit_area_diagnostic <- function(x, log_scale = FALSE,
                                Gmax = 3) {
  
  x <- x[is.finite(x) & x > 0]
  
  if (length(x) < 100 || length(unique(x)) < 3) {
    stop("Insufficient data")
  }
  
  y <- if (log_scale) log(x) else x
  
  fit <- Mclust(
    y,
    G = seq_len(Gmax),
    modelNames = c("E", "V"),
    verbose = FALSE
  )
  
  if (is.null(fit)) stop("Mixture fit failed")
  
  K <- fit$G
  
  p <- if (K == 1) 1 else fit$parameters$pro
  mu <- as.numeric(fit$parameters$mean)
  
  v <- rep_len(
    fit$parameters$variance$sigmasq, K
  )
  
  # Moments on the original area scale
  if (log_scale) {
    area_mean <- exp(mu + v / 2)
    area_var  <- expm1(v) * exp(2 * mu + v)
  } else {
    area_mean <- mu
    area_var  <- v
  }
  
  # Order components by mean area
  ord <- order(area_mean)
  
  p <- p[ord]
  mu <- mu[ord]
  v <- v[ord]
  
  area_mean <- area_mean[ord]
  area_var <- area_var[ord]
  
  # Most abundant component
  main <- which.max(p)
  
  # Ashman's D on the fitting scale
  D <- sqrt(2) * abs(outer(mu, mu, "-")) /
    sqrt(outer(v, v, "+"))
  
  components <- data.frame(
    component = seq_len(K),
    proportion = p,
    mean = area_mean,
    variance = area_var,
    sd = sqrt(area_var),
    CV2 = area_var / area_mean^2,
    mean_fit_scale = mu,
    var_fit_scale = v,
    relative_mean = area_mean / area_mean[main],
    D_from_main = D[, main],
    is_main = seq_len(K) == main
  )
  
  # Density on the original area scale
  limits <- if (log_scale) {
    exp(c(mu - 5 * sqrt(v), mu + 5 * sqrt(v)))
  } else {
    c(mu - 5 * sqrt(v), mu + 5 * sqrt(v))
  }
  
  grid <- seq(
    max(.Machine$double.eps, min(c(x, limits))),
    max(c(x, limits)),
    length.out = 4096
  )
  
  # Additional grid points around narrow components
  extra_grid <- unlist(lapply(seq_len(K), function(k) {
    
    g <- seq(
      mu[k] - 4 * sqrt(v[k]),
      mu[k] + 4 * sqrt(v[k]),
      length.out = 500
    )
    
    if (log_scale) exp(g) else g
  }))
  
  grid <- sort(unique(c(grid, extra_grid)))
  grid <- grid[is.finite(grid) & grid > 0]
  
  dens <- vapply(seq_len(K), function(k) {
    
    if (log_scale) {
      p[k] * dlnorm(
        grid, meanlog = mu[k],
        sdlog = sqrt(v[k])
      )
    } else {
      p[k] * dnorm(
        grid, mean = mu[k],
        sd = sqrt(v[k])
      )
    }
    
  }, numeric(length(grid)))
  
  total_density <- rowSums(dens)
  
  # Detect modes of the fitted area density
  peaks <- which(
    diff(sign(diff(total_density))) == -2
  ) + 1L
  
  # Ignore negligible numerical peaks
  peaks <- peaks[
    total_density[peaks] >
      0.001 * max(total_density)
  ]
  
  # Provisional small-component identification
  # For diagnostic purposes only
  small <- which(
    components$relative_mean < 0.70 &
      components$D_from_main > 2
  )
  
  adult <- setdiff(seq_len(K), small)
  
  # Combined distribution excluding candidate small class
  w <- p[adult] / sum(p[adult])
  
  mean_adult <- sum(w * area_mean[adult])
  
  var_adult <- sum(
    w * (area_var[adult] +
           (area_mean[adult] - mean_adult)^2)
  )
  
  components$candidate_small <-
    seq_len(K) %in% small
  
  # Compare BIC with the single-component model
  bic1 <- as.numeric(fit$BIC["1", ])
  bic1 <- bic1[is.finite(bic1)]
  
  delta_BIC <- if (length(bic1)) {
    fit$bic - max(bic1)
  } else {
    NA_real_
  }
  
  # BIC expressed relative to original area density
  BIC_area <- fit$bic
  
  if (log_scale) {
    BIC_area <- BIC_area - 2 * sum(log(x))
  }
  
  plate <- data.frame(
    fit_scale = if (log_scale) "log" else "raw",
    n_tracks = length(x),
    n_components = K,
    n_modes = length(peaks),
    model = fit$modelName,
    BIC = fit$bic,
    BIC_area_scale = BIC_area,
    delta_BIC = delta_BIC,
    
    area_mean = mean(x),
    area_var = var(x),
    area_CV2 = var(x) / mean(x)^2,
    
    area_main = area_mean[main],
    var_area_main = area_var[main],
    CV2_area_main = area_var[main] / area_mean[main]^2,
    prop_main = p[main],
    
    n_small_components = length(small),
    prop_small_candidate = sum(p[small]),
    
    area_adult = mean_adult,
    var_area_adult = var_adult,
    CV2_area_adult = var_adult / mean_adult^2
  )
  
  list(
    plate = plate,
    components = components,
    grid = grid,
    densities = dens,
    total_density = total_density,
    modes = grid[peaks]
  )
}

plot_area_diagnostic <- function(x, res, title = "") {
  
  comp <- res$components
  
  cols <- rep("purple3", nrow(comp))
  cols[comp$is_main] <- "steelblue"
  cols[comp$candidate_small] <- "orange3"
  
  # Limit display to 99.5% of observed areas
  # All observations are retained in the fit
  xmax <- as.numeric(quantile(x, 0.995))
  
  h <- hist(
    x[x <= xmax],
    breaks = seq(0, xmax, length.out = 81),
    plot = FALSE
  )
  
  # Normalize using the full number of tracks
  h$density <- h$counts /
    (length(x) * diff(h$breaks))
  
  visible <- res$grid <= xmax
  
  ymax <- max(
    h$density,
    res$total_density[visible]
  )
  
  plot(
    h,
    freq = FALSE,
    col = "grey90",
    border = "grey70",
    xlim = c(0, xmax),
    ylim = c(0, ymax * 1.20),
    main = title,
    xlab = "Track area",
    ylab = "Density"
  )
  
  for (k in seq_len(nrow(comp))) {
    
    lines(
      res$grid,
      res$densities[, k],
      col = cols[k],
      lwd = 2,
      lty = 2
    )
  }
  
  lines(
    res$grid,
    res$total_density,
    lwd = 2.5
  )
  
  abline(v = res$modes, lty = 3)
  
  legend(
    "topright",
    legend = sprintf(
      "C%d: p=%.2f, mean=%.3f, SD=%.3f",
      comp$component,
      comp$proportion,
      comp$mean,
      comp$sd
    ),
    col = cols,
    lty = 2,
    lwd = 2,
    bty = "n",
    cex = 0.65
  )
  
  mtext(
    sprintf(
      "%d components | %d modes | n = %d",
      res$plate$n_components,
      res$plate$n_modes,
      length(x)
    ),
    side = 3,
    line = 0.25,
    cex = 0.75
  )
}

set.seed(08122026)

n_movies <- 100

outdir <- "Area_mixture_diagnostics"

dir.create(
  outdir,
  showWarnings = FALSE
)

# Identify movies with sufficient valid tracks
eligible <- which(vapply(
  lst_all,
  function(z) {
    x <- z$trackStats$area.F
    x <- x[is.finite(x) & x > 0]
    
    length(x) >= 100 &&
      length(unique(x)) >= 3
  },
  logical(1)
))

cat("Total movies:", length(lst_all), "\n")
cat("Eligible movies:", length(eligible), "\n")
cat("Excluded movies:", length(lst_all) - length(eligible), "\n")

# Random sampling among eligible movies
idx <- sort(eligible[sample.int(
  length(eligible),
  size = min(n_movies, length(eligible))
)])

plate_results <- list()
component_results <- list()
area_results <- list()
failed_results <- list()

pdf(
  file.path(outdir, "mixture_fits.pdf"),
  width = 12,
  height = 10
)

# Two movies per page:
# raw on the left, lognormal on the right
par(
  mfrow = c(2, 2),
  mar = c(4, 4, 4, 1)
)

for (i in idx) {
  
  message("Processing movie ", i)
  
  x <- lst_all[[i]]$trackStats$area.F
  x <- x[is.finite(x) & x > 0]
  
  movie_id <- if (!is.null(names(lst_all))) {
    names(lst_all)[i]
  } else {
    as.character(i)
  }
  
  area_results[[as.character(i)]] <- data.frame(
    movie_index = i,
    movie_id = movie_id,
    track_area = x
  )
  
  for (log_scale in c(FALSE, TRUE)) {
    
    scale_name <- if (log_scale) "log" else "raw"
    
    key <- paste(i, scale_name, sep = "_")
    
    res <- tryCatch(
      fit_area_diagnostic(
        x,
        log_scale = log_scale
      ),
      error = function(e) e
    )
    
    if (inherits(res, "error")) {
      
      failed_results[[key]] <- data.frame(
        movie_index = i,
        movie_id = movie_id,
        fit_scale = scale_name,
        error = conditionMessage(res)
      )
      
      plot.new()
      
      title(main = paste("Movie", i, scale_name))
      
      text(0.5, 0.5, conditionMessage(res))
      
      next
    }
    
    plate_results[[key]] <- data.frame(
      movie_index = i,
      movie_id = movie_id,
      res$plate
    )
    
    component_results[[key]] <- data.frame(
      movie_index = i,
      movie_id = movie_id,
      fit_scale = scale_name,
      res$components
    )
    
    plot_area_diagnostic(
      x,
      res,
      title = paste(
        "Movie", i,
        if (log_scale) "— Lognormal" else "— Gaussian"
      )
    )
  }
}

dev.off()

# Combine and save results
plate_summary <- do.call(rbind, plate_results)
component_summary <- do.call(rbind, component_results)
sampled_areas <- do.call(rbind, area_results)

write.csv(
  plate_summary,
  file.path(outdir, "movie_summary.csv"),
  row.names = FALSE
)

write.csv(
  component_summary,
  file.path(outdir, "component_summary.csv"),
  row.names = FALSE
)

con <- gzfile(
  file.path(outdir, "sampled_areas.csv.gz"),
  open = "wt"
)

write.csv(
  sampled_areas,
  con,
  row.names = FALSE
)

close(con)

if (length(failed_results) > 0) {
  
  write.csv(
    do.call(rbind, failed_results),
    file.path(outdir, "failed_fits.csv"),
    row.names = FALSE
  )
}

capture.output(
  sessionInfo(),
  file = file.path(outdir, "sessionInfo.txt")
)

# Compress all diagnostic files
zip(
  "Area_mixture_diagnostics.zip",
  files = list.files(outdir, full.names = TRUE)
)

