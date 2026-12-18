rm(list = ls())
gc()

library(lme4)
library(ggplot2)

load("RData/Preparatory_GLMM_noLarge.RData")
all_data_genotyped_NGM=subset(all_data_genotyped_NGM,pop_label!="N2" & n_alive>=20)
all_data_genotyped_NaCl=subset(all_data_genotyped_NaCl,pop_label!="N2" & n_alive>=20)


dir.create("output", showWarnings = FALSE)
dir.create("plots", showWarnings = FALSE)

# ============================================================
# 1. Mean phenotypes to compare
# ============================================================

mean_traits <- c(
  "area.F",
  "weighted_mean",
  "mean_core",
  "weighted_mean_core"
)

#Include length and width:
 mean_traits <- c(
   mean_traits,
   "length_mean", "weighted.length_mean",
   "length_mean_core", "weighted.length_mean_core",
   "width_mean", "weighted.width_mean",
   "width_mean_core", "weighted.width_mean_core"
 )

datasets <- list(
  NGM = all_data_genotyped_NGM,
  NaCl = all_data_genotyped_NaCl
)

# ============================================================
# 2. Extract adjusted line repeatability
# ============================================================

get_repeatability <- function(fit) {
  
  vc <- as.data.frame(VarCorr(fit))
  
  V_line <- vc$vcov[vc$grp == "phenotyped_line_ID"]
  V_date <- vc$vcov[vc$grp == "date_str"]
  V_res  <- sigma(fit)^2
  
  R_line <- V_line / (V_line + V_date + V_res)
  
  c(
    R_line = R_line,
    V_line = V_line,
    V_date = V_date,
    V_residual = V_res
  )
}

# ============================================================
# 3. Fit models and bootstrap
# ============================================================

set.seed(12345)
nboot <- 1000

results <- list()
fits <- list()
boot_results <- list()

for (env in names(datasets)) {
  
  for (trait in mean_traits) {
    
    key <- paste(env, trait, sep = "_")
    cat("\nProcessing:", key, "\n")
    
    d <- datasets[[env]]
    
    vars <- c(
      trait, "session_id", "population",
      "logD", "temperature", "rel_humidity",
      "phenotyped_line_ID", "date_str"
    )
    
    # Trait-specific complete cases
    d <- d[complete.cases(d[, vars]), vars,
           drop = FALSE]
    
    d$y <- d[[trait]]
    
    d$session_id <- factor(d$session_id)
    d$population <- factor(d$population)
    d$phenotyped_line_ID  <- factor(d$phenotyped_line_ID)
    d$date_str   <- factor(d$date_str)
    
    # Same fixed and random effects as variance analysis
    fit <- lmer(
      y ~ session_id + population +
        logD + temperature + rel_humidity +
        (1 | phenotyped_line_ID) + (1 | date_str),
      data = d,
      REML = TRUE
    )
    
    fits[[key]] <- fit
    
    # Original variance components
    estimates <- get_repeatability(fit)
    
    # Parametric bootstrap
    bt <- bootMer(
      fit,
      FUN = function(x) get_repeatability(x)["R_line"],
      nsim = nboot,
      type = "parametric",
      use.u = FALSE,
      parallel = "no"
    )
    
    boot_results[[key]] <- bt
    
    R_boot <- as.numeric(bt$t[, 1])
    R_boot <- R_boot[is.finite(R_boot)]
    
    CI <- if (length(R_boot) >= 2) {
      quantile(R_boot, c(0.025, 0.975))
    } else {
      c(NA_real_, NA_real_)
    }
    
    results[[key]] <- data.frame(
      environment = env,
      trait = trait,
      n_movies = nrow(d),
      n_lines = nlevels(d$phenotyped_line_ID),
      n_repeated_lines = sum(table(d$phenotyped_line_ID) >= 2),
      n_dates = nlevels(d$date_str),
      
      V_line = unname(estimates["V_line"]),
      V_date = unname(estimates["V_date"]),
      V_residual = unname(estimates["V_residual"]),
      
      repeatability = unname(estimates["R_line"]),
      CI_lower = unname(CI[1]),
      CI_upper = unname(CI[2]),
      
      n_successful = length(R_boot),
      n_failed = nboot - length(R_boot),
      singular = isSingular(fit)
    )
  }
}

# ============================================================
# 4. Combine results
# ============================================================

# Keep the list separate to avoid accidentally applying
# do.call(rbind, ...) twice.
repeatability_mean <- do.call(rbind, results)
rownames(repeatability_mean) <- NULL

print(repeatability_mean)

write.table(
  repeatability_mean,
  "output/noLarge_repeatability_mean_bootstrap.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(
  boot_results,
  "output/noLarge_repeatability_mean_bootstrap.rds"
)

# ============================================================
# 5. Plot repeatability with 95% bootstrap CIs
# ============================================================

repeatability_mean$trait <- factor(
  repeatability_mean$trait,
  levels = rev(mean_traits)
)

p <- ggplot(
  repeatability_mean,
  aes(
    x = trait,
    y = repeatability,
    ymin = CI_lower,
    ymax = CI_upper,
    color = environment
  )
) +
  geom_pointrange(
    position = position_dodge(width = 0.5),
    linewidth = 0.6
  ) +
  coord_flip() +
  labs(
    x = "Mean phenotype",
    y = "Adjusted line repeatability",
    color = "Environment"
  ) +
  theme_classic(base_size = 12)

# Plot saved below

ggsave(
  "plots/noLarge_Repeatability_mean_bootstrap.pdf",
  plot = p,
  width = 8,
  height = 5
)
