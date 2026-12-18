rm(list=ls())
gc()
load('RData/Preparatory_GLMM_postXGB.RData')
all_data_genotyped_NGM=subset(all_data_genotyped_NGM,pop_label!="N2" & n_alive>=20)
all_data_genotyped_NaCl=subset(all_data_genotyped_NaCl,pop_label!="N2" & n_alive>=20)



library(lme4)

# Variance phenotypes: model on the log scale
variance_traits <- c("var_area.F","CV2_area","weighted_var_area","var_area.F.core","area.F.var")
traits <- c("area.F", variance_traits)

fit_repeatability <- function(dat, trait) {
  
  model_cols <- c(
    trait, "session_id", "population", "logD",
    "temperature", "rel_humidity",
    "phenotyped_line_ID", "date_str")
  
  # Trait-specific complete cases
  d <- dat[complete.cases(dat[, model_cols]),
           model_cols, drop = FALSE]
  
  # Prepare response
  if (trait %in% variance_traits) {
    d <- d[d[[trait]] > 0, , drop = FALSE]
    d$y <- log(d[[trait]])
  } else {
    d$y <- d[[trait]]
  }
  
  # Model variables
  d$phenotyped_line_ID  <- factor(d$phenotyped_line_ID)
  d$date_str   <- factor(d$date_str)
  d$session_id <- factor(d$session_id)
  d$population <- factor(d$population)
  
  for (v in c("logD", "temperature", "rel_humidity")) {
    d[[v]] <- as.numeric(d[[v]])
  }
  
  # Mixed model
  fit <- lmer(
    y ~ session_id + population +
      logD + temperature + rel_humidity +
      (1 | phenotyped_line_ID) + (1 | date_str),
    data = d,
    REML = TRUE
  )
  
  # Variance components
  vc <- as.data.frame(VarCorr(fit))
  
  V_line <- vc$vcov[vc$grp == "phenotyped_line_ID"]
  V_date <- vc$vcov[vc$grp == "date_str"]
  V_res  <- sigma(fit)^2
  
  # Adjusted line repeatability
  R_line <- V_line / (V_line + V_date + V_res)
  
  result <- data.frame(
    trait = trait,
    n_movies = nrow(d),
    n_lines = nlevels(d$phenotyped_line_ID),
    n_repeated_lines = sum(table(d$phenotyped_line_ID) >= 2),
    n_dates = nlevels(d$date_str),
    V_line = V_line,
    V_date = V_date,
    V_residual = V_res,
    repeatability = R_line,
    singular = isSingular(fit)
  )
  
  list(model = fit, result = result)
}

# Run separately in each environment
datasets <- list(NGM = all_data_genotyped_NGM,NaCl = all_data_genotyped_NaCl)

results <- list()
fits <- list()

for (env in names(datasets)) {
  for (trait in traits) {
    
    key <- paste(env, trait, sep = "_")
    
    ans <- tryCatch(
      fit_repeatability(datasets[[env]], trait),
      error = function(e) {
        warning(key, ": ", conditionMessage(e))
        NULL
      }
    )
    
    if (is.null(ans)) next
    
    results[[key]] <- data.frame(
      environment = env,
      ans$result
    )
    fits[[key]] <- ans$model
  }
}

repeatability_table <- do.call(rbind, results)
rownames(repeatability_table) <- NULL

print(repeatability_table)
write.table(repeatability_table,file="output/postXGB_repeatability.txt",sep='\t',row.names=FALSE,quote=FALSE)


library(ggplot2)

pdf("plots/postXGB_Mean_variance_regression.pdf")
ggplot(all_data_genotyped_NGM,
       aes(x = log(area.F), y = log(var_area.F))) +
  geom_point(alpha = 0.25) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(x = "Log mean area",
       y = "Log among-track variance")

ggplot(all_data_genotyped_NaCl,
       aes(x = log(area.F), y = log(var_area.F))) +
  geom_point(alpha = 0.25) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(x = "Log mean area",
       y = "Log among-track variance")
dev.off()


library(lme4)

# ============================================================
# Bootstrap confidence intervals for line repeatability
# ============================================================

nboot <- 1000

# Extract adjusted line repeatability from a fitted model
get_repeatability <- function(model) {
  
  vc <- as.data.frame(VarCorr(model))
  
  V_line <- vc$vcov[vc$grp == "phenotyped_line_ID"]
  V_date <- vc$vcov[vc$grp == "date_str"]
  V_res  <- sigma(model)^2
  
  R_line <- V_line / (V_line + V_date + V_res)
  
  return(c(
    R_line = R_line,
    V_line = V_line,
    V_date = V_date,
    V_residual = V_res
  ))
}

boot_results <- list()
boot_summary <- list()

set.seed(18112026)

for (key in names(fits)) {
  
  cat("\nBootstrap:", key, "\n")
  
  fit <- fits[[key]]
  
  # Parametric bootstrap:
  # simulate new line effects, date effects and residuals
  # under the fitted model, then refit the model.
  bt <- bootMer(
    fit,
    FUN = get_repeatability,
    nsim = nboot,
    type = "parametric",
    use.u = FALSE,
    parallel = "no"
  )
  
  boot_results[[key]] <- bt
  
  # Bootstrap estimates of repeatability
  R_boot <- as.numeric(bt$t[, 1])
  R_boot <- R_boot[is.finite(R_boot)]
  
  # Percentile 95% confidence interval
  CI <- if (length(R_boot) >= 2) {
    quantile(R_boot, c(0.025, 0.975), na.rm = TRUE)
  } else {
    c(NA_real_, NA_real_)
  }
  
  # Extract original point estimate
  R_original <- get_repeatability(fit)["R_line"]
  
  # Recover environment and trait names
  environment <- if (startsWith(key, "NGM_")) {
    "NGM"
  } else {
    "NaCl"
  }
  
  trait <- sub("^(NGM|NaCl)_", "", key)
  
  boot_summary[[key]] <- data.frame(
    environment = environment,
    trait = trait,
    repeatability_boot = unname(R_original),
    CI_lower = unname(CI[1]),
    CI_upper = unname(CI[2]),
    n_successful = length(R_boot),
    n_failed = nboot - length(R_boot),
    n_fit_errors = if (is.null(attr(bt, "bootFail"))) {
      NA_integer_
    } else {
      attr(bt, "bootFail")
    }
  )
  
  print(boot_summary[[key]])
}

# Combine bootstrap results
boot_summary <- do.call(rbind, boot_summary)
rownames(boot_summary) <- NULL

# Merge with original repeatability table
repeatability_final <- merge(
  repeatability_table,
  boot_summary,
  by = c("environment", "trait"),
  all.x = TRUE,
  sort = FALSE
)


write.table(
  repeatability_final,
  "output/postXGB_repeatability_bootstrap.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Save complete bootstrap distributions
saveRDS(
  boot_results,
  "output/postXGB_repeatability_bootstrap.rds"
)

print(repeatability_final)


p <- ggplot(repeatability_final,
            aes(
              x = trait,
              y = repeatability,
              ymin = CI_lower,
              ymax = CI_upper,
              color = environment
            )
) +
  geom_pointrange(
    position = position_dodge(width = 0.5)
  ) +
  coord_flip() +
  labs(
    x = "Phenotype",
    y = "Adjusted line repeatability",
    color = "Environment"
  ) +
  theme_classic(base_size = 12)

# Plot saved below

ggsave(
  "plots/postXGB_Repeatability_bootstrap.pdf",
  p,
  width = 8,
  height = 5
)

### How does CV scales with mean ?
for (env in c("NGM", "NaCl")) {
  
  d <- if (env == "NGM") {
    all_data_genotyped_NGM
  } else {
    all_data_genotyped_NaCl
  }
  
  d <- subset(d, area.F > 0 & var_area.F > 0)
  
  fit <- lm(log(var_area.F) ~ log(area.F), data = d)
  
  cat("\n", env, "\n")
  print(summary(fit))
  print(confint(fit))
}


## Repeatability conditionning on mean size:

library(lme4)

conditional_repeatability <- function(dat) {
  
  vars <- c(
    "area.F", "var_area.F",
    "session_id", "population", "logD",
    "temperature", "rel_humidity",
    "phenotyped_line_ID", "date_str"
  )
  
  d <- dat[complete.cases(dat[, vars]), , drop = FALSE]
  d <- subset(d, area.F > 0 & var_area.F > 0)
  
  d$log_mean <- log(d$area.F)
  d$log_var  <- log(d$var_area.F)
  
  d$session_id <- factor(d$session_id)
  d$population <- factor(d$population)
  d$phenotyped_line_ID  <- factor(d$phenotyped_line_ID)
  d$date_str   <- factor(d$date_str)
  
  for (v in c("logD", "temperature", "rel_humidity")) {
    d[[v]] <- as.numeric(d[[v]])
  }
  
  # Variance conditional on mean size and experimental effects
  fit <- lmer(
    log_var ~ log_mean +
      session_id + population +
      logD + temperature + rel_humidity +
      (1 | phenotyped_line_ID) + (1 | date_str),
    data = d,
    REML = TRUE
  )
  
  vc <- as.data.frame(VarCorr(fit))
  
  V_line <- vc$vcov[vc$grp == "phenotyped_line_ID"]
  V_date <- vc$vcov[vc$grp == "date_str"]
  V_res  <- sigma(fit)^2
  
  result <- data.frame(
    n_movies = nrow(d),
    scaling_slope = unname(fixef(fit)["log_mean"]),
    V_line = V_line,
    V_date = V_date,
    V_residual = V_res,
    R_line_conditional =
      V_line / (V_line + V_date + V_res),
    singular = isSingular(fit)
  )
  
  list(model = fit, result = result)
}

res_NGM <- conditional_repeatability(all_data_genotyped_NGM)
res_NaCl <- conditional_repeatability(all_data_genotyped_NaCl)

rbind(
  NGM = res_NGM$result,
  NaCl = res_NaCl$result
)


