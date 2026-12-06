# MAT022 Final Project - Group 17
# Analysis of the WAND subscale data
#
# Put this file in the same folder as WAND_SUBSCALE_SCORES.tsv, set that folder
# as the working directory and run source("wand_analysis.R").
# Figures are saved to figures/ and tables to tables/.


# 0. Setup

packages <- c("ggplot2",  # histograms
              "corrplot", # correlation heatmap
              "mixtools", # normal mixture models (EM algorithm)
              "glmnet")   # LASSO regression

missing_pkgs <- packages[!packages %in% rownames(installed.packages())]
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages(
  invisible(lapply(packages, library, character.only = TRUE))
)

set.seed(17)  # so the random parts give the same results every run

dir.create("figures", showWarnings = FALSE)
dir.create("tables",  showWarnings = FALSE)

# saves a base R plot as a pdf in figures/
save_plot <- function(name, plot_code, width = 6.2, height = 4.5) {
  pdf(file.path("figures", paste0(name, ".pdf")), width = width, height = height)
  on.exit(dev.off())
  plot_code
}

heading <- function(text) {
  cat("\n##", text, "\n")
}


# 1. Load the data

candidate_paths <- c("WAND_SUBSCALE_SCORES.tsv", "WAND_SUBSCALE_SCORES.tsv.txt",
                     "data/WAND_SUBSCALE_SCORES.tsv",
                     "data/WAND_SUBSCALE_SCORES.tsv.txt")
data_path <- candidate_paths[file.exists(candidate_paths)][1]
if (is.na(data_path)) {
  message("Data file not found in the working directory - please select it.")
  data_path <- file.choose()
}

# missing values are written as "na" in this file
raw <- read.delim(data_path, na.strings = c("na", "NA", ""))
raw$ID <- trimws(raw$ID)  # one ID has a trailing space

# the 12 subscales we use (our name = original name)
subscales <- c(
  General_Distress_ADDI     = "ADDI_General_Distress_Total",
  Anxiety_GAD7              = "GAD_Total",
  Anxiety_HADS              = "HADs_Anxiety_Total",
  Depression_HADS           = "HADs_Depression_Total",
  Negative_Emotionality_BFI = "BFI_Negative_Emotionality_Mean",
  Extraversion_BFI          = "BFI_Extraversion_Mean",
  Reappraisal_ERQ           = "ERQ_Reappraisal_Mean",
  Suppression_ERQ           = "ERQ_Suppression_Mean",
  Sensory_Sensitivity_ASP   = "ASP_Sensory_Sensitivity_Total",
  Visual_Discomfort_LowFrq  = "VisualDiscomfort_low_Mean",
  Visual_Discomfort_HighFrq = "VisualDiscomfort_high_Mean",
  Mind_Wandering            = "MWQ_Data_Mean"
)
stopifnot(all(subscales %in% names(raw)))

wand <- raw[, subscales]
names(wand) <- names(subscales)

# labels for the charts
plot_labels <- c(
  General_Distress_ADDI     = "General Distress (ADDI)",
  Anxiety_GAD7              = "Anxiety (GAD-7)",
  Anxiety_HADS              = "Anxiety (HADS)",
  Depression_HADS           = "Depression (HADS)",
  Negative_Emotionality_BFI = "Negative Emotionality (BFI)",
  Extraversion_BFI          = "Extraversion (BFI)",
  Reappraisal_ERQ           = "Reappraisal (ERQ)",
  Suppression_ERQ           = "Suppression (ERQ)",
  Sensory_Sensitivity_ASP   = "Sensory Sensitivity (ASP)",
  Visual_Discomfort_LowFrq  = "Visual Discomfort (Low Freq)",
  Visual_Discomfort_HighFrq = "Visual Discomfort (High Freq)",
  Mind_Wandering            = "Mind Wandering (MWQ)"
)

addi <- wand$General_Distress_ADDI  # outcome variable


# 2. Exploratory data analysis

# 2a. number of values and missing values
heading("2a. Data checks")
cat("Participants:", nrow(raw), "\n")
cat("Duplicate IDs:", sum(duplicated(raw$ID)), "\n")

data_check <- data.frame(
  subscale  = names(wand),
  n_values  = colSums(!is.na(wand)),
  n_missing = colSums(is.na(wand)),
  min       = sapply(wand, min, na.rm = TRUE),
  max       = sapply(wand, max, na.rm = TRUE),
  mean      = sapply(wand, mean, na.rm = TRUE),
  sd        = sapply(wand, sd, na.rm = TRUE),
  row.names = NULL
)
print(data_check)
write.csv(data_check, "tables/data_check.csv", row.names = FALSE)

# check the whole file too - only GPAQ_Data.flag has blanks, and those just
# mean the person wasn't flagged, so it's not really missing data
missing_all <- colSums(is.na(raw))
cat("\nColumns in the full file with missing values:\n")
print(missing_all[missing_all > 0])

if (any(is.na(wand))) stop("Missing values found in the 12 subscales.")

# 2b. histograms
hist_data <- stack(wand)
hist_data$subscale <- factor(plot_labels[as.character(hist_data$ind)],
                             levels = plot_labels[names(wand)])

p_hist <- ggplot(hist_data, aes(x = values)) +
  geom_histogram(bins = 20, fill = "steelblue", colour = "white") +
  facet_wrap(~ subscale, scales = "free", ncol = 3) +
  labs(x = NULL, y = "Count") +
  theme_minimal(base_size = 9)
ggsave("figures/eda_histograms.pdf", p_hist, width = 6.2, height = 7)

# 2c. correlation heatmap
cor_matrix <- cor(wand)
write.csv(round(cor_matrix, 3), "tables/correlation_matrix.csv")

cor_for_plot <- cor_matrix
dimnames(cor_for_plot) <- list(plot_labels[names(wand)], plot_labels[names(wand)])
save_plot("eda_correlation_heatmap", width = 6.5, height = 6.5,
  corrplot(cor_for_plot, method = "color", type = "lower", order = "original",
           tl.col = "black", tl.srt = 45, tl.cex = 0.75,
           cl.pos = "b", cl.cex = 0.75, mar = c(0, 0, 1, 0))
)

# 2d. IQR outliers (more than 1.5 x IQR outside the quartiles)
# uses fivenum so the numbers match the boxplot
heading("2d. IQR outliers")
fences <- t(sapply(wand, function(x) {
  q <- fivenum(x)
  iqr <- q[4] - q[2]
  c(lower = q[2] - 1.5 * iqr, upper = q[4] + 1.5 * iqr)
}))
iqr_flags <- sapply(names(wand), function(v) {
  wand[[v]] < fences[v, "lower"] | wand[[v]] > fences[v, "upper"]
})

iqr_table <- data.frame(
  subscale    = names(wand),
  lower_fence = fences[, "lower"],
  upper_fence = fences[, "upper"],
  n_outliers  = colSums(iqr_flags),
  row.names   = NULL
)
print(iqr_table)
write.csv(iqr_table, "tables/outliers_iqr.csv", row.names = FALSE)

save_plot("eda_outliers_iqr", width = 6.2, height = 4.8, {
  par(mar = c(10, 4, 2, 1))
  boxplot(scale(wand), names = plot_labels[names(wand)], las = 2,
          cex.axis = 0.7, col = "lightblue", pch = 19, cex = 0.5,
          ylab = "Standardised score (z)",
          main = "IQR outliers (points beyond 1.5 x IQR)", cex.main = 0.9)
})

# 2e. Mahalanobis distance outliers
# converted to Hotelling's T-squared and compared to F(k, n - k)
heading("2e. Mahalanobis distance outliers")
n <- nrow(wand)
k <- ncol(wand)
mahal_d2   <- mahalanobis(as.matrix(wand), colMeans(wand), cov(wand))
hotelling  <- (n - k) * mahal_d2 / (k * (n - 1))
f_critical <- qf(0.95, k, n - k)
mahal_flag <- hotelling > f_critical

mahal_outliers <- data.frame(row = which(mahal_flag), ID = raw$ID[mahal_flag],
                             mahalanobis_d2 = mahal_d2[mahal_flag],
                             hotelling_t2 = hotelling[mahal_flag])
cat("F critical value (5% level):", round(f_critical, 3), "\n")
cat("Multivariate outliers:", sum(mahal_flag), "\n")
print(mahal_outliers, row.names = FALSE)
write.csv(mahal_outliers, "tables/outliers_mahalanobis.csv", row.names = FALSE)

save_plot("eda_outliers_mahalanobis", {
  plot(hotelling, pch = 19, cex = 0.7,
       col = ifelse(mahal_flag, "red", "grey40"),
       xlab = "Participant", ylab = "Hotelling's T-squared (F scale)",
       main = "Multivariate outliers by Mahalanobis distance", cex.main = 0.9)
  abline(h = f_critical, lty = 2, col = "red")
  legend("topright", bty = "n", cex = 0.8, lty = c(2, NA), pch = c(NA, 19),
         col = "red", legend = c("5% critical value", "Outlier"))
})


# 3. Distribution fitting
# fit each subscale to the distributions from the course, check with a
# chi-squared test and compare with AIC/BIC, then try normal mixtures and KDE

is_whole <- function(x) all(abs(x - round(x)) < 1e-8)

# chi-squared goodness of fit test
# bins are merged so expected counts are at least 5, and df is reduced by the
# number of estimated parameters
chisq_gof <- function(x, cdf, n_params, breaks) {
  observed <- as.vector(table(cut(x, breaks)))
  expected <- length(x) * diff(cdf(breaks))
  obs_merged <- c()
  exp_merged <- c()
  o <- 0
  e <- 0
  for (i in seq_along(expected)) {
    o <- o + observed[i]
    e <- e + expected[i]
    if (e >= 5) {
      obs_merged <- c(obs_merged, o)
      exp_merged <- c(exp_merged, e)
      o <- 0
      e <- 0
    }
  }
  m <- length(exp_merged)
  if (m == 0) return(NA)
  obs_merged[m] <- obs_merged[m] + o  # add leftover to the last bin
  exp_merged[m] <- exp_merged[m] + e
  df <- m - 1 - n_params
  if (df < 1) return(NA)
  stat <- sum((obs_merged - exp_merged)^2 / exp_merged)
  pchisq(stat, df, lower.tail = FALSE)
}

# AIC and BIC using the same bins for every distribution, so discrete and
# continuous fits can be compared
binned_ic <- function(x, cdf, n_params, breaks) {
  observed <- as.vector(table(cut(x, breaks)))
  probs <- diff(cdf(breaks))
  used <- observed > 0
  loglik <- sum(observed[used] * log(probs[used]))
  c(AIC = 2 * n_params - 2 * loglik,
    BIC = log(length(x)) * n_params - 2 * loglik)
}

basic_names <- c("Uniform", "Geometric", "Binomial", "Exponential",
                 "Poisson", "Normal")

fit_subscale <- function(x) {
  whole <- is_whole(x)
  lo <- min(x)
  hi <- max(x)

  # one bin per possible score (totals go up in 1s, averaged scores in
  # steps like 1/6 or 0.2)
  step <- if (whole) 1 else min(diff(sort(unique(round(x, 6)))))
  breaks <- c(-Inf, seq(lo + step / 2, hi - step / 2, by = step), Inf)
  origin <- lo - step / 2
  unif_range <- c(lo - step / 2, hi + step / 2)

  # count distributions start from the minimum score, and are only used for
  # whole number scores
  y <- x - lo
  size <- hi - lo
  rate <- 1 / mean(x - origin)

  basic <- list(
    Uniform = list(k = 2, discrete = FALSE,
      cdf = function(q) punif(q, unif_range[1], unif_range[2]),
      pdf = function(v) dunif(v, unif_range[1], unif_range[2])),
    Geometric = if (whole) list(k = 1, discrete = TRUE,
      cdf = function(q) pgeom(q - lo, prob = 1 / (1 + mean(y))),
      pdf = function(v) dgeom(v - lo, prob = 1 / (1 + mean(y)))),
    Binomial = if (whole) list(k = 1, discrete = TRUE,
      cdf = function(q) pbinom(q - lo, size, mean(y) / size),
      pdf = function(v) dbinom(v - lo, size, mean(y) / size)),
    Exponential = list(k = 1, discrete = FALSE,
      cdf = function(q) pexp(q - origin, rate),
      pdf = function(v) dexp(v - origin, rate)),
    Poisson = if (whole) list(k = 1, discrete = TRUE,
      cdf = function(q) ppois(q - lo, mean(y)),
      pdf = function(v) dpois(v - lo, mean(y))),
    Normal = list(k = 2, discrete = FALSE,
      cdf = function(q) pnorm(q, mean(x), sd(x)),
      pdf = function(v) dnorm(v, mean(x), sd(x)))
  )
  basic <- Filter(Negate(is.null), basic)
  p_basic <- setNames(rep(NA_real_, length(basic_names)), basic_names)
  for (d in names(basic)) {
    p_basic[d] <- chisq_gof(x, basic[[d]]$cdf, basic[[d]]$k, breaks)
  }

  # normal mixtures with 2 and 3 components, keep whichever fits better
  best_mix <- NULL
  p_mix <- NA
  for (n_comp in 2:3) {
    mix <- NULL
    junk <- capture.output(
      mix <- tryCatch(normalmixEM(x, k = n_comp, maxit = 5000),
                      error = function(e) NULL)
    )
    if (is.null(mix)) next
    mix_cdf <- function(q) {
      s <- 0
      for (j in seq_along(mix$lambda)) {
        s <- s + mix$lambda[j] * pnorm(q, mix$mu[j], mix$sigma[j])
      }
      s
    }
    p <- chisq_gof(x, mix_cdf, 3 * n_comp - 1, breaks)
    if (!is.na(p) && (is.na(p_mix) || p > p_mix)) {
      p_mix <- p
      best_mix <- mix
    }
  }
  mix_pdf <- NULL
  if (!is.null(best_mix)) {
    mix_pdf <- function(v) {
      s <- 0
      for (j in seq_along(best_mix$lambda)) {
        s <- s + best_mix$lambda[j] * dnorm(v, best_mix$mu[j], best_mix$sigma[j])
      }
      s
    }
  }

  # AIC and BIC for each distribution (lower is better)
  ic <- matrix(NA_real_, nrow = 2, ncol = length(basic_names) + 1,
               dimnames = list(c("AIC", "BIC"), c(basic_names, "Mixture")))
  for (d in names(basic)) {
    ic[, d] <- binned_ic(x, basic[[d]]$cdf, basic[[d]]$k, breaks)
  }
  if (!is.null(best_mix)) {
    best_mix_cdf <- function(q) {
      s <- 0
      for (j in seq_along(best_mix$lambda)) {
        s <- s + best_mix$lambda[j] * pnorm(q, best_mix$mu[j], best_mix$sigma[j])
      }
      s
    }
    ic[, "Mixture"] <- binned_ic(x, best_mix_cdf, 3 * length(best_mix$lambda) - 1,
                                 breaks)
  }

  # KDE - built from the same data it's tested on, so it's only used as a
  # fallback when nothing else fits
  kde <- density(x)
  kde_cum <- cumsum(kde$y) * diff(kde$x[1:2])
  kde_cdf <- approxfun(kde$x, kde_cum / max(kde_cum), yleft = 0, yright = 1)
  p_kde <- chisq_gof(x, kde_cdf, 0, breaks)

  # pick the best distribution if it passes at the 5% level, otherwise use KDE
  candidates <- c(p_basic, Mixture = p_mix)
  if (all(is.na(candidates)) || max(candidates, na.rm = TRUE) < 0.05) {
    chosen <- "KDE (empirical)"
  } else {
    chosen <- names(which.max(candidates))
  }

  list(x = x, whole = whole, basic = basic, p_basic = p_basic,
       best_basic = names(which.max(p_basic)),
       mixture = best_mix, mix_pdf = mix_pdf, p_mix = p_mix,
       mix_components = if (is.null(best_mix)) NA else length(best_mix$lambda),
       ic = ic,
       kde = kde, p_kde = p_kde, chosen = chosen)
}

fit_p_value <- function(fit, type) {
  if (type == "Mixture") return(fit$p_mix)
  if (type == "KDE (empirical)") return(fit$p_kde)
  fit$p_basic[[type]]
}

# histogram with a fitted distribution on top
draw_fit <- function(fit, type, main) {
  x <- fit$x
  hist_breaks <- if (fit$whole) seq(min(x) - 0.5, max(x) + 0.5, by = 1) else "Sturges"
  h <- hist(x, breaks = hist_breaks, plot = FALSE)
  grid_x <- seq(min(x) - 1, max(x) + 1, length.out = 400)

  if (type == "KDE (empirical)") {
    curve_x <- fit$kde$x
    curve_y <- fit$kde$y
  } else if (type == "Mixture") {
    curve_x <- grid_x
    curve_y <- if (is.null(fit$mix_pdf)) NA else fit$mix_pdf(grid_x)
  } else if (fit$basic[[type]]$discrete) {
    curve_x <- seq(min(x), max(x))
    curve_y <- fit$basic[[type]]$pdf(curve_x)
  } else {
    curve_x <- grid_x
    curve_y <- fit$basic[[type]]$pdf(grid_x)
  }

  ylim <- c(0, 1.05 * max(h$density, curve_y, na.rm = TRUE))
  plot(h, freq = FALSE, col = "lightblue", border = "white", ylim = ylim,
       main = main, xlab = "", cex.main = 0.75, cex.axis = 0.7)
  if (all(is.na(curve_y))) return(invisible(NULL))
  line_col <- switch(type, "KDE (empirical)" = "darkgreen", Mixture = "black", "red")
  if (type %in% basic_names && fit$basic[[type]]$discrete) {
    lines(curve_x, curve_y, type = "b", pch = 19, cex = 0.4, col = line_col, lwd = 1.5)
  } else {
    lines(curve_x, curve_y, col = line_col, lwd = 2)
  }
}

heading("3. Distribution fitting")
fits <- lapply(wand, fit_subscale)

dist_results <- do.call(rbind, lapply(names(fits), function(v) {
  f <- fits[[v]]
  data.frame(subscale = v,
             t(round(c(f$p_basic, Mixture = f$p_mix, KDE = f$p_kde), 4)),
             mixture_components = f$mix_components,
             chosen_fit = f$chosen)
}))
cat("Chi-squared p-values (NA = not applicable or too few bins to test):\n")
print(dist_results, row.names = FALSE)
write.csv(dist_results, "tables/distribution_fits.csv", row.names = FALSE)

# AIC and BIC tables
ic_table <- function(criterion) {
  do.call(rbind, lapply(names(fits), function(v) {
    values <- fits[[v]]$ic[criterion, ]
    data.frame(subscale = v, t(round(values, 1)),
               best = names(which.min(values)))
  }))
}
aic_results <- ic_table("AIC")
bic_results <- ic_table("BIC")
cat("\nAIC for each distribution (NA = not applicable):\n")
print(aic_results, row.names = FALSE)
cat("\nBIC for each distribution (NA = not applicable):\n")
print(bic_results, row.names = FALSE)
write.csv(aic_results, "tables/distribution_aic.csv", row.names = FALSE)
write.csv(bic_results, "tables/distribution_bic.csv", row.names = FALSE)

# best fit for each of the 12 subscales
save_plot("dist_best_fits", width = 6.2, height = 8.5, {
  par(mfrow = c(4, 3), mar = c(2, 2, 2.8, 0.5))
  for (v in names(fits)) {
    f <- fits[[v]]
    draw_fit(f, f$chosen,
             sprintf("%s\n%s (p = %s)", plot_labels[v], f$chosen,
                     format.pval(fit_p_value(f, f$chosen), digits = 2)))
  }
})

# one figure per subscale comparing the best standard fit, the mixture and KDE
for (v in names(fits)) {
  f <- fits[[v]]
  save_plot(paste0("dist_fit_", v), width = 6.2, height = 2.4, {
    par(mfrow = c(1, 3), mar = c(2, 2, 2.8, 0.5))
    for (type in c(f$best_basic, "Mixture", "KDE (empirical)")) {
      draw_fit(f, type, sprintf("%s\n%s (p = %s)", plot_labels[v], type,
                                format.pval(fit_p_value(f, type), digits = 2)))
    }
  })
}

# 3b. MAP estimation (to add)


# 4. Hypothesis tests
# is ADDI higher for people above each threshold? Welch t-tests since we
# can't assume the groups have equal variances

heading("4. Hypothesis tests")
high_group <- list(
  "Depression (HADS) >= 11"         = wand$Depression_HADS >= 11,
  "Anxiety (HADS) >= 11"            = wand$Anxiety_HADS >= 11,
  "Anxiety (GAD-7) above median"    = wand$Anxiety_GAD7 > median(wand$Anxiety_GAD7),
  "Neg. Emotionality above median"  = wand$Negative_Emotionality_BFI >
                                        median(wand$Negative_Emotionality_BFI)
)

test_results <- do.call(rbind, lapply(names(high_group), function(g) {
  high <- high_group[[g]]
  two_sided <- t.test(addi[high], addi[!high])
  one_sided <- t.test(addi[high], addi[!high], alternative = "greater")
  data.frame(split = g, n_high = sum(high), n_low = sum(!high),
             mean_high = mean(addi[high]), mean_low = mean(addi[!high]),
             t = unname(two_sided$statistic), df = unname(two_sided$parameter),
             p_two_sided = two_sided$p.value, p_greater = one_sided$p.value)
}))
print(test_results, row.names = FALSE)
write.csv(test_results, "tables/hypothesis_tests.csv", row.names = FALSE)

save_plot("hyp_tests_boxplots", width = 6.2, height = 6.2, {
  par(mfrow = c(2, 2), mar = c(3, 4, 3.5, 1))
  for (i in seq_along(high_group)) {
    high <- high_group[[i]]
    group <- factor(ifelse(high, "High", "Low"), levels = c("Low", "High"))
    boxplot(addi ~ group, col = c("lightblue", "salmon"), outline = FALSE,
            xlab = "", ylab = "General Distress (ADDI)", ylim = range(addi),
            names = c(paste0("Low (n=", sum(!high), ")"),
                      paste0("High (n=", sum(high), ")")),
            main = sprintf("%s\nWelch t-test p = %s", names(high_group)[i],
                           format.pval(test_results$p_two_sided[i], digits = 2)),
            cex.main = 0.8)
    stripchart(addi ~ group, vertical = TRUE, add = TRUE, method = "jitter",
               pch = 19, cex = 0.4, col = "grey30")
  }
})


# 5. Regression and clustering

predictors <- c("Depression_HADS", "Anxiety_HADS", "Anxiety_GAD7",
                "Negative_Emotionality_BFI")

# 5a. simple regressions of ADDI on each predictor
heading("5a. Simple regressions")
simple_models <- lapply(predictors, function(v) {
  lm(reformulate(v, "General_Distress_ADDI"), data = wand)
})
names(simple_models) <- predictors

simple_table <- do.call(rbind, lapply(predictors, function(v) {
  s <- summary(simple_models[[v]])
  data.frame(predictor = v, intercept = coef(s)[1, 1], slope = coef(s)[2, 1],
             slope_p = coef(s)[2, 4], r = cor(wand[[v]], addi),
             r_squared = s$r.squared)
}))
print(simple_table, row.names = FALSE)
write.csv(simple_table, "tables/simple_regressions.csv", row.names = FALSE)

save_plot("reg_scatterplots", width = 6.2, height = 6.2, {
  par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
  for (v in predictors) {
    plot(wand[[v]], addi, pch = 19, col = adjustcolor("steelblue", 0.6),
         xlab = plot_labels[v], ylab = "General Distress (ADDI)",
         main = paste("ADDI vs", plot_labels[v]), cex.main = 0.85)
    abline(simple_models[[v]], col = "red", lwd = 2)
    row <- simple_table[simple_table$predictor == v, ]
    legend("topleft", bty = "n", cex = 0.8,
           legend = c(sprintf("r = %.2f", row$r),
                      sprintf("R-squared = %.2f", row$r_squared)))
  }
})

# 5b. multiple regression with all four
heading("5b. Multiple regression")
full_model <- lm(reformulate(predictors, "General_Distress_ADDI"), data = wand)
print(summary(full_model))

# 5c. LASSO, with lambda chosen by 10-fold cross validation
heading("5c. LASSO")
x_mat <- as.matrix(wand[, predictors])
lasso_path <- glmnet(x_mat, addi, alpha = 1)
fold_id <- sample(rep(1:10, length.out = nrow(wand)))
lasso_cv <- cv.glmnet(x_mat, addi, alpha = 1, foldid = fold_id)

# order the predictors enter the model
entry_lambda <- apply(as.matrix(lasso_path$beta) != 0, 1, function(nonzero) {
  if (any(nonzero)) lasso_path$lambda[which(nonzero)[1]] else NA
})
cat("Order predictors enter the LASSO path (first = most important):\n")
print(names(sort(entry_lambda, decreasing = TRUE)))

lasso_coefs <- data.frame(
  term       = rownames(coef(lasso_cv)),
  lambda_min = as.vector(coef(lasso_cv, s = "lambda.min")),
  lambda_1se = as.vector(coef(lasso_cv, s = "lambda.1se"))
)
cat("\nLASSO coefficients (lambda.min = lowest CV error,",
    "lambda.1se = simplest model within 1 SE of it):\n")
print(lasso_coefs, row.names = FALSE)
write.csv(lasso_coefs, "tables/lasso_coefficients.csv", row.names = FALSE)

# refit a normal regression with the predictors LASSO keeps
selected <- lasso_coefs$term[lasso_coefs$lambda_1se != 0 &
                             lasso_coefs$term != "(Intercept)"]
if (length(selected) == 0) selected <- predictors
final_model <- lm(reformulate(selected, "General_Distress_ADDI"), data = wand)
print(summary(final_model))

model_comparison <- data.frame(
  model         = c("All four predictors", "LASSO-selected"),
  predictors    = c(paste(predictors, collapse = ", "),
                    paste(selected, collapse = ", ")),
  adj_r_squared = c(summary(full_model)$adj.r.squared,
                    summary(final_model)$adj.r.squared),
  AIC           = c(AIC(full_model), AIC(final_model))
)
print(model_comparison, row.names = FALSE)
write.csv(model_comparison, "tables/model_comparison.csv", row.names = FALSE)

b <- round(coef(final_model), 2)
final_equation <- paste0("ADDI = ", b[1],
  paste0(ifelse(b[-1] >= 0, " + ", " - "), abs(b[-1]), " x ", names(b)[-1],
         collapse = ""))
cat("\nFinal model:\n", final_equation, "\n")

save_plot("reg_lasso", width = 6.2, height = 3.4, {
  par(mfrow = c(1, 2), mar = c(4, 4, 3.5, 1))
  plot(lasso_path, xvar = "lambda", col = 1:4, lwd = 2)
  legend("topright", bty = "n", cex = 0.6, lty = 1, lwd = 2, col = 1:4,
         legend = plot_labels[predictors])
  title("LASSO coefficient paths", line = 2.5, cex.main = 0.85)
  plot(lasso_cv)
  title("Cross-validated error", line = 2.5, cex.main = 0.85)
})

save_plot("reg_final_model", width = 6.2, height = 4.5, {
  plot(fitted(final_model), addi, pch = 19, col = adjustcolor("steelblue", 0.6),
       xlab = "Predicted ADDI", ylab = "Observed ADDI",
       main = sprintf("Final model (adjusted R-squared = %.2f)",
                      summary(final_model)$adj.r.squared), cex.main = 0.9)
  abline(0, 1, col = "red", lwd = 2)
  mtext(final_equation, side = 3, line = 0.2, cex = 0.6)
})

save_plot("reg_diagnostics", width = 6.2, height = 6.2, {
  par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
  plot(final_model)
})

# 5d. k-means clustering on the standardised scores
heading("5d. K-means clustering")
cluster_vars <- c("General_Distress_ADDI", "Anxiety_GAD7", "Anxiety_HADS",
                  "Depression_HADS", "Negative_Emotionality_BFI")
x_scaled <- scale(wand[, cluster_vars])

# elbow method for k = 1 to 8
wss <- sapply(1:8, function(k) kmeans(x_scaled, centers = k, nstart = 25)$tot.withinss)
km <- kmeans(x_scaled, centers = 3, nstart = 25)

# number clusters from lowest to highest distress
cluster_order <- order(tapply(addi, km$cluster, mean))
cluster <- match(km$cluster, cluster_order)

cluster_profile <- aggregate(wand[, cluster_vars], by = list(cluster = cluster), FUN = mean)
cluster_profile$n <- as.vector(table(cluster))
print(cluster_profile, row.names = FALSE)
write.csv(cluster_profile, "tables/cluster_profiles.csv", row.names = FALSE)

pca <- prcomp(x_scaled)
pc_var <- round(100 * summary(pca)$importance[2, 1:2])
cluster_cols <- c("steelblue", "orange", "firebrick")

save_plot("cluster_kmeans", width = 6.2, height = 3.4, {
  par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1))
  plot(1:8, wss, type = "b", pch = 19, xlab = "Number of clusters (k)",
       ylab = "Within-cluster sum of squares", main = "Elbow method",
       cex.main = 0.85)
  abline(v = 3, lty = 2, col = "grey50")
  plot(pca$x[, 1], pca$x[, 2], pch = 19, cex = 0.7, col = cluster_cols[cluster],
       xlab = paste0("PC1 (", pc_var[1], "%)"),
       ylab = paste0("PC2 (", pc_var[2], "%)"),
       main = "K-means clusters\n(first 2 principal components)",
       cex.main = 0.85)
  legend("topright", bty = "n", cex = 0.7, pch = 19, col = cluster_cols,
         legend = paste("Cluster", 1:3))
})


# Session info
print(sessionInfo())
