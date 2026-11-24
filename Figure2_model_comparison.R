# Figure 2 — Statistical significance is not evidence of linear model adequacy
# Reproducible mock-data demonstration for "The Linearity Trap in Microbiology"
#
# Outputs:
#   Figure2_model_comparison.png  : four mock datasets, linear vs. nonlinear GAM
#   Figure2_residual_diagnostics.png : residual-versus-fitted diagnostics
#   Figure2_model_metrics.csv     : complementary model-comparison statistics
#
# Required packages: ggplot2, mgcv, patchwork
# Install if needed:
# install.packages(c("ggplot2", "mgcv", "patchwork"))

set.seed(20261124)

suppressPackageStartupMessages({
  library(ggplot2)
  library(mgcv)
  library(patchwork)
})

# ----------------------------- 1. Mock datasets -----------------------------

n <- 60

mock_data <- list(
  "A. Saturating response" = {
    x <- sort(runif(n, 0, 50))
    y <- 5 + 90 * (1 - exp(-x / 8)) + rnorm(n, 0, 5)
    data.frame(x = x, y = y)
  },
  "B. Unimodal response" = {
    x <- sort(runif(n, 0, 36))
    y <- 82 - 0.12 * (x - 23)^2 + rnorm(n, 0, 6)
    data.frame(x = x, y = y)
  },
  "C. Sigmoidal response" = {
    x <- sort(runif(n, 0, 32))
    y <- 8 + 88 / (1 + exp(-(x - 15) / 2.8)) + rnorm(n, 0, 5)
    data.frame(x = x, y = y)
  },
  "D. Threshold response" = {
    x <- sort(runif(n, 0, 40))
    y <- 12 + 2.0 * pmax(x - 17, 0) + rnorm(n, 0, 5.5)
    data.frame(x = x, y = y)
  }
)

# ----------------------------- 2. Model fitting -----------------------------

# A linear model is compared with a penalized regression spline (GAM).
# The GAM is deliberately the same candidate class in all panels. Its smoothness
# is estimated from the data, rather than imposing a different curve by eye.
fit_models <- function(dat) {
  linear <- lm(y ~ x, data = dat)
  nonlinear <- gam(y ~ s(x, k = 7, bs = "cr"),
                   data = dat, method = "ML")
  list(linear = linear, nonlinear = nonlinear)
}

# Small-sample corrected Akaike information criterion.
AICc <- function(model) {
  ll <- logLik(model)
  k <- attr(ll, "df")
  nn <- nobs(model)
  as.numeric(AIC(model) + (2 * k * (k + 1)) / (nn - k - 1))
}

# Leave-one-out cross-validation RMSE. Each model is refitted without the
# held-out observation; this assesses prediction rather than in-sample fit.
loocv_rmse <- function(dat, model_type) {
  errors <- numeric(nrow(dat))

  for (i in seq_len(nrow(dat))) {
    train <- dat[-i, , drop = FALSE]
    test  <- dat[i, , drop = FALSE]

    if (model_type == "linear") {
      m <- lm(y ~ x, data = train)
    } else {
      m <- gam(y ~ s(x, k = 7, bs = "cr"),
               data = train, method = "ML")
    }

    errors[i] <- test$y - predict(m, newdata = test)
  }

  sqrt(mean(errors^2))
}

# Diagnostic p-values are descriptive flags, not automatic model-selection
# rules. Shapiro-Wilk assesses residual normality. The auxiliary regression
# below is a simple Breusch-Pagan-style test for changing residual variance.
residual_diagnostics <- function(model) {
  r <- residuals(model)
  fitted_values <- fitted(model)

  shapiro_p <- tryCatch(
    shapiro.test(r)$p.value,
    error = function(e) NA_real_
  )

  bp_p <- tryCatch({
    aux <- lm(I(r^2) ~ fitted_values)
    anova(aux)$`Pr(>F)`[1]
  }, error = function(e) NA_real_)

  c(shapiro_p = shapiro_p, variance_test_p = bp_p)
}

# ----------------------------- 3. Predictions ------------------------------

fits <- lapply(mock_data, fit_models)

prediction_data <- do.call(rbind, lapply(names(mock_data), function(nm) {
  dat <- mock_data[[nm]]
  mod <- fits[[nm]]

  grid <- data.frame(
    x = seq(min(dat$x), max(dat$x), length.out = 250)
  )

  data.frame(
    scenario = nm,
    x = grid$x,
    linear = as.numeric(predict(mod$linear, newdata = grid)),
    linear_se = as.numeric(predict(mod$linear, newdata = grid, se.fit = TRUE)$se.fit),
    nonlinear = as.numeric(predict(mod$nonlinear, newdata = grid)),
    nonlinear_se = as.numeric(predict(mod$nonlinear, newdata = grid, se.fit = TRUE)$se.fit)
  )
}))

prediction_long <- do.call(rbind, lapply(names(mock_data), function(nm) {
  p <- prediction_data[prediction_data$scenario == nm, ]
  rbind(
    data.frame(
      scenario = nm, x = p$x, yhat = p$linear,
      lower = p$linear - 1.96 * p$linear_se,
      upper = p$linear + 1.96 * p$linear_se,
      model = "Linear"
    ),
    data.frame(
      scenario = nm, x = p$x, yhat = p$nonlinear,
      lower = p$nonlinear - 1.96 * p$nonlinear_se,
      upper = p$nonlinear + 1.96 * p$nonlinear_se,
      model = "Nonlinear GAM"
    )
  )
}))

observations <- do.call(rbind, lapply(names(mock_data), function(nm) {
  transform(mock_data[[nm]], scenario = nm)
}))

# ----------------------------- 4. Model metrics ----------------------------

metrics <- do.call(rbind, lapply(names(mock_data), function(nm) {
  dat <- mock_data[[nm]]
  mod <- fits[[nm]]

  lin_summary <- summary(mod$linear)
  gam_summary <- summary(mod$nonlinear)

  lin_aicc <- AICc(mod$linear)
  gam_aicc <- AICc(mod$nonlinear)

  lin_cv <- loocv_rmse(dat, "linear")
  gam_cv <- loocv_rmse(dat, "nonlinear")

  gam_smooth_p <- if (!is.null(gam_summary$s.table)) {
    gam_summary$s.table[1, ncol(gam_summary$s.table)]
  } else {
    NA_real_
  }

  lin_diag <- residual_diagnostics(mod$linear)
  gam_diag <- residual_diagnostics(mod$nonlinear)

  data.frame(
    scenario = nm,
    n = nrow(dat),
    linear_slope_p = coef(lin_summary)[2, "Pr(>|t|)"],
    linear_slope_CI_low = confint(mod$linear)["x", 1],
    linear_slope_CI_high = confint(mod$linear)["x", 2],
    GAM_smooth_p = as.numeric(gam_smooth_p),
    linear_adjusted_R2 = lin_summary$adj.r.squared,
    GAM_adjusted_R2 = gam_summary$r.sq,
    linear_AICc = lin_aicc,
    GAM_AICc = gam_aicc,
    delta_AICc_linear_minus_GAM = lin_aicc - gam_aicc,
    linear_LOOCV_RMSE = lin_cv,
    GAM_LOOCV_RMSE = gam_cv,
    linear_residual_SD = sigma(mod$linear),
    GAM_residual_SD = sqrt(mean(residuals(mod$nonlinear)^2)),
    linear_Shapiro_p = unname(lin_diag["shapiro_p"]),
    GAM_Shapiro_p = unname(gam_diag["shapiro_p"]),
    linear_variance_test_p = unname(lin_diag["variance_test_p"]),
    GAM_variance_test_p = unname(gam_diag["variance_test_p"])
  )
}))

write.csv(metrics, "Figure2_model_metrics.csv", row.names = FALSE)

# Labels show multiple complementary criteria. Positive delta AICc means the
# GAM has the lower AICc. Lower LOOCV RMSE indicates better held-out prediction.
format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("< 0.001")
  sprintf("= %.3f", p)
}

annotation_data <- do.call(rbind, lapply(names(mock_data), function(nm) {
  m <- metrics[metrics$scenario == nm, ]
  data.frame(
    scenario = nm,
    label = paste0(
      "Linear slope p ", format_p(m$linear_slope_p), "\n",
      "Delta AICc (linear - GAM) = ",
      sprintf("%.1f", m$delta_AICc_linear_minus_GAM), "\n",
      "LOOCV RMSE: linear = ", sprintf("%.1f", m$linear_LOOCV_RMSE),
      "; GAM = ", sprintf("%.1f", m$GAM_LOOCV_RMSE)
    )
  )
}))

# ----------------------------- 5. Main figure ------------------------------

main_plot <- ggplot() +
  geom_point(
    data = observations,
    aes(x = x, y = y),
    shape = 21, size = 2.2, stroke = 0.55,
    fill = "white", colour = "black"
  ) +
  geom_ribbon(
    data = prediction_long,
    aes(x = x, ymin = lower, ymax = upper, fill = model),
    alpha = 0.12, colour = NA
  ) +
  geom_line(
    data = prediction_long,
    aes(x = x, y = yhat, colour = model),
    linewidth = 0.95
  ) +
  geom_text(
    data = annotation_data,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.04, vjust = 1.15,
    size = 3.0, colour = "black",
    inherit.aes = FALSE,
    lineheight = 1.05
  ) +
  facet_wrap(~ scenario, scales = "free", ncol = 2) +
  scale_colour_manual(
    values = c("Linear" = "#D73027", "Nonlinear GAM" = "#2166AC"),
    breaks = c("Linear", "Nonlinear GAM")
  ) +
  scale_fill_manual(
    values = c("Linear" = "#D73027", "Nonlinear GAM" = "#2166AC"),
    guide = "none"
  ) +
  labs(
    x = "X variable",
    y = "Y variable",
    colour = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    legend.justification = "left",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    axis.title = element_text(size = 11),
    axis.text = element_text(colour = "black"),
    panel.spacing = unit(1.25, "lines"),
    plot.margin = margin(8, 16, 8, 8)
  )

ggsave(
  "Figure2_model_comparison.png",
  main_plot, width = 10, height = 8, dpi = 600,
  bg = "white"
)

ggsave(
  "Figure2_model_comparison.svg",
  main_plot, width = 10, height = 8, dpi = 600,
  bg = "white"
)


# ----------------------------- 6. Residual diagnostics ---------------------

residual_data <- do.call(rbind, lapply(names(mock_data), function(nm) {
  dat <- mock_data[[nm]]
  mod <- fits[[nm]]

  rbind(
    data.frame(
      scenario = nm,
      model = "Linear",
      fitted = fitted(mod$linear),
      residual = residuals(mod$linear)
    ),
    data.frame(
      scenario = nm,
      model = "Nonlinear GAM",
      fitted = fitted(mod$nonlinear),
      residual = residuals(mod$nonlinear)
    )
  )
}))

diagnostic_plot <- ggplot(
  residual_data,
  aes(x = fitted, y = residual)
) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.45,
             colour = "grey35") +
  geom_point(shape = 21, size = 1.8, fill = "white",
             colour = "black") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              linewidth = 0.65, colour = "#2166AC") +
  facet_grid(scenario ~ model, scales = "free") +
  labs(x = "Fitted values", y = "Residuals") +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    panel.spacing = unit(0.8, "lines")
  )

ggsave(
  "Figure2_residual_diagnostics.png",
  diagnostic_plot, width = 10, height = 10, dpi = 600,
  bg = "white"
)

ggsave(
  "Figure2_residual_diagnostics.svg",
  diagnostic_plot, width = 10, height = 10, dpi = 600,
  bg = "white"
)

# ----------------------------- 7. Console report ---------------------------

cat("\nModel comparison summary\n")
cat("========================\n")
print(
  metrics[, c(
    "scenario", "linear_slope_p", "GAM_smooth_p",
    "delta_AICc_linear_minus_GAM",
    "linear_LOOCV_RMSE", "GAM_LOOCV_RMSE"
  )],
  row.names = FALSE
)

cat("\nFiles written to the current working directory:\n")
cat("- Figure2_model_comparison.png\n")
cat("- Figure2_residual_diagnostics.png\n")
cat("- Figure2_model_metrics.csv\n")

# Interpretation:
# 1. A significant linear slope tests whether the fitted linear slope differs
#    from zero; it does not test whether the linear functional form is adequate.
# 2. Lower AICc and lower LOOCV RMSE favour the corresponding candidate model.
# 3. Residual plots and diagnostic tests should be interpreted alongside the
#    biological question and candidate-model assumptions.
# 4. Shaded bands are approximate pointwise 95% confidence intervals for the
#    estimated mean response; they are not prediction intervals for new data.
# 5. A GAM is a flexible descriptive alternative, not a mechanistic explanation.
#    Its superiority in these mock data does not establish a biological mechanism.
