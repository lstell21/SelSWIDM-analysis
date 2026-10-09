# CONSTANTS ----
# One color per condition, used by every figure that distinguishes the two
# arms, so that the captions ("yellow: random, purple: selective") hold
# everywhere. viridis(2, direction = -1) = c("#FDE725FF", "#440154FF").
CONDITION_COLORS <- c("random" = "#FDE725FF", "selective" = "#440154FF")


# LOCAL HELPER FUNCTIONS ----
# Export a plot
export_plot <- function(plot, name, plots_dir = "./plots/", width, height, res) {
  # create directory if it doesn't exist
  if (!dir.exists(plots_dir)) {
    dir.create(plots_dir, recursive = TRUE)
  }
  # create and export image file from plot
  png(filename = paste0(plots_dir, name, ".png"), width = width, height = height, res = res)
  plot(plot)
  dev.off()
}

# Export a plot for print
export_plot_print <- function(plot, name, width, height, is_appendix = FALSE) {
  plots_dir <- ifelse(is_appendix, "./plots/print/appendix/", "./plots/print/")
  export_plot(plot, name, plots_dir, width, height, 300)
}

# Export a plot for presentation
export_plot_presentation <- function(plot, name, width, height, is_appendix = FALSE) {
  plots_dir <- ifelse(is_appendix, "./plots/presentation/appendix/", "./plots/presentation/")
  export_plot(plot, name, plots_dir, round(width/2/10, 0)*10, round(height/2/10, 0)*10, 150)
}

# Export a plot for web
export_plot_web <- function(plot, name, width, height, is_appendix = FALSE) {
  plots_dir <- ifelse(is_appendix, "./plots/web/appendix/", "./plots/web/")
  export_plot(plot, name, plots_dir, round(width/4/10, 0)*10, round(height/4/10, 0)*10, 72)
}

# Computes descriptive statistics
get_descriptives <- function(data) {
  return(list(
    "min"    = min(data),
    "max"    = max(data),
    "mean"   = mean(data),
    "sd"     = sd(data),
    "median" = median(data),
    "iqr"    = IQR(data)
  ))
}

# Test whether data is normaly distributed
norm_test <- function(data) {
  
  # Shapiro-Wilk normality test
  #norm_test <- shapiro.test(data)                                # error: too many observations --> Kolmogorov-Smirnov normality test
  
  # Kolmogorov-Smirnov normality test
  #norm_test <- ks.test(data, "pnorm", mean(data), sd(data))      # warning: ties in the data --> Anderson-Darling normality test
  
  # Anderson-Darling normality test
  norm_test <- ad.test(data)
  
  return(norm_test)
}

# Computes Cohen's d for t-test effect size
cohen_d <- function(x, y) {
  pooled_sd <- sqrt(((length(x) - 1) * var(x) + (length(y) - 1) * var(y)) / (length(x) + length(y) - 2))
  d <- (mean(x) - mean(y)) / pooled_sd
  return(d)
}

# Performs Fisher's r-to-z transformation.
# |r| = 1 is possible for small, fully sorted networks and would give z = Inf,
# which propagates silently into the t test; clamp just inside (-1, 1).
fisher_r_to_z <- function(r, eps = 1e-6) {
  r <- pmin(pmax(r, -1 + eps), 1 - eps)
  z <- 0.5 * log((1 + r) / (1 - r))
  return(z)
} 

# Computation of pseudo-R^2 for quasibinomial regression models
pseudoR2 <- function(m0, m1) {
  deviance_m0 <- deviance(m0)
  deviance_m1 <- deviance(m1)
  if (!is.na(deviance_m1) && !is.na(deviance_m0)) {
    return(1 - (deviance_m1 / deviance_m0))
  } else {
    stop("Deviance or residuals contain NA values")
  }
}

# Computation of overdispersion
overdisp_fun <- function(model) {
  rdf <- df.residual(model)
  rp <- residuals(model, type = "pearson")
  Pearson.chisq <- sum(rp^2)
  prat <- Pearson.chisq / rdf
  pval <- pchisq(Pearson.chisq, df = rdf, lower.tail = FALSE)
  c(chisq = Pearson.chisq, ratio = prat, rdf = rdf, p = pval)
}


# TARGETS ----
## Visualizations ----

# Visualization of change of homophily over time
# phase - for a BOTH design (round summary passed through add_phase_time()):
#         "static" or "dynamic"; the pre-epidemic rounds plus that arm are
#         plotted against t.phase. NULL for a dynamic-only design.
plot_change_homophily <- function(rs_data, phase = NULL) {
  rs_data <- select_phase(rs_data, phase)   # dynamic-only data: checked, unchanged
  rm(phase)   # this frame is the plot's plot_env; keep it as it was before `phase`

  # create a complete grid for all rounds and fill missing values with last entry for homophily
  rs_data <- rs_data %>%
    group_by(sim.cnt, nb.selective) %>%
    complete(sim.round = 1:max(rs_data$sim.round)) %>% 
    fill(net.assortativity.risk.perception, .direction = "down")
  
  # calculate the median and interquartile ranges
  summary_data <- rs_data %>%
    group_by(sim.round, nb.selective) %>%
    summarize(
      mdn = median(net.assortativity.risk.perception),
      Q1 = quantile(net.assortativity.risk.perception, 0.25),
      Q3 = quantile(net.assortativity.risk.perception, 0.75)
    )
  
  # condition colors (fixed mapping, see CONDITION_COLORS)
  color_palette <- CONDITION_COLORS
  
  # plot the data
  plot <- ggplot(summary_data, aes(x = sim.round, y = mdn, color = nb.selective, fill = nb.selective)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = Q1, ymax = Q3), alpha = 0.3, color = NA) +
    labs(
      x = "Time step",
      y = "Health behavior homophily",
      color = "Contact selection",
      fill = "Contact selection"
    ) +
    theme_minimal() +
    xlim(1, 40) +
    scale_color_manual(values = color_palette) +
    scale_fill_manual(values = color_palette)

  return(plot)
}

# Visualization of change of clustering over time (phase: see plot_change_homophily())
plot_change_clustering <- function(rs_data, phase = NULL) {
  rs_data <- select_phase(rs_data, phase)   # dynamic-only data: checked, unchanged
  rm(phase)   # this frame is the plot's plot_env; keep it as it was before `phase`

  # create a complete grid for all rounds and fill missing values with last entry for clustering
  rs_data <- rs_data %>%
    group_by(sim.cnt, nb.selective) %>%
    complete(sim.round = 1:max(rs_data$sim.round)) %>% 
    fill(net.clustering.av, .direction = "down")
  
  # calculate the median and interquartile ranges
  summary_data <- rs_data %>%
    group_by(sim.round, nb.selective) %>%
    summarize(
      mdn = median(net.clustering.av),
      Q1 = quantile(net.clustering.av, 0.25),
      Q3 = quantile(net.clustering.av, 0.75)
    )
  
  # condition colors (fixed mapping, see CONDITION_COLORS)
  color_palette <- CONDITION_COLORS
  
  # plot the data
  plot <- ggplot(summary_data, aes(x = sim.round, y = mdn, color = nb.selective, fill = nb.selective)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = Q1, ymax = Q3), alpha = 0.3, color = NA) +
    labs(
      x = "Time step",
      y = "Network clustering",
      color = "Contact selection",
      fill = "Contact selection"
    ) +
    theme_minimal() +
    xlim(1, 40) +
    scale_color_manual(values = color_palette) +
    scale_fill_manual(values = color_palette)
  
  return(plot)
}

# Creates a scatter plot for the given data and names
plot_scatter <- function(df, x_var, y_var, x_name, y_name) {
  plot_scatter <- ggplot(df, aes_string(x=x_var, y=y_var)) + 
    geom_point(alpha = 0.05) +
    # geom_smooth(method=lm) +
    labs(
      x = x_name,
      y = y_name
    ) + 
    theme_minimal()
  return(plot_scatter)
}

# Creates a violin plot for the given data and names
plot_violin <- function(df, x_var, y_var, x_name, y_name, show_p = TRUE, wrap_var = NULL) {
  
  # condition colors (fixed mapping, see CONDITION_COLORS). The palette used to
  # be built from unique(df$nb.selective), whose order depends on which
  # condition happens to come first in the data, so Figure 2 ended up with the
  # colors of Figure 1 swapped while both captions say yellow = random.
  color_palette <- CONDITION_COLORS
  
  # basic violin plot
  plot_violin <- ggplot(df, aes(x = .data[[x_var]], y = .data[[y_var]], fill = .data[[x_var]])) + 
    geom_violin(alpha = 0.3) +
    geom_boxplot(width = 0.075, alpha = 0.6) +
    labs(
      x = x_name,
      y = y_name,
      color = "Contact selection",
      fill = "Contact selection"
    ) + 
    theme_minimal() +
    scale_fill_manual(values = color_palette)   # only fill is mapped in this plot
  
  # p-value(s)
  if (show_p) {
    label_x <- ifelse(grepl("~", wrap_var, fixed = TRUE), 1.35, 1.175)
    plot_violin <- plot_violin + 
      stat_compare_means(aes(label = sprintf("p = %.2g", ..p..)), 
                         method = "wilcox.test", 
                         label.x = label_x, label.y = 102)
  }
  
  # facet wrap
  if (!is.null(wrap_var)) {
    plot_violin <- plot_violin + 
      facet_grid(as.formula(paste("~", wrap_var)))
  }
  
  return(plot_violin)
}

# Creates marginal effects plots for interaction effects of regression models
plot_marginal_effects <- function(model, pred, mod, mod_bins, mod_group, labels,
                                  shade_from = NULL) {

  # data preparations  
  predicted_data <- ggpredict(
    model,
    terms = c(
      paste0(pred, " [all]"),   # use all values for predictor to ensure smooth plots
      paste0(mod, " [", paste(mod_bins, collapse = ","), "]")   # use custom bin
    )
  )
  
  # color blind compatible colors
  values <- unique(predicted_data$group)
  if (mod_group == 1) {
    viridis_option = "viridis"
  } else if (mod_group == 2) {
    viridis_option = "plasma"
  } else if (mod_group == 3) {
    viridis_option = "magma"
  } else if (mod_group == 4) {
    viridis_option = "inferno"
  } else if (mod_group == 5) {
    viridis_option = "cividis"
  } else if (mod_group == 6) {
    viridis_option = "mako"
  } else if (mod_group == 7) {
    viridis_option = "rocket"
  } else {
    viridis_option = "turbo"
  }
  color_palette <- setNames(viridis(length(values), option = viridis_option, direction = -1), values)
  
  # plot
  p <- ggplot(predicted_data, aes(x = x, y = predicted, color = group))
  if (!is.null(shade_from)) {
    # above shade_from the connectivity exclusion removes many runs, so the
    # curves there rest on fewer, selected networks
    p <- p + annotate("rect", xmin = shade_from, xmax = Inf, ymin = -Inf, ymax = Inf,
                      fill = "grey50", alpha = 0.08)
  }
  p <- p +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group), alpha = 0.1, color = NA) +
    labs(
      x = labels[["x"]],
      y = labels[["y"]],
      color = labels[["color"]],
      fill = labels[["color"]]
    ) +
    theme_minimal() +
    theme(
      legend.position = "right",
      plot.title = element_blank(),                 # Remove the plot title
      text = element_text(size = 12),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = 10)
    ) +
    scale_color_manual(values = color_palette) +
    scale_fill_manual(values = color_palette)
  
  return(p)
}

# Export plots
export_plots <- function(plot, name, width, height, is_appendix = FALSE) {
  export_plot_print(plot, name, width, height, is_appendix)
  export_plot_presentation(plot, name, width, height, is_appendix)
  export_plot_web(plot, name, width, height, is_appendix)
}


## Numerical analyses ----
# Function to compare whether two groups are significantly different
compare_groups <- function(group1, group2, is_correlation = FALSE) {
  
  desc_group1 <- get_descriptives(group1)
  desc_group2 <- get_descriptives(group2)
  
  # For correlations the test and Cohen's d are computed on the Fisher-z
  # scale, while desc_group1/2 above describe the raw assortativity. Both
  # scales are returned so that the text can say which one a number is on.
  desc_group1_z <- NULL
  desc_group2_z <- NULL
  if (is_correlation) {
    group1 <- fisher_r_to_z(group1)
    group2 <- fisher_r_to_z(group2)
    desc_group1_z <- get_descriptives(group1)
    desc_group2_z <- get_descriptives(group2)
  }
  
  is_normal <- ((norm_test(group1)$p.value > 0.05) && (norm_test(group2)$p.value > 0.05))
  
  # wilcox only necessary, when not comparing correlations (Fisher's r-to-z transformation converts the correlation coefficients into values that are 
  # approximately normally distributed, even if the original correlations are not) and when the data is not normally distributed
  if (!is_correlation && !is_normal) {
    test <- wilcox.test(group1, group2)
    
    Z <- ifelse(test$p.value == 0, 8, qnorm(test$p.value / 2))    # set to 8 (corresponding to p.value < 0.0001)
    N <- length(group1) + length(group2)
    
    return(list(
      "desc_group1"        = desc_group1,
      "desc_group2"        = desc_group2,
      "is_normal"          = is_normal,
      "test"               = test,
      "method"             = test$method,
      "U"                  = test$statistic,
      "Z"                  = Z,
      "p-value"            = test$p.value,
      "N"                  = N,
      "effect size (r)"    = abs(Z) / sqrt(N)
    ))
  } else {
    has_equal_variance <- (bartlett.test(list(group1, group2))$p.value > 0.05)
    if (has_equal_variance) {
      test <- t.test(group1, group2, var.equal = TRUE)
    } else {
      test <- t.test(group1, group2, var.equal = FALSE)
    }
    return(list(
      "desc_group1"           = desc_group1,
      "desc_group2"           = desc_group2,
      "desc_group1_z"         = desc_group1_z,   # Fisher-z scale (correlations only)
      "desc_group2_z"         = desc_group2_z,
      "is_normal"             = is_normal,
      "test"                  = test,
      "method"                = test$method,
      "t"                     = test$statistic,
      "df"                    = test$parameter,
      "p-value"               = test$p.value,
      "effect size (cohen_d)" = cohen_d(group1, group2),   # on the Fisher-z scale when is_correlation
      "effect size scale"     = ifelse(is_correlation, "Fisher z", "raw")
    ))
  }
}


regression_analyses <- function(ss_data, response = "net.dynamic.pct.rec") {
  # The models' formula environment is this frame, and it is stored with them
  # (test_c3). The formulas are written with the response spliced in by
  # bquote(), which yields the same call as the literal formula, and the two
  # helper variables are dropped on exit, so the stored frame is unchanged.
  y <- as.name(response)
  on.exit(rm(y, response))
  
  # model0 <- glmer(
  #   net.dynamic.pct.rec ~
  #     1 +
  #     (1 | nb.N),  # Random intercept for each network size
  #   family = binomial,
  #   data = ss_data,
  #   weights = nb.N  # Number of agents in the network
  # )
  # 
  # model1 <- glmer(
  #   net.dynamic.pct.rec ~
  #     nb.isselective_scaled +
  #     (1 | nb.N),  # Random intercept for each network size
  #   family = binomial,
  #   data = ss_data,
  #   weights = nb.N  # Number of agents in the network
  # )
  # 
  # overdisp_fun(model1)
  # 
  # ### problems with overdispersion --> switching to quasibinomial model
  # ### In binomial regression, you're predicting a binary outcome (like "success/failure" or "yes/no") or a proportion (e.g., how many people out of a group got infected). The binomial model assumes that the variability in the data is fully explained by the predictors and the model structure. However, sometimes the real-world data has more variation than expected—this extra variation is called overdispersion.
  # ### Quasibinomial regression allows for this extra variability by adding a dispersion parameter that adjusts the model to account for overdispersion. This makes the model more flexible and better suited for real-world data where variability is often higher than expected.
  
  
  model0_quasi <- eval(bquote(glm(
    .(y) ~
      1,
    family = quasibinomial,
    data = ss_data
  )))
  model1_quasi <- eval(bquote(glm(
    .(y) ~
      nb.isselective,
    family = quasibinomial,
    data = ss_data
  )))
  model2_quasi <- eval(bquote(glm(
    .(y) ~
      nb.isselective +
      nb.N,
    family = quasibinomial,
    data = ss_data
  )))
  model3_quasi <- eval(bquote(glm(
    .(y) ~
      nb.isselective +
      nb.d,
    family = quasibinomial,
    data = ss_data
  )))
  model4_quasi <- eval(bquote(glm(
    .(y) ~
      nb.isselective +
      nb.alpha +
      nb.omega,
    family = quasibinomial,
    data = ss_data
  )))
  model5_quasi <- eval(bquote(glm(
    .(y) ~
      nb.isselective +
      nb.gamma +
      nb.sigma,
    family = quasibinomial,
    data = ss_data
  )))
  model6_quasi <- eval(bquote(glm(
    .(y) ~
      nb.isselective +
      nb.N +
      nb.d +
      nb.alpha +
      nb.omega +
      nb.gamma +
      nb.sigma,
    family = quasibinomial,
    data = ss_data
  )))
  # Model 7 is the full specification reported as Model 2 of Table 3. It is
  # defined in R/03_specification.R (MAIN_TERMS) together with the reasons for
  # its two departures from the published version: alpha as a natural spline
  # interacted with gamma, and the s interactions admitted by a forward screen
  # on p < 0.001 and |estimate per SD| > 0.01 without the delta-R2 test
  # (record: target screen_s_main).
  #
  # The structural interactions are the published set (N x d, d x gamma,
  # omega x gamma, alpha x gamma). NOTE: the stated rule (p < 0.001,
  # |estimate| > 0.01, delta pseudo-R2 > 0.01) does not reproduce this set on
  # the re-run data: against the main-effects model only alpha x gamma clears
  # delta-R2 > 0.01 (d x gamma 0.008, omega x gamma 0.002, N x d 0.001), and
  # N x omega (0.0014) would rank above N x d. Open with Hendrik.
  # (default outcome: the call is kept verbatim, see table_model())
  model7_quasi <- if (identical(response, DEFAULT_RESPONSE)) fit_quasi(MAIN_TERMS, ss_data) else
    fit_quasi(MAIN_TERMS, ss_data, response)

  return(list(
    "models" = list(
      "model0"    = model0_quasi,
      "model1"    = model1_quasi,
      "model2"    = model2_quasi,
      "model3"    = model3_quasi,
      "model4"    = model4_quasi,
      "model5"    = model5_quasi,
      "model6"    = model6_quasi,
      "model7"    = model7_quasi
    ),
    # centred refits for the results table; predictions are identical
    "table_model1" = table_model("nb.isselective", ss_data, response),
    "table_model2" = table_model(MAIN_TERMS, ss_data, response),
    "pseudo_r2" = list(
      "model1_r2" = round(pseudoR2(model0_quasi, model1_quasi), 3),
      "model2_r2" = round(pseudoR2(model0_quasi, model2_quasi), 3),
      "model3_r2" = round(pseudoR2(model0_quasi, model3_quasi), 3),
      "model4_r2" = round(pseudoR2(model0_quasi, model4_quasi), 3),
      "model5_r2" = round(pseudoR2(model0_quasi, model5_quasi), 3),
      "model6_r2" = round(pseudoR2(model0_quasi, model6_quasi), 3),
      "model7_r2" = round(pseudoR2(model0_quasi, model7_quasi), 3)
    )
  ))
}


