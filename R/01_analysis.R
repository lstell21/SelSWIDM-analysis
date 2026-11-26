# CONSTANTS ----
# The condition colours (CONDITION_COLORS: random yellow, selective purple),
# the theme, the sizes and the other palettes are in R/00_theme.R.


# LOCAL HELPER FUNCTIONS ----
# Export a plot
export_plot <- function(plot, name, plots_dir = "./plots/", width, height, res) {
  # create directory if it doesn't exist
  if (!dir.exists(plots_dir)) {
    dir.create(plots_dir, recursive = TRUE)
  }
  # create and export image file from plot; ragg draws text and anti-aliasing
  # the same way on every operating system (the Windows png() device does not)
  ragg::agg_png(filename = paste0(plots_dir, name, ".png"), width = width, height = height,
                units = "px", res = res)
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

# Time axis of Figure 1 and its clustering version (A19, plan item 2): the
# burn-in, read from the data (the last pre-epidemic round), and the first
# FIG_OUTBREAK_ROUNDS rounds of the outbreak -- 1 to 40 with the current
# 10-round burn-in, 1 to 60 with the final 30-round one.
FIG_OUTBREAK_ROUNDS <- 30
burn_in_rounds <- function(rs_data) max(rs_data$sim.round[rs_data$sim.stage == "pre-epidemic"])

# Visualization of change of homophily over time
# phase - for a BOTH design (round summary passed through add_phase_time()):
#         "static" or "dynamic"; the pre-epidemic rounds plus that arm are
#         plotted against t.phase. NULL for a dynamic-only design.
plot_change_homophily <- function(rs_data, phase = NULL) {
  rs_data <- select_phase(rs_data, phase)   # dynamic-only data: checked, unchanged
  rm(phase)   # this frame is the plot's plot_env; keep it as it was before `phase`
  x_max <- burn_in_rounds(rs_data) + FIG_OUTBREAK_ROUNDS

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
  # ribbons first, so that both median lines stay on top
  plot <- ggplot(summary_data, aes(x = sim.round, y = mdn, color = nb.selective, fill = nb.selective)) +
    geom_ribbon(aes(ymin = Q1, ymax = Q3), alpha = FIG_IQR_ALPHA, color = NA) +
    geom_line(linewidth = FIG_LINEWIDTH) +
    labs(
      x = FIG_LABELS$time,
      y = FIG_LABELS$homophily,
      color = FIG_LABELS$condition,
      fill = FIG_LABELS$condition
    ) +
    theme_selcor() +
    xlim(1, x_max) +
    scale_color_manual(values = color_palette) +
    scale_fill_manual(values = color_palette)

  return(plot)
}

# Visualization of change of clustering over time (phase: see plot_change_homophily())
plot_change_clustering <- function(rs_data, phase = NULL) {
  rs_data <- select_phase(rs_data, phase)   # dynamic-only data: checked, unchanged
  rm(phase)   # this frame is the plot's plot_env; keep it as it was before `phase`
  x_max <- burn_in_rounds(rs_data) + FIG_OUTBREAK_ROUNDS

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
    geom_ribbon(aes(ymin = Q1, ymax = Q3), alpha = FIG_IQR_ALPHA, color = NA) +
    geom_line(linewidth = FIG_LINEWIDTH) +
    labs(
      x = FIG_LABELS$time,
      y = "Network clustering",
      color = FIG_LABELS$condition,
      fill = FIG_LABELS$condition
    ) +
    theme_selcor() +
    xlim(1, x_max) +
    scale_color_manual(values = color_palette) +
    scale_fill_manual(values = color_palette)
  
  return(plot)
}

# Creates a scatter plot for the given data and names
plot_scatter <- function(df, x_var, y_var, x_name, y_name) {
  plot_scatter <- ggplot(df, aes(x = .data[[x_var]], y = .data[[y_var]])) +   # aes_string() is deprecated
    geom_point(alpha = 0.05, size = FIG_SCATTER_SIZE) +
    # geom_smooth(method=lm) +
    labs(
      x = x_name,
      y = y_name
    ) + 
    theme_selcor()
  return(plot_scatter)
}

# Creates a violin plot for the given data and names
plot_violin <- function(df, x_var, y_var, x_name, y_name, show_p = TRUE, wrap_var = NULL) {
  
  # condition colors (fixed mapping, see CONDITION_COLORS). The palette used to
  # be built from unique(df$nb.selective), whose order depends on which
  # condition happens to come first in the data, so Figure 2 ended up with the
  # colors of Figure 1 swapped while both captions say yellow = random.
  color_palette <- CONDITION_COLORS
  
  # basic violin plot. One panel: the conditions are named on the x axis and
  # the legend would repeat them. Facets: the condition names collide under
  # narrow panels, so they go into a legend below the panels instead.
  plot_violin <- ggplot(df, aes(x = .data[[x_var]], y = .data[[y_var]], fill = .data[[x_var]])) + 
    geom_violin(alpha = 0.3, linewidth = FIG_BAR_LINEWIDTH) +
    geom_boxplot(width = 0.075, alpha = 0.6, linewidth = FIG_BAR_LINEWIDTH, outlier.size = 0.4) +
    labs(
      x = x_name,
      y = y_name,
      fill = FIG_LABELS$condition
    ) + 
    theme_selcor(legend_position = if (is.null(wrap_var)) "none" else "bottom") +
    scale_fill_manual(values = color_palette)   # only fill is mapped in this plot
  if (!is.null(wrap_var)) {
    plot_violin <- plot_violin +
      theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  }
  
  # p-value(s)
  if (show_p) {
    label_x <- ifelse(grepl("~", wrap_var, fixed = TRUE), 1.35, 1.175)
    plot_violin <- plot_violin + 
      stat_compare_means(aes(label = sprintf("p = %.2g", ..p..)), 
                         method = "wilcox.test", 
                         label.x = label_x, label.y = 103, vjust = 0, size = FIG_LABEL_SIZE) +
      # head room above 100 % for the p values, ticks unchanged
      scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0.02, 0.14)))
  }
  
  # facet wrap
  if (!is.null(wrap_var)) {
    plot_violin <- plot_violin + 
      facet_grid(as.formula(paste("~", wrap_var)))
  }
  
  return(plot_violin)
}

# Creates marginal effects plots for interaction effects of regression models
#   shade_from, shade_to: the shaded alpha region (exclusion_shade())
#   ci: "ggpredict" (its own intervals) or "draws": the central 95 % of the
#       curve over AME_B draws of the coefficients, as for the effects in pp
#       (predict_draws_ci(); Figure 3, A13). The curves are the same either way.
plot_marginal_effects <- function(model, pred, mod, mod_bins, labels,
                                  shade_from = NULL, shade_to = Inf, ci = "ggpredict") {

  # data preparations
  predicted_data <- ggpredict(
    model,
    terms = c(
      paste0(pred, " [all]"),   # use all values for predictor to ensure smooth plots
      paste0(mod, " [", paste(mod_bins, collapse = ","), "]")   # use custom bin
    )
  )
  if (ci == "draws") {
    grid <- data.frame(attr(predicted_data, "constant.values"))
    grid <- grid[rep(1, nrow(predicted_data)), , drop = FALSE]
    grid[[pred]] <- predicted_data$x
    grid[[mod]] <- as.numeric(as.character(predicted_data$group))
    band <- predict_draws_ci(model, grid)
    if (max(abs(band$fit - predicted_data$predicted)) > 1e-8) {
      stop("plot_marginal_effects: the draws' curve differs from ggpredict()'s", call. = FALSE)
    }
    predicted_data$conf.low  <- band$lo
    predicted_data$conf.high <- band$hi
  }

  # colour-blind safe sequential colours anchored on the moderator's values
  # (R/00_theme.R): gamma in plasma and N in viridis, the same value in the same
  # colour in every figure. (Before 27 Oct 2026 the colours came from a
  # `mod_group` index into eight viridis options, by rank within the figure.)
  values <- as.character(unique(predicted_data$group))
  colour_scale <- switch(mod,
    nb.gamma = scale_gamma(values, labels = sprintf("%.2f", as.numeric(values))),
    nb.N     = scale_n(values),
    stop("plot_marginal_effects: no palette for moderator ", mod, call. = FALSE))
  
  # plot
  p <- ggplot(predicted_data, aes(x = x, y = predicted, color = group))
  if (!is.null(shade_from)) {
    # above shade_from the connectivity exclusion removes many runs, so the
    # curves there rest on fewer, selected networks
    p <- p + exclusion_shade(shade_from, shade_to)
  }
  p <- p +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group), alpha = FIG_CI_ALPHA, color = NA) +
    geom_line(linewidth = FIG_LINEWIDTH) +
    scale_y_percent_of_proportion() +   # predictions are proportions; the axis reads in percent
    labs(
      x = labels[["x"]],
      y = labels[["y"]],
      color = labels[["color"]],
      fill = labels[["color"]]
    ) +
    theme_selcor() + theme_selcor_half() +   # always exported at half width
    colour_scale
  
  return(p)
}

# Two figures of the same quantity side by side: the main design as (a), the
# omega = 0 design as (b), one y range, one legend and the axis titles
# collected, as in plot_mechanism_h3(). Without `ylim` the y range is that of
# everything drawn in either panel (lines and ribbons), so nothing is clipped.
# `...`: further ggplot components for both panels (e.g. full-width labels).
plot_both_designs <- function(main, w0, ylim = NULL, ...) {
  if (is.null(ylim)) ylim <- range(plot_y_extent(main), plot_y_extent(w0))
  both <- list(coord_cartesian(ylim = ylim), ...)
  (main + ggtitle(DESIGN_TITLES[["main"]]) + both | w0 + ggtitle(DESIGN_TITLES[["w0"]]) + both) +
    plot_layout(axis_titles = "collect", guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    theme_selcor_panel_title()
}

# The finite y values a ggplot draws (y, ymin and ymax of every layer, after
# the scales have dropped what lies outside their limits)
plot_y_extent <- function(p) {
  layers <- suppressWarnings(ggplot_build(p)$data)
  y <- unlist(lapply(layers, function(l) unlist(l[intersect(c("y", "ymin", "ymax"), names(l))])))
  range(y[is.finite(y)])
}

# Export plots
export_plots <- function(plot, name, width, height, is_appendix = FALSE) {
  export_plot_print(plot, name, width, height, is_appendix)
  export_plot_presentation(plot, name, width, height, is_appendix)
  export_plot_web(plot, name, width, height, is_appendix)
}


## Numerical analyses ----
# Compares group1 with group2 (the callers pass selective first), with one
# test each and no pre-tests (A19, plan item 3; the Anderson-Darling and
# Bartlett pre-tests always chose Welch and Mann-Whitney at these sizes):
# - correlations (C1, is_correlation = TRUE): Welch's t on Fisher-z values,
#   Cohen's d on the same values with its 95 % interval (cohen_d_ci()).
#   desc_group1/2 describe the raw assortativity, desc_group1/2_z the z values,
#   so the text can say which scale a number is on.
# - outcomes (C2): Mann-Whitney (wilcox.test(), with its continuity
#   correction). U is group1's statistic: the (group1, group2) pairs in which
#   group1's value is larger, a tie counting 1/2. z comes from U
#   (mann_whitney_z()). Sign convention: z > 0 when group1 tends to be larger,
#   so for final size a negative z means smaller outbreaks under selective
#   contact reduction. r = z / sqrt(n) keeps that sign.
compare_groups <- function(group1, group2, is_correlation = FALSE) {
  desc_group1 <- get_descriptives(group1)
  desc_group2 <- get_descriptives(group2)
  if (is_correlation) {
    z1 <- fisher_r_to_z(group1)
    z2 <- fisher_r_to_z(group2)
    test <- t.test(z1, z2, var.equal = FALSE)
    d <- cohen_d(z1, z2)
    return(list(
      "desc_group1"           = desc_group1,
      "desc_group2"           = desc_group2,
      "desc_group1_z"         = get_descriptives(z1),   # Fisher-z scale
      "desc_group2_z"         = get_descriptives(z2),
      "test"                  = test,
      "method"                = test$method,
      "t"                     = test$statistic,
      "df"                    = test$parameter,
      "p-value"               = test$p.value,
      "effect size (cohen_d)" = d,                      # on the Fisher-z scale
      "cohen_d_ci"            = cohen_d_ci(d, length(z1), length(z2)),
      "effect size scale"     = "Fisher z"
    ))
  }
  test <- wilcox.test(group1, group2)
  z <- mann_whitney_z(group1, group2)
  N <- length(group1) + length(group2)
  list(
    "desc_group1"     = desc_group1,
    "desc_group2"     = desc_group2,
    "test"            = test,
    "method"          = test$method,
    "U"               = test$statistic,
    "Z"               = z,
    "p-value"         = test$p.value,
    "N"               = N,
    "effect size (r)" = z / sqrt(N)
  )
}

# z of the Mann-Whitney test from U = sum of x's ranks - n_x (n_x + 1) / 2:
# normal approximation with the tie-corrected variance and the continuity
# correction of wilcox.test(), so that 2 * pnorm(-|z|) is its p. (That holds
# where wilcox.test() uses the normal approximation, i.e. from 50 runs per
# group, always the case here; below that it computes an exact p.) Positive
# when x tends to be larger than y. (The earlier qnorm(p / 2) was negative
# whatever the direction, and 8 when p underflowed.) The counts are doubles:
# as integers, n1 * n2 and n * (n - 1) overflow above about 46,000 runs per
# group (A20, final data).
mann_whitney_z <- function(x, y) {
  n1 <- as.numeric(length(x)); n2 <- as.numeric(length(y)); n <- n1 + n2
  r <- rank(c(x, y))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  ties <- as.numeric(table(r))
  sigma <- sqrt(n1 * n2 / 12 * ((n + 1) - sum(ties^3 - ties) / (n * (n - 1))))
  dev <- u - n1 * n2 / 2
  (dev - sign(dev) * 0.5) / sigma
}

# 95 % interval of Cohen's d, large-sample normal approximation (Hedges and
# Olkin, 1985): se = sqrt((n1 + n2) / (n1 n2) + d^2 / (2 (n1 + n2))).
cohen_d_ci <- function(d, n1, n2, level = 0.95) {
  n1 <- as.numeric(n1); n2 <- as.numeric(n2)   # integer n1 * n2 overflows at the final batch sizes
  se <- sqrt((n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2)))
  d + c(lo = -1, hi = 1) * qnorm(1 - (1 - level) / 2) * se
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
  # N x omega (0.0014) would rank above N x d. This is an open question.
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


