# Model and plotting helpers with a `response` / `phase` argument
# (R/01_analysis.R, R/02_omega0.R, R/03_specification.R).
#   Rscript tests/test_helpers.R
# (1) On their defaults they reproduce the stored targets bit for bit (digest
#     of the serialized object, i.e. what targets hashes) -- for the targets
#     whose objects hold no function frames. Objects that store a frame
#     (fitted models via their formula, ggplots via plot_env) serialize
#     differently inside tar_make() than in a plain session even with
#     unchanged code; for those the authoritative check is the tar_meta()
#     comparison before / after the rebuild (in the Phase 3 analysis report;
#     internal, not in the repository).
# (2) Pointed at a copy of the outcome under another name, they give the same
#     numbers, so `response` really selects the outcome column.
source("tests/setup.R")
h <- function(x) digest::digest(x)

w0   <- tar_read(ss_data_w0_filtered) %>% as_proportion()
main <- tar_read(ss_data_filtered)    %>% as_proportion()
copy_outcome <- function(d) d %>% mutate(net.static.pct.rec = net.dynamic.pct.rec)
w0s <- copy_outcome(w0)


cat("\n## defaults reproduce the stored targets (digest)\n")
check("takeoff_test(w0) == test_takeoff_w0", h(takeoff_test(w0)) == h(tar_read(test_takeoff_w0)))
check("omega_zero_twopart(w0) == twopart_w0", h(omega_zero_twopart(w0)) == h(tar_read(twopart_w0)))
check("omega_twopart(main) == twopart_main", h(omega_twopart(main)) == h(tar_read(twopart_main)))
check("spline_df_check(main) == spline_df_main", h(spline_df_check(main)) == h(tar_read(spline_df_main)))
check("alpha_bins_by_gamma(main) == alpha_bins", h(alpha_bins_by_gamma(main)) == h(tar_read(alpha_bins)))
check("screen_s_interactions(w0) == screen_s_w0",
      h(screen_s_interactions(w0, W0_TERMS[!startsWith(W0_TERMS, "nb.isselective:")],   # base as in _targets.R (A20, 6b)
                              setdiff(S_CANDIDATES, "nb.isselective:nb.omega"))) == h(tar_read(screen_s_w0)))
check("tie_turnover(w0) == turnover_w0", h(tie_turnover(w0)) == h(tar_read(turnover_w0)))
rs_w0 <- tar_read(rs_data_w0_filtered)
check("homophily_at_outbreak_end(w0) reproduces test_c1_w0",
      h(compare_groups(homophily_at_outbreak_end(rs_w0, 1), homophily_at_outbreak_end(rs_w0, 0),
                       is_correlation = TRUE)) == h(tar_read(test_c1_w0)))
rm(rs_w0); invisible(gc())


cat("\n## as_proportion()\n")
raw <- tar_read(ss_data_w0_filtered)
check("dynamic-only data: identical to the previous as_proportion()",
      identical(as_proportion(raw), raw %>% mutate(net.dynamic.pct.rec = net.dynamic.pct.rec / 100)))
both <- data.frame(net.dynamic.pct.rec = c(50, 20), net.static.pct.rec = c(40, 10), delta.pct.rec = c(10, 10))
check("divides net.static.pct.rec when present, leaves delta in pp",
      identical(as_proportion(both), data.frame(net.dynamic.pct.rec = c(0.5, 0.2), net.static.pct.rec = c(0.4, 0.1),
                                                delta.pct.rec = c(10, 10))))
check("no outcome column: unchanged", identical(as_proportion(data.frame(x = 1)), data.frame(x = 1)))


cat("\n## response selects the outcome column\n")
same <- function(a, b) isTRUE(all.equal(a, b, check.attributes = FALSE))
check("fit_quasi()", same(coef(fit_quasi(W0_TERMS, w0)), coef(fit_quasi(W0_TERMS, w0s, "net.static.pct.rec"))))
check("fit_quasi() records the response in its formula",
      all.vars(formula(fit_quasi("nb.isselective", w0s, "net.static.pct.rec")))[1] == "net.static.pct.rec")
check("fit_quasi() frame holds terms/data/f only (what is stored with each model)",
      setequal(ls(environment(formula(fit_quasi("nb.isselective", w0s, "net.static.pct.rec")))),
               c("terms", "data", "f")))
check("fit_null()", same(deviance(fit_null(w0)), deviance(fit_null(w0s, "net.static.pct.rec"))))
a <- table_model(W0_TERMS, w0); b <- table_model(W0_TERMS, w0s, response = "net.static.pct.rec")
check("table_model(): coefficients, F-blocks, pseudo-R2",
      same(a$coefficients, b$coefficients) && same(a$blocks, b$blocks) && same(a$pseudo_r2, b$pseudo_r2))
check("twopart_s()", same(twopart_s(w0), twopart_s(w0s, response = "net.static.pct.rec")))
check("with_takeoff()", identical(with_takeoff(w0)$takeoff, with_takeoff(w0s, "net.static.pct.rec")$takeoff))
check("takeoff_test()", same(takeoff_test(w0), takeoff_test(w0s, "net.static.pct.rec")))
check("spline_df_check()", same(spline_df_check(w0, terms = W0_TERMS),
                                spline_df_check(w0s, terms = W0_TERMS, response = "net.static.pct.rec")))
check("screen_s_interactions()",
      same(screen_s_interactions(w0, STRATUM_TERMS, c("nb.isselective:nb.gamma", "nb.isselective:nb.N")),
           screen_s_interactions(w0s, STRATUM_TERMS, c("nb.isselective:nb.gamma", "nb.isselective:nb.N"),
                                 response = "net.static.pct.rec")))
check("alpha_bins_by_gamma()", same(alpha_bins_by_gamma(w0), alpha_bins_by_gamma(w0s, response = "net.static.pct.rec")))
ra <- regression_analyses(w0); rb <- regression_analyses(w0s, response = "net.static.pct.rec")
check("regression_analyses(): all eight models",
      all(mapply(function(x, y) same(coef(x), coef(y)), ra$models, rb$models)) && same(ra$pseudo_r2, rb$pseudo_r2))
check("regression_analyses() frame holds no helper variables",
      !any(c("y", "response") %in% ls(environment(formula(rb$models$model1)))))
rm(ra, rb); invisible(gc())


cat("\n## alpha_bins_by_gamma() with Phase 3 bands\n")
p3b <- alpha_bins_by_gamma(main %>% filter(nb.gamma < 0.2), gammas = seq(0.10, 0.175, 0.025), width = 0.025)
check("four 0.025-wide gamma bands, labelled to three decimals",
      identical(sort(unique(p3b$gamma_band)), c("0.100-0.125", "0.125-0.150", "0.150-0.175", "0.175-0.200")))
check("default bands keep their two-decimal labels",
      all(grepl("^0\\.[0-9]{2}-0\\.[0-9]{2}$", tar_read(alpha_bins)$gamma_band)))


cat("\n## phase-aware plots and end-of-outbreak homophily on a synthetic BOTH batch\n")
root <- file.path(tempfile("p3synth"), "split")
write_synth_split(root)
pre <- paste0(dirname(root), "/")
rs <- read_rs_data(paste0(pre, "round-summary-filtered.csv"), TRUE, root,
                   paste0(pre, "simulation-summary-filtered.csv"), structure = "both") %>% add_phase_time()
for (fn in c("plot_change_homophily", "plot_change_clustering")) {
  p <- get(fn)(rs, phase = "dynamic")
  check(sprintf("%s(phase = \"dynamic\") builds", fn), inherits(p, "ggplot") && !is.null(ggplot_build(p)))
  check(sprintf("%s: plot_env holds no `phase`", fn), !"phase" %in% ls(p$plot_env))
  check_error(sprintf("%s without a phase on BOTH data stops", fn), get(fn)(rs), "choose phase")
}
last_dyn <- rs %>% filter(phase == "dynamic", sim.stage == "active-epidemic", nb.isselective == 1) %>%
  group_by(sim.cnt) %>% filter(sim.round == max(sim.round)) %>% pull(net.assortativity.risk.perception)
check("homophily_at_outbreak_end(phase = \"dynamic\") takes the last active round of the dynamic arm",
      identical(homophily_at_outbreak_end(rs, 1, phase = "dynamic"), last_dyn))
last_sta <- rs %>% filter(phase == "static", sim.stage == "active-epidemic", nb.isselective == 0) %>%
  group_by(sim.cnt) %>% filter(sim.round == max(sim.round)) %>% pull(net.assortativity.risk.perception)
check("... and phase = \"static\" the last active round of the static arm",
      identical(homophily_at_outbreak_end(rs, 0, phase = "static"), last_sta))
check_error("homophily_at_outbreak_end() without a phase on BOTH data stops", homophily_at_outbreak_end(rs, 1))

unlink(dirname(root), recursive = TRUE)


cat("\n## plot_both_designs(): two designs side by side\n")
syn <- function(lo, hi) {
  d <- data.frame(x = rep(1:10, 2), g = rep(c("random", "selective"), each = 10))
  d$y <- seq(lo, hi, length.out = 20); d$ymin <- d$y - 0.1; d$ymax <- d$y + 0.1
  ggplot(d, aes(x, y, colour = g, fill = g)) + geom_ribbon(aes(ymin = ymin, ymax = ymax), colour = NA) +
    geom_line() + labs(x = "Time step", y = "Homophily", colour = "Contact selection", fill = "Contact selection") +
    theme_selcor()
}
pa <- syn(0.2, 0.9); pb <- syn(-0.05, 0.5)
check("plot_y_extent() spans lines and ribbons", isTRUE(all.equal(plot_y_extent(pa), c(0.1, 1.0))))
both <- plot_both_designs(pa, pb)
lims <- lapply(both$patches$plots, function(p) p$coordinates$limits$y)
lims[[2]] <- both$coordinates$limits$y   # the last panel is the patchwork itself
check("both panels share the y range of both data sets (no clipping)",
      all(vapply(lims, function(l) isTRUE(all.equal(l, c(-0.15, 1.0))), logical(1))))
check("panel titles: main design, then omega = 0",
      identical(c(both$patches$plots[[1]]$labels$title, both$labels$title), unname(DESIGN_TITLES)))
check("an explicit ylim is used as given", isTRUE(all.equal(plot_both_designs(pa, pb, c(0, 1))$coordinates$limits$y, c(0, 1))))
relab <- plot_both_designs(pa, pb, NULL, labs(x = "Preferred proportion of closed triads (α)"))
check("further components (`...`) reach both panels",
      identical(c(relab$patches$plots[[1]]$labels$x, relab$labels$x), rep("Preferred proportion of closed triads (α)", 2)))
grDevices::pdf(NULL)   # building the grob opens a device; without this Rscript leaves Rplots.pdf behind
g <- patchwork::patchworkGrob(both)
check("builds, with one collected legend", inherits(g, "gtable") && sum(grepl("guide-box", g$layout$name) &
        vapply(g$grobs, function(x) !inherits(x, "zeroGrob"), logical(1))) == 1)
invisible(grDevices::dev.off())
cb <- tryCatch(tar_read(plot_c1_both), error = function(e) NULL)
if (is.null(cb)) {
  cat("plot_c1_both not built -- skipped\n")
} else {
  y_both <- range(plot_y_extent(tar_read(plot_c1_1)), plot_y_extent(tar_read(plot_w0_c1_1)))
  check("plot_c1_both: the y range covers both designs' lines and ribbons",
        isTRUE(all.equal(cb$coordinates$limits$y, y_both)))
  check("plot_c3_alphagamma_both: y range 0-1 (0-100 %)",
        isTRUE(all.equal(tar_read(plot_c3_alphagamma_both)$coordinates$limits$y, c(0, 1))))
}
done()
