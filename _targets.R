# packages required to define the pipeline:
library(targets)
library(tarchetypes)

# additional packages
library(tidyverse)
library(nortest)
library(lme4)
library(ggeffects)
library(viridis)
library(ggpubr)
library(patchwork)
library(splines)


# tun the R scripts in the R/ folder
tar_source()

# scope (A27): the data deposit holds data/rerun/<batch>/ (main, w0, tie1,
# tie2), data/exploratory/<arm>/ (EX-A, EX-B, EX-P) and data/recording-check/.
# SELCOR_SCOPE=paper (the default) builds every target whose data are in the
# deposit, among them every file the manuscript uses; SELCOR_SCOPE=all also
# builds the checks on folders outside it: the bug check (data/bugcheck/,
# bugcheck2/), the cluster check (data/exploratory/exa80/), the robustness
# batch (data/robustness/), R5's earlier main design (data/) and the paired
# batch (data/rerun/paired/; A37: no longer in the deposit, the paper does not
# use it).
SELCOR_SCOPE <- Sys.getenv("SELCOR_SCOPE", "paper")
if (!SELCOR_SCOPE %in% c("paper", "all")) {
  stop("SELCOR_SCOPE must be \"paper\" or \"all\", not \"", SELCOR_SCOPE, "\"", call. = FALSE)
}
scope_all <- SELCOR_SCOPE == "all"
# The paired batch's own targets are in scope "all" only (A37). The targets it
# shares with the other batches take its parts only there: in their commands,
# !!if_paired(x) is x in "all" and NULL in "paper", and !!!paired_args(...) the
# arguments in "all" and none in "paper" (evaluated when the pipeline is
# defined), so their commands in "all" are those of before A37.
if_paired   <- function(x) if (scope_all) substitute(x)
paired_args <- function(...) if (scope_all) as.list(substitute(list(...)))[-1]
PRINT_PDFS_SCOPE <- if (scope_all) PRINT_PDFS else PRINT_PDFS[PRINT_PDFS$plot != "plot_alpha_bins_p3", ]


# target list when working with raw open data
list(
  
  # data wrangling ----
  ## simulation summary data ----
  # import complete simulation summary data
  tar_target(
    ss_data_complete,
    read_ss_data_complete()
  ),
  # import filtered simulation summary data
  tar_target(
    ss_data_filtered,
    read_ss_data_filtered()
  ),
  ## round summary data ----
  tar_target(
    rs_data_complete,
    read_rs_data_complete()
  ),
  tar_target(
    rs_data_filtered,
    read_rs_data_filtered()
  ),
  
  
  # numerical ----
  ## C1: difference of assortativity between selective and random contact reduction ----
  tar_target(
    test_c1,
    compare_groups(
      # group 1: risk perception homophily at last time step of epidemic within networks with selective contact reduction
      rs_data_filtered %>% 
        filter(nb.isselective == 1) %>% 
        filter(sim.stage == "active-epidemic") %>% 
        group_by(sim.cnt) %>% 
        filter(sim.round == max(sim.round)) %>%
        ungroup() %>%
        pull(net.assortativity.risk.perception),
      # group 2: risk perception homophily at last time step of epidemic within networks with random contact reduction
      rs_data_filtered %>% 
        filter(nb.isselective == 0) %>% 
        filter(sim.stage == "active-epidemic") %>% 
        group_by(sim.cnt) %>% 
        filter(sim.round == max(sim.round)) %>%
        ungroup() %>%
        pull(net.assortativity.risk.perception),
      # comparing two correlations
      is_correlation = TRUE
    )
  ),
  ## C2: difference of final outbreak size between selective and random contact reduction ----
  tar_target(
    test_c2,
    compare_groups(
      # group 1: final outbreak size of networks with selective contact reduction
      ss_data_filtered %>% 
        filter(nb.isselective == 1) %>% 
        pull(net.dynamic.pct.rec),
      # group 2: final outbreak size of networks with random contact reduction
      ss_data_filtered %>% 
        filter(nb.isselective == 0) %>% 
        pull(net.dynamic.pct.rec)
    )
  ),
  ## C3: effect of clustering and health behavior homophily on final outbreak size ----
  tar_target(
    test_c3,
    regression_analyses(
      ss_data_filtered %>%
        mutate(
          net.dynamic.pct.rec = net.dynamic.pct.rec/100
        )
    )
  ),
  
  
  # visualizations ----
  # Look, palettes and sizes: R/00_theme.R. Widths FIG_W_FULL (140 mm, included at
  # \textwidth) and FIG_W_HALF (68 mm, in a 0.49\textwidth subfigure); heights in mm via fig_px().
  ## C1: change of homophily and clustering over time between conditions ----
  tar_target(
    plot_c1_1,
    rs_data_filtered %>% plot_change_homophily()
  ),
  tar_target(
    export_plot_c1_1,
    plot_c1_1 %>% export_plots("c1_1_change_homophily", FIG_W_FULL, fig_px(65))
  ),
  tar_target(
    plot_c1_2,
    rs_data_filtered %>% plot_change_clustering()
  ),
  tar_target(
    export_plot_c1_2,
    plot_c1_2 %>% export_plots("c1_2_change_clustering", FIG_W_FULL, fig_px(65))
  ),
  ## C2: final oubtreak size by reduction type ----
  tar_target(
    plot_c2,
    ss_data_filtered %>% plot_violin(x_var    = "nb.selective",
                                     y_var    = "net.dynamic.pct.rec",
                                     x_name   = FIG_LABELS$condition,
                                     y_name   = FIG_LABELS$size,
                                     show_p   = FALSE) 
  ),
  tar_target(
    export_plot_c2,
    plot_c2 %>% export_plots("c2_final_size", FIG_W_FULL, fig_px(65))
  ),
  ## C3: marginal effects for regression analysis ----
  ### local vs. global information x network size ----
  tar_target(
    plot_c3_me_01,
    test_c3$models[["model7"]] %>% plot_marginal_effects(pred = "nb.d", 
                                                         mod = "nb.N",
                                                         mod_bins = seq(80, 480, 80),
                                                         labels = list("x" = FIG_LABELS$d_2l,
                                                                       "y" = FIG_LABELS$size,
                                                                       "color" = FIG_LABELS$N_short))
  ),
  tar_target(
    export_plot_c3_me_01,
    plot_c3_me_01 %>% export_plots("c3_me_01_dN", FIG_W_HALF, fig_px(55))
  ),
  ### local vs. global information x infectivity ----
  tar_target(
    plot_c3_me_02,
    test_c3$models[["model7"]] %>% plot_marginal_effects(pred = "nb.d", 
                                                         mod = "nb.gamma",
                                                         mod_bins = seq(0.1, 0.4, 0.05),
                                                         labels = list("x" = FIG_LABELS$d_2l,
                                                                       "y" = FIG_SIZE_PREDICTED_2L,
                                                                       "color" = FIG_LABELS$gamma_short))
  ),
  tar_target(
    export_plot_c3_me_02,
    plot_c3_me_02 %>% export_plots("c3_me_02_dgamma", FIG_W_HALF, fig_px(55))
  ),
  ### clustering x infectivity ----
  tar_target(
    plot_c3_me_03,
    test_c3$models[["model7"]] %>% plot_marginal_effects(pred = "nb.alpha",
                                                         shade_from = shade_of(shading, "main")[["from"]],
                                                         shade_to = shade_of(shading, "main")[["to"]],
                                                         ci = "draws",   # Figure 3 (A13)
                                                         mod = "nb.gamma",
                                                         mod_bins = seq(0.1, 0.4, 0.05),
                                                         labels = list("x" = FIG_LABELS$alpha_2l,
                                                                       "y" = FIG_SIZE_PREDICTED_2L,
                                                                       "color" = FIG_LABELS$gamma_short))
  ),
  tar_target(
    export_plot_c3_me_03,
    plot_c3_me_03 %>% export_plots("c3_me_03_alphagamma", FIG_W_HALF, fig_px(55))
  ),
  ### homophily x infectivity ----
  tar_target(
    plot_c3_me_04,
    test_c3$models[["model7"]] %>% plot_marginal_effects(pred = "nb.omega", 
                                                         mod = "nb.gamma",
                                                         mod_bins = seq(0.1, 0.4, 0.05),
                                                         labels = list("x" = FIG_LABELS$omega_2l,
                                                                       "y" = FIG_LABELS$size,
                                                                       "color" = FIG_LABELS$gamma_short))
  ),
  tar_target(
    export_plot_c3_me_04,
    plot_c3_me_04 %>% export_plots("c3_me_04_omegagamma", FIG_W_HALF, fig_px(55))
  ),
  
  ## A: descriptive statistics ----
  # nothing to see here, all done in 01_analysis.qmd
  
  ## B: effect of model network parameters on network properties ----
  ### B.1: effect of alpha on clustering ----
  tar_target(
    plot_app_b11,
    ss_data_filtered %>% plot_scatter(x_var  = "nb.alpha",
                                      y_var  = "net.clustering.pre.epidemic.av",
                                      x_name = FIG_LABELS$alpha_2l,
                                      y_name = FIG_LABELS$clustering_t9)
  ),
  tar_target(
    plot_app_b12,
    ss_data_complete %>% plot_scatter(x_var  = "nb.alpha",
                                      y_var  = "net.clustering.pre.epidemic.av",
                                      x_name = FIG_LABELS$alpha_2l,
                                      y_name = FIG_LABELS$clustering_t9)
  ),
  tar_target(
    export_plot_app_b11,
    plot_app_b11 %>% export_plots("b11_alpha_clustering_filtered", FIG_W_HALF, fig_px(55), is_appendix = TRUE)
  ),
  tar_target(
    export_plot_app_b12,
    plot_app_b12 %>% export_plots("b12_alpha_clustering_complete", FIG_W_HALF, fig_px(55), is_appendix = TRUE)
  ),
  ### B.2: effect of alpha on average path length ----
  tar_target(
    plot_app_b21,
    ss_data_filtered %>% plot_scatter(x_var  = "nb.alpha",
                                      y_var  = "net.pathlength.pre.epidemic.av",
                                      x_name = FIG_LABELS$alpha_2l,
                                      y_name = FIG_LABELS$pathlength_t9)
  ),
  tar_target(
    plot_app_b22,
    ss_data_complete %>% plot_scatter(x_var  = "nb.alpha",
                                      y_var  = "net.pathlength.pre.epidemic.av",
                                      x_name = FIG_LABELS$alpha_2l,
                                      y_name = FIG_LABELS$pathlength_t9)
  ),
  tar_target(
    export_plot_app_b21,
    plot_app_b21 %>% export_plots("b21_alpha_pathlength_filtered", FIG_W_HALF, fig_px(55), is_appendix = TRUE)
  ),
  tar_target(
    export_plot_app_b22,
    plot_app_b22 %>% export_plots("b22_alpha_pathlength_complete", FIG_W_HALF, fig_px(55), is_appendix = TRUE)
  ),
  ### B.3: effect of omega on homophily ----
  tar_target(
    plot_app_b31,
    ss_data_filtered %>% plot_scatter(x_var  = "nb.omega",
                                      y_var  = "net.assortativity.risk.perception.pre.epidemic",
                                      x_name = FIG_LABELS$omega_2l,
                                      y_name = FIG_LABELS$homophily_t9)
  ),
  tar_target(
    plot_app_b32,
    ss_data_complete %>% plot_scatter(x_var  = "nb.omega",
                                      y_var  = "net.assortativity.risk.perception.pre.epidemic",
                                      x_name = FIG_LABELS$omega_2l,
                                      y_name = FIG_LABELS$homophily_t9)
  ),
  tar_target(
    export_plot_app_b31,
    plot_app_b31 %>% export_plots("b31_omega_homophily_filtered", FIG_W_HALF, fig_px(55), is_appendix = TRUE)
  ),
  tar_target(
    export_plot_app_b32_omega_homophily_complete,
    plot_app_b32 %>% export_plots("b32_omega_homophily_complete", FIG_W_HALF, fig_px(55), is_appendix = TRUE)
  ),
  ## C: effect of model parameters on final outbreak size ----
  ### C.1: effect of network size on final outbreak size ----
  tar_target(
    plot_app_c10,
    ss_data_filtered %>% 
      mutate(
        nb.N.bin = cut(nb.N, 
                           breaks = seq(80, 480, length.out = 7), 
                           include.lowest = TRUE,
                           labels = c("N = 80",
                                      "N = 160",
                                      "N = 240",
                                      "N = 320",
                                      "N = 400",
                                      "N = 480"))
      ) %>% 
      plot_violin(x_var    = "nb.selective",
                                     y_var    = "net.dynamic.pct.rec",
                                     x_name   = FIG_LABELS$condition,
                                     y_name   = FIG_LABELS$size,
                                     wrap_var = "nb.N.bin")
  ),
  tar_target(
    export_plot_app_c10,
    plot_app_c10 %>% export_plots("c10_N_fos", FIG_W_FULL, fig_px(55), is_appendix = TRUE)
  ),
  ### C.2: effect of diseas parameters on final outbreak size ----
  #### C.2.1: effect of infectivity on final outbreak size ----
  tar_target(
    plot_app_c21,
    ss_data_filtered %>% 
      mutate(
        nb.gamma.bin = cut(nb.gamma, 
                           breaks = seq(0.1, 0.40, length.out = 7), 
                           include.lowest = TRUE,
                           labels = c("γ = 0.10–0.15",
                                      "γ = 0.15–0.20",
                                      "γ = 0.20–0.25",
                                      "γ = 0.25–0.30",
                                      "γ = 0.30–0.35",
                                      "γ = 0.35–0.40"))
      ) %>% 
      plot_violin(x_var    = "nb.selective",
                  y_var    = "net.dynamic.pct.rec",
                  x_name   = FIG_LABELS$condition,
                  y_name   = FIG_LABELS$size,
                  wrap_var = "nb.gamma.bin")
  ),
  tar_target(
    export_plot_app_c21,
    plot_app_c21 %>% export_plots("c21_gamma_fos", FIG_W_FULL, fig_px(55), is_appendix = TRUE)
  ),
  #### C.2.2: effect of disease severity on final outbreak size ----
  tar_target(
    plot_app_c22,
    ss_data_filtered %>% 
      mutate(
        nb.sigma.bin = cut(nb.sigma, 
                           breaks = seq(1, 3, length.out = 5), 
                           include.lowest = TRUE,
                           labels = c("σ = 1.0–1.5",
                                      "σ = 1.5–2.0",
                                      "σ = 2.0–2.5",
                                      "σ = 2.5–3.0"))
      ) %>% 
      plot_violin(x_var    = "nb.selective",
                  y_var    = "net.dynamic.pct.rec",
                  x_name   = FIG_LABELS$condition,
                  y_name   = FIG_LABELS$size,
                  wrap_var = "nb.sigma.bin")
  ),
  tar_target(
    export_plot_app_c22,
    plot_app_c22 %>% export_plots("c22_sigma_fos", FIG_W_FULL, fig_px(55), is_appendix = TRUE)
  ),
  #### C.2.3: combined effect of infectivity and disease severity on final outbreak size ----
  tar_target(
    plot_app_c23,
    ss_data_filtered %>% 
      mutate(
        nb.gamma.bin = cut(nb.gamma, 
                           breaks = seq(0.1, 0.40, length.out = 7), 
                           include.lowest = TRUE,
                           labels = c("γ = 0.10–0.15",
                                      "γ = 0.15–0.20",
                                      "γ = 0.20–0.25",
                                      "γ = 0.25–0.30",
                                      "γ = 0.30–0.35",
                                      "γ = 0.35–0.40")),
        nb.sigma.bin = cut(nb.sigma, 
                           breaks = seq(1, 3, length.out = 5), 
                           include.lowest = TRUE,
                           labels = c("σ = 1.0–1.5",
                                      "σ = 1.5–2.0",
                                      "σ = 2.0–2.5",
                                      "σ = 2.5–3.0"))
      ) %>% 
      plot_violin(x_var    = "nb.selective",
                  y_var    = "net.dynamic.pct.rec",
                  x_name   = FIG_LABELS$condition,
                  y_name   = FIG_LABELS$size,
                  wrap_var = "nb.gamma.bin ~ nb.sigma.bin")
  ),
  tar_target(
    export_plot_app_c23,
    # 160 mm: six rows, each taller than its rotated strip label ("γ = 0.10–0.15")
    plot_app_c23 %>% export_plots("c23_gamma_sigma_fos", FIG_W_FULL, fig_px(160), is_appendix = TRUE)
  ),
  ### C.3: effect of local vs. global information on final outbreak size ----
  tar_target(
    plot_app_c30,
    ss_data_filtered %>% 
      mutate(
        nb.d.bin = cut(nb.d, 
                       breaks = seq(0.0, 1.0, length.out = 6),
                       include.lowest = TRUE,
                       labels = c("d = 0.0–0.2",
                                  "d = 0.2–0.4",
                                  "d = 0.4–0.6",
                                  "d = 0.6–0.8",
                                  "d = 0.8–1.0")),
      ) %>% 
      plot_violin(x_var    = "nb.selective",
                  y_var    = "net.dynamic.pct.rec",
                  x_name   = FIG_LABELS$condition,
                  y_name   = FIG_LABELS$size,
                  wrap_var = "nb.d.bin")
  ),
  tar_target(
    export_plot_app_c30,
    plot_app_c30 %>% export_plots("c30_d_fos", FIG_W_FULL, fig_px(55), is_appendix = TRUE)
  ),
  ### C.4: effect of network model parameters on final outbreak size ----
  #### C.4.1.: effect of clustering on final outbreak size ----
  tar_target(
    plot_app_c41,
    ss_data_filtered %>% 
      mutate(
        nb.alpha.bin = cut(nb.alpha, 
                           breaks = seq(0.0, 1.0, length.out = 6),
                           include.lowest = TRUE,
                           labels = c("α = 0.0–0.2",
                                      "α = 0.2–0.4",
                                      "α = 0.4–0.6",
                                      "α = 0.6–0.8",
                                      "α = 0.8–1.0")),
      ) %>% 
      plot_violin(x_var    = "nb.selective",
                  y_var    = "net.dynamic.pct.rec",
                  x_name   = FIG_LABELS$condition,
                  y_name   = FIG_LABELS$size,
                  wrap_var = "nb.alpha.bin")
  ),
  tar_target(
    export_plot_app_c41,
    plot_app_c41 %>% export_plots("c41_alpha_fos", FIG_W_FULL, fig_px(55), is_appendix = TRUE)
  ),
  #### C.4.2.: effect of homophily on final outbreak size ----
  tar_target(
    plot_app_c42,
    ss_data_filtered %>% 
      mutate(
        nb.omega.bin = cut(nb.omega, 
                           breaks = seq(0.0, 1.0, length.out = 6),
                           include.lowest = TRUE,
                           labels = c("ω = 0.0–0.2",
                                      "ω = 0.2–0.4",
                                      "ω = 0.4–0.6",
                                      "ω = 0.6–0.8",
                                      "ω = 0.8–1.0")),
      ) %>% 
      plot_violin(x_var    = "nb.selective",
                  y_var    = "net.dynamic.pct.rec",
                  x_name   = FIG_LABELS$condition,
                  y_name   = FIG_LABELS$size,
                  wrap_var = "nb.omega.bin")
  ),
  tar_target(
    export_plot_app_c42,
    plot_app_c42 %>% export_plots("c42_omega_fos", FIG_W_FULL, fig_px(55), is_appendix = TRUE)
  ),
  #### C.4.3.: combined effect of clustering and homophily on final outbreak size ----
  tar_target(
    plot_app_c43,
    ss_data_filtered %>% 
      mutate(
        nb.alpha.bin = cut(nb.alpha, 
                           breaks = seq(0.0, 1.0, length.out = 6),
                           include.lowest = TRUE,
                           labels = c("α = 0.0–0.2",
                                      "α = 0.2–0.4",
                                      "α = 0.4–0.6",
                                      "α = 0.6–0.8",
                                      "α = 0.8–1.0")),
        nb.omega.bin = cut(nb.omega, 
                           breaks = seq(0.0, 1.0, length.out = 6),
                           include.lowest = TRUE,
                           labels = c("ω = 0.0–0.2",
                                      "ω = 0.2–0.4",
                                      "ω = 0.4–0.6",
                                      "ω = 0.6–0.8",
                                      "ω = 0.8–1.0")),
      ) %>% 
      plot_violin(x_var    = "nb.selective",
                  y_var    = "net.dynamic.pct.rec",
                  x_name   = FIG_LABELS$condition,
                  y_name   = FIG_LABELS$size,
                  wrap_var = "nb.omega.bin ~ nb.alpha.bin")
  ),
  tar_target(
    export_plot_app_c43,
    plot_app_c43 %>% export_plots("c43_alpha_omega_fos", FIG_W_FULL, fig_px(140), is_appendix = TRUE)
  ),
  
  
  # omega = 0 design (Run B) ----
  # Registered as design "w0" in R/00_data-wrangling.R: reads from
  # data/runB/merged, caches its own merge under data/runB/.
  tar_target(
    ss_data_w0_filtered,
    read_ss_data_design("w0", TRUE)
  ),
  tar_target(
    ss_data_w0_complete,
    read_ss_data_design("w0", FALSE)
  ),
  tar_target(
    rs_data_w0_filtered,
    read_rs_data_design("w0", TRUE)
  ),

  ## C1 without pre-existing homophily: is homophily generated at all? ----
  tar_target(
    test_c1_w0,
    compare_groups(
      homophily_at_outbreak_end(rs_data_w0_filtered, 1),
      homophily_at_outbreak_end(rs_data_w0_filtered, 0),
      is_correlation = TRUE
    )
  ),
  ## C2 without pre-existing homophily: does it reduce outbreak size? ----
  tar_target(
    test_c2_w0,
    compare_groups(
      ss_data_w0_filtered %>% filter(nb.isselective == 1) %>% pull(net.dynamic.pct.rec),
      ss_data_w0_filtered %>% filter(nb.isselective == 0) %>% pull(net.dynamic.pct.rec)
    )
  ),
  ## Regression with the omega terms dropped ----
  tar_target(
    test_c3_w0,
    regression_analyses_no_omega(
      ss_data_w0_filtered %>%
        mutate(
          net.dynamic.pct.rec = net.dynamic.pct.rec/100
        )
    )
  ),
  ## Control: the main design under the same reduced specification ----
  tar_target(
    test_c3_main_reduced,
    regression_main_reduced(
      ss_data_filtered %>%
        mutate(
          net.dynamic.pct.rec = net.dynamic.pct.rec/100
        )
    )
  ),

  ## figures ----
  tar_target(
    plot_w0_c1_1,
    rs_data_w0_filtered %>% plot_change_homophily()
  ),
  tar_target(
    export_plot_w0_c1_1,
    plot_w0_c1_1 %>% export_plots("w0_c1_1_change_homophily", FIG_W_FULL, fig_px(65))
  ),
  tar_target(
    plot_w0_c2,
    ss_data_w0_filtered %>% plot_violin(x_var    = "nb.selective",
                                        y_var    = "net.dynamic.pct.rec",
                                        x_name   = FIG_LABELS$condition,
                                        y_name   = FIG_LABELS$size,
                                        show_p   = FALSE)
  ),
  tar_target(
    export_plot_w0_c2,
    plot_w0_c2 %>% export_plots("w0_c2_final_size", FIG_W_FULL, fig_px(65))
  ),
  tar_target(
    plot_w0_c3_me_03,
    test_c3_w0$models[["model2"]] %>% plot_marginal_effects(pred = "nb.alpha",
                                                            shade_from = shade_of(shading, "w0")[["from"]],
                                                            shade_to = shade_of(shading, "w0")[["to"]],
                                                            ci = "draws",   # Figure 3 (A13)
                                                            mod = "nb.gamma",
                                                            mod_bins = seq(0.1, 0.4, 0.05),
                                                            labels = list("x" = FIG_LABELS$alpha_2l,
                                                                          "y" = FIG_SIZE_PREDICTED_2L,
                                                                          "color" = FIG_LABELS$gamma_short))
  ),
  tar_target(
    export_plot_w0_c3_me_03,
    plot_w0_c3_me_03 %>% export_plots("w0_c3_me_03_alphagamma", FIG_W_HALF, fig_px(55))
  ),

  ## both designs side by side (manuscript; the single figures stay for the supplement) ----
  tar_target(
    plot_c1_both,
    plot_both_designs(plot_c1_1, plot_w0_c1_1)
  ),
  tar_target(
    export_plot_c1_both,
    plot_c1_both %>% export_plots("c1_3_change_homophily_both", FIG_W_FULL, fig_px(62))
  ),
  tar_target(
    plot_c3_alphagamma_both,
    plot_both_designs(plot_c3_me_03, plot_w0_c3_me_03, ylim = c(0, 1),   # proportions: 0-100 %
                      labs(x = FIG_LABELS$alpha))   # the x title spans both panels: one line
  ),
  tar_target(
    export_plot_c3_alphagamma_both,
    plot_c3_alphagamma_both %>% export_plots("c3_alphagamma_both", FIG_W_FULL, fig_px(60))
  ),


  # specification checks and the analyses behind conjectures 2 and 3 ----
  # see R/03_specification.R
  tar_target(
    screen_s_main,
    screen_s_interactions(ss_data_filtered %>% as_proportion(),
                          MAIN_TERMS[!startsWith(MAIN_TERMS, "nb.isselective:")],
                          S_CANDIDATES)
  ),
  tar_target(
    screen_s_w0,
    screen_s_interactions(ss_data_w0_filtered %>% as_proportion(),
                          W0_TERMS[!startsWith(W0_TERMS, "nb.isselective:")],
                          setdiff(S_CANDIDATES, "nb.isselective:nb.omega"))
  ),
  tar_target(
    gradient_main,
    omega_gradient(ss_data_filtered %>% as_proportion())
  ),
  tar_target(
    gradient_endpoint_w0,
    omega_zero_endpoint(ss_data_w0_filtered %>% as_proportion())
  ),
  tar_target(
    exclusion_by_omega,
    exclusion_balance(ss_data_complete, "nb.omega", OMEGA_BANDS, OMEGA_BAND_LABELS)
  ),
  # every batch in alpha bins of 0.1 (A11); the 0.2-wide bands of Table S4 are
  # exclusion_pool(exclusion_by_alpha, "main")
  tar_target(
    exclusion_by_alpha,
    exclusion_alpha_bins(list(main = ss_data_complete, w0 = ss_data_w0_complete,
                              !!!paired_args(paired = ss_data_p3_complete),
                              tie1 = mech_m1$runs, tie2 = mech_m2$runs))
  ),
  # connected runs above the last alpha bin of Figures S11 and 4 (alpha > 0.9;
  # Figure 4, the paired batch's, in scope "all" only)
  tar_target(
    alpha_above_09,
    rbind(alpha_above_last_bin(ss_data_filtered, seq(0.10, 0.35, 0.05), 0.05, "Figure S11"),
          !!!paired_args(alpha_above_last_bin(ss_data_p3_filtered, P3_GAMMAS, P3_GAMMA_W, "Figure 4")))
  ),
  # where the alpha bins end, per batch (alpha_bin_end(), option b of 2 Nov),
  # and the shaded region of every shaded figure: Figures 3, 4, S11 and the
  # mechanism figures (shading_bounds(), rule of 1 Nov; to the panel edge)
  tar_target(
    alpha_ends,
    unlist(lapply(Filter(Negate(is.null), list(main = ss_data_complete, w0 = ss_data_w0_complete,
                                               !!!paired_args(paired = ss_data_p3_complete))),
                  function(d) alpha_bin_end(d$nb.alpha)))
  ),
  tar_target(shading, shading_bounds(exclusion_by_alpha, alpha_ends)),
  tar_target(exclusion_csv, write_exclusion_csv(exclusion_by_alpha, "reports/exclusion_by_alpha.csv"),
             format = "file"),
  tar_target(exclusion_macros,
             write_exclusion_macros(exclusion_by_alpha, alpha_above_09, shading, "reports/exclusion_macros.tex"),
             format = "file"),
  tar_target(exclusion_table, write_exclusion_table(exclusion_by_alpha, "reports/exclusion_by_alpha_table.tex"),
             format = "file"),
  tar_target(
    s_by_alpha,
    alpha_stratified_s(ss_data_filtered %>% as_proportion(), ss_data_complete)
  ),
  # refit of Model 2 below the shading boundary (D5; was alpha < 0.5, s_alpha_below_05)
  tar_target(
    s_alpha_below_cut,
    s_alpha_restricted(ss_data_filtered %>% as_proportion(), cut = shade_of(shading, "main")[["from"]])
  ),
  tar_target(
    alpha_bins,
    alpha_bins_by_gamma(ss_data_filtered %>% as_proportion(), alpha_end = alpha_ends[["main"]])
  ),
  tar_target(
    plot_c2_omega_gradient,
    plot_omega_gradient(gradient_main, gradient_endpoint_w0)
  ),
  tar_target(
    export_plot_c2_omega_gradient,
    plot_c2_omega_gradient %>% export_plots("c2_2_omega_gradient", FIG_W_FULL, fig_px(65))
  ),
  tar_target(
    plot_app_alpha_bins,
    plot_alpha_bins_by_gamma(alpha_bins, shade = shade_of(shading, "main"))
  ),
  # Q1 option B: the structural screen (rule fixed 30 Oct), reported on every
  # data set; the specifications use it only with structural_terms = "screen"
  tar_target(structural_screen_main, structural_screen(ss_data_filtered %>% as_proportion())),
  tar_target(structural_screen_csv, write_structural_screen(structural_screen_main, STRUCTURAL_SCREEN_FILE),
             format = "file"),
  tar_target(check_structural, check_structural_terms(structural_screen_main)),
  tar_target(
    export_plot_app_alpha_bins,
    plot_app_alpha_bins %>% export_plots("b51_alpha_bins_by_gamma", FIG_W_FULL, fig_px(65), is_appendix = TRUE)
  ),

  # two-part decomposition of the s effect (added 8 Oct 2026) ----
  # take-off (final size > 10 %) vs. size given take-off; see R/03_specification.R
  tar_target(
    twopart_main,
    omega_twopart(ss_data_filtered %>% as_proportion())
  ),
  tar_target(
    twopart_w0,
    omega_zero_twopart(ss_data_w0_filtered %>% as_proportion())
  ),
  tar_target(
    test_takeoff_w0,
    takeoff_test(ss_data_w0_filtered %>% as_proportion())
  ),
  tar_target(
    test_takeoff_main,
    takeoff_test(ss_data_filtered %>% as_proportion())
  ),
  tar_target(
    plot_c2_twopart,
    plot_twopart(twopart_main, twopart_w0)
  ),
  tar_target(
    export_plot_c2_twopart,
    plot_c2_twopart %>% export_plots("c2_3_twopart", FIG_W_FULL, fig_px(65))
  ),
  # tie turnover during the outbreak, omega = 0 design (Discussion, mechanism paragraph)
  tar_target(
    turnover_w0,
    tie_turnover(ss_data_w0_filtered %>% as_proportion())
  ),
  # why ns(df = 4): fit at df = 3..6
  tar_target(
    spline_df_main,
    spline_df_check(ss_data_filtered %>% as_proportion())
  ),
  # screening record as appendix tables
  tar_target(
    screen_table_main,
    screen_table(screen_s_main)
  ),
  tar_target(
    screen_table_w0,
    screen_table(screen_s_w0)
  ),
  # spec checks for three numbers printed from unscripted computations (A7b, 27 Oct)
  tar_target(w0_pre_homophily, pre_homophily_by_s(ss_data_w0_filtered)),
  tar_target(s_alpha_spec_check, s_alpha_linear_check(ss_data_filtered %>% as_proportion())),
  tar_target(takeoff_by_design, takeoff_by_design_table(ss_data_filtered, ss_data_w0_filtered)),
  tar_target(
    spec_checks_csv,
    write_spec_checks(list(w0_pre_homophily, s_alpha_spec_check, takeoff_by_design), "reports/spec_checks.csv"),
    format = "file"
  ),

  # pipeline for the final batches (A19: analysis plan items 6-10) ----
  # data checks of plan A11 (R/13_checks_precision.R): stops the pipeline when
  # one fails. targets no longer honours priorities, so on new data run
  # tar_make(names = data_check_results) first, before any result target.
  tar_target(
    data_check_results,
    data_checks(batches = list(main = ss_data_complete, w0 = ss_data_w0_complete,
                               !!!paired_args(paired = ss_data_p3_complete),
                               tie1 = mech_m1$runs, tie2 = mech_m2$runs),
                rs_list = list(main = rs_data_filtered, w0 = rs_data_w0_filtered,
                               !!!paired_args(paired = rs_data_p3_filtered)),
                mech = list(tie1 = mech_m1, tie2 = mech_m2),
                !!!paired_args(paired_start = check_paired_start_p3, frozen = check_p3),
                check2 = list(tie1 = mech_check2_m1, tie2 = mech_check2_m2), check3 = mech_check3)
  ),
  tar_target(data_checks_csv, write_data_checks(data_check_results, "reports/data_checks.csv"), format = "file"),
  # burn-in descriptive (plan A11, C8): change from round 25 to round 30
  tar_target(burn_in_changes,
             burn_in_change(list(main = rs_data_filtered, w0 = rs_data_w0_filtered,
                                 !!!paired_args(paired = rs_data_p3_filtered)))),
  tar_target(burn_in_change_csv, write_burn_in_change(burn_in_changes, "reports/burn_in_change.csv"), format = "file"),
  # take-off at 5 % and 20 % (plan A5, D4), with the 10 % AMEs for comparison
  tar_target(takeoff_sensitivity_pp,
             takeoff_sensitivity(ss_data_filtered %>% as_proportion(), ss_data_w0_filtered %>% as_proportion(),
                                 ame_pp_main, ame_pp_omega0)),
  tar_target(takeoff_sensitivity_csv, write_takeoff_sensitivity(takeoff_sensitivity_pp, "reports/takeoff_sensitivity.csv"),
             format = "file"),
  # precision of every reported interval (plan D6)
  tar_target(precision,
             precision_table(ame_pp_table, !!if_paired(paired_p3), test_takeoff_w0,
                             test_c1, test_c1_w0, mech_h1, mech_h3)),
  tar_target(precision_csv, write_precision_csv(precision, "reports/precision.csv"), format = "file"),
  tar_target(precision_macros, write_precision_macros(precision, "reports/precision_macros.tex"), format = "file"),
  tar_target(precision_table_tex, write_precision_table(precision, "reports/precision_table.tex"), format = "file"),
  # run counts for the text (plan, "Batch sizes and run counts in the text")
  tar_target(batch_macros,
             write_batch_macros(list(main = ss_data_complete, w0 = ss_data_w0_complete,
                                     !!!paired_args(paired = ss_data_p3_complete),
                                     tie1 = mech_m1$runs, tie2 = mech_m2$runs),
                                ss_data_filtered, gradient_main, s_alpha_below_cut, "reports/batch_macros.tex"),
             format = "file"),

  # supplement tables as pipeline outputs (A21; R/14_tables.R): the rows between
  # \midrule and \bottomrule, \input by APP_B_additional-results.tex
  tar_target(descriptives_main, descriptive_stats(ss_data_filtered)),
  tar_target(descriptives_table, write_descriptives_table(descriptives_main, "reports/descriptives_table.tex"),
             format = "file"),
  tar_target(regression_main_table,
             write_regression_table(test_c3, MAIN_TERMS, "main-analyzed", "regression_main_table",
                                    "Rows of tab:regression-main: Models 1 and 2 of test_c3 (main design).",
                                    "reports/regression_main_table.tex"),
             format = "file"),
  tar_target(regression_w0_table,
             write_regression_table(test_c3_w0, W0_TERMS, "w0-analyzed", "regression_w0_table",
                                    "Rows of tab:regression-omega0: Models 1 and 2 of test_c3_w0 (omega = 0 design).",
                                    "reports/regression_w0_table.tex"),
             format = "file"),
  # exclusion gap selective - random within the bands of alpha of Table s-by-alpha
  tar_target(exclusion_by_alpha_band, exclusion_balance(ss_data_complete, "nb.alpha", ALPHA_BANDS, ALPHA_BAND_LABELS)),
  tar_target(regression_notes,
             write_regression_notes(test_c3, test_c3_w0, exclusion_by_alpha_band, "reports/regression_notes.tex"),
             format = "file"),
  tar_target(s_by_alpha_table, write_s_by_alpha_table(s_by_alpha, "reports/s_by_alpha_table.tex"), format = "file"),
  tar_target(screen_s_table, write_screen_s_table(screen_s_main, screen_s_w0, "reports/screen_s_table.tex"),
             format = "file"),
  tar_target(screen_structural_table,
             write_screen_structural_table(structural_screen_main, "reports/screen_structural_table.tex"),
             format = "file"),

  # statistics in the text as pipeline macros (A22; R/15_stats_macros.R): small
  # targets for the statistics no target held, then \stat{key} and its map
  tar_target(alpha_peaks_main, alpha_peaks(test_c3$models$model7)),
  tar_target(alpha_peaks_w0, alpha_peaks(test_c3_w0$models$model2)),
  tar_target(r2_variants_main, r2_variants(ss_data_filtered %>% as_proportion(), test_c3$table_model2$pseudo_r2)),
  tar_target(pre_homophily_main, pre_homophily_summary(ss_data_filtered)),
  tar_target(pre_homophily_w0, pre_homophily_summary(ss_data_w0_filtered)),
  tar_target(pre_homophily_w0_diff, pre_homophily_difference(ss_data_w0_filtered)),
  tar_target(pre_homophily_w0_by_n, pre_homophily_by_n(ss_data_w0_filtered)),
  tar_target(size_by_design, final_size_by_design(ss_data_filtered, ss_data_w0_filtered)),
  tar_target(ame_pp_d_ends, ame_d_ends(test_c3, test_c3_w0)),
  tar_target(burn_in_max_cells, burn_in_max(burn_in_changes)),
  tar_target(turnover_by_design, rbind(turnover_difference(ss_data_w0_filtered, "omega0"),
                                       turnover_difference(ss_data_filtered, "main"))),
  tar_target(stats_values,
             stats_table(list(
               test_c1 = test_c1, test_c1_w0 = test_c1_w0, test_c2 = test_c2, test_c2_w0 = test_c2_w0,
               test_c3 = test_c3, test_c3_w0 = test_c3_w0, test_c3_main_reduced = test_c3_main_reduced,
               s_alpha_below_cut = s_alpha_below_cut, alpha_peaks_main = alpha_peaks_main,
               alpha_peaks_w0 = alpha_peaks_w0, r2_variants_main = r2_variants_main,
               pre_homophily_main = pre_homophily_main, pre_homophily_w0 = pre_homophily_w0,
               pre_homophily_w0_diff = pre_homophily_w0_diff, w0_pre_homophily = w0_pre_homophily,
               test_takeoff_w0 = test_takeoff_w0, twopart_w0 = twopart_w0, turnover_w0 = turnover_w0,
               !!!paired_args(paired_p3 = paired_p3, alpha_bins_p3 = alpha_bins_p3), spline_df_main = spline_df_main,
               descriptives_main = descriptives_main, size_by_design = size_by_design,
               takeoff_by_design = takeoff_by_design, takeoff_sensitivity_pp = takeoff_sensitivity_pp,
               !!!paired_args(placebo_p3 = placebo_p3, omega_gradient_p3 = omega_gradient_p3, model_p3 = model_p3),
               mech_check3 = mech_check3, mech_h1 = mech_h1, ame_pp_d_ends = ame_pp_d_ends,
               burn_in_max_cells = burn_in_max_cells, turnover_by_design = turnover_by_design,
               pre_homophily_w0_by_n = pre_homophily_w0_by_n, recording_check = recording_check,
               hg_vs_omega_pooled = hg_vs_omega_pooled, hg_vs_omega_bins = hg_vs_omega_bins,
               premise_levels_hg = premise_levels_hg))),
  tar_target(stats_macros, write_stats_macros(stats_values, "reports/stats_macros.tex"), format = "file"),

  # figures as vector PDF with the manuscript's labels (A23; R/16_print_pdf.R):
  # from the cached plot targets, relabelled at export; the PNG exports stay
  # (PRINT_PDFS_SCOPE: in scope "paper" without the paired batch's figure, A37)
  lapply(seq_len(nrow(PRINT_PDFS_SCOPE)), function(i) {
    r <- PRINT_PDFS_SCOPE[i, ]
    tar_target_raw(r$target, str2lang(sprintf('export_print_pdf(%s, "%s", fig_px(%d), fig_px(%d), %s, %s, %s)', r$plot,
                                              r$name, r$width_mm, r$height_mm, r$appendix, r$raster,
                                              if (is.na(r$p_top)) "NA" else r$p_top)), format = "file")
  }),
  tar_target_raw("print_pdf_checks", str2lang(sprintf(
    paste('{ export_plot_mech_h3_pdf; export_plot_mech_routes_pdf; do.call(rbind, lapply(c(%s, "plots/print/mech_h3_new_ties.pdf",',
          '"plots/print/mech_routes_hg.pdf"), pdf_check)) }'),
    paste(PRINT_PDFS_SCOPE$target, collapse = ", ")))),
  tar_target_raw("print_label_changes_tab", str2lang(sprintf("print_label_changes(list(%s), setNames(PRINT_PDFS$p_top, PRINT_PDFS$name))",
    paste(sprintf("%s = %s", PRINT_PDFS_SCOPE$name, PRINT_PDFS_SCOPE$plot), collapse = ", ")))),
  tar_target(print_pdfs_csv, write_print_pdfs(print_pdf_checks, print_label_changes_tab, "reports/print_pdfs.csv"),
             format = "file"),
  tar_target(stats_macros_map, write_stats_map(stats_values, "reports/stats_macros_map.csv"), format = "file"),


  # Phase 3 design (BOTH) ----
  # Each run's outbreak on the frozen network (static arm) and, from the same
  # index case, on the adapting network (dynamic arm); see R/04_phase3.R.
  # Registered as design "p3" (data/phase3/split). Until data are unpacked
  # there, the read targets return NULL and everything below is skipped; the
  # analyses that need the full batch also skip below P3_MIN_N runs.
  # Scope "all": the paired batch (data/rerun/paired/) is not in the data
  # deposit, and the paper and the supplement do not use it (A37).
  # manifest of data/phase3: checked on every run, so unpacking data triggers the reads
  if (scope_all) list(
  tar_target(
    manifest_p3,
    design_manifest("p3"),
    cue = tar_cue(mode = "always")
  ),
  tar_target(
    check_layout_p3,
    check_layout("p3", manifest_p3)
  ),
  tar_target(
    ss_data_p3_filtered,
    read_ss_data_p3(TRUE, manifest_p3)
  ),
  tar_target(
    ss_data_p3_complete,
    read_ss_data_p3(FALSE, manifest_p3)
  ),
  tar_target(
    rs_data_p3_filtered,
    read_rs_data_p3(manifest_p3)
  ),
  # the re-run's paired batch: both arms start from the identical network in every pair
  tar_target(check_paired_start_p3, check_paired_start(ss_data_p3_complete)),
  ## the three the Phase 3 subsection depends on ----
  tar_target(
    paired_p3,
    paired_comparison(ss_data_p3_filtered)
  ),
  tar_target(
    placebo_p3,
    placebo_static_arm(ss_data_p3_filtered)
  ),
  tar_target(
    alpha_bins_p3,
    alpha_bins_both_arms(ss_data_p3_filtered, alpha_ends[["paired"]])
  ),
  tar_target(
    plot_alpha_bins_p3,
    plot_alpha_bins_both_arms(alpha_bins_p3, shade_of(shading, "paired"))
  ),
  tar_target(
    export_plot_alpha_bins_p3,
    plot_alpha_bins_p3 %>% export_plots_if("p3_b51_alpha_bins_by_gamma", FIG_W_FULL, fig_px(62))
  ),
  ## further analyses ----
  tar_target(
    model_p3,
    model_both_arms(ss_data_p3_filtered)
  ),
  tar_target(
    omega_gradient_p3,
    omega_gradient_both_arms(ss_data_p3_filtered)
  ),
  tar_target(
    twopart_p3,
    twopart_both_arms(ss_data_p3_filtered)
  ),
  tar_target(
    check_p3,
    check_static_frozen(rs_data_p3_filtered)
  ),
  tar_target(
    plot_c1_p3,
    plot_homophily_dynamic_arm(rs_data_p3_filtered)
  ),
  tar_target(
    export_plot_c1_p3,
    plot_c1_p3 %>% export_plots_if("p3_c1_1_change_homophily", FIG_W_FULL, fig_px(65))
  )
  ),


  # Mechanism runs M1 / M2 (tie-level tests of H1 seeding, H2 path redundancy) ----
  # See R/05_mechanism.R and reports/memo/mechanism_run_brief.md. Data location:
  # MECHANISM_DATA_ROOT in R/00_data-wrangling.R (development data until task 3c).
  tar_target(manifest_m1, design_manifest("m1"), cue = tar_cue(mode = "always")),
  tar_target(manifest_m2, design_manifest("m2"), cue = tar_cue(mode = "always")),
  tar_target(mech_m1, read_mechanism("m1", manifest_m1)),
  tar_target(mech_m2, read_mechanism("m2", manifest_m2)),
  ## check 2 (logs complete, run by run) and check 3 (outcomes vs Run A / Run B at the same N)
  tar_target(mech_check2_m1, mechanism_check2(mech_m1)),
  tar_target(mech_check2_m2, mechanism_check2(mech_m2)),
  ## recording check on the final build (A26; R/17_recording_check.R): the tie-level record
  ## does not change the outbreaks (KS on vs off by condition), and it is complete (check 2)
  tar_target(manifest_recording_check, recording_check_manifest(), cue = tar_cue(mode = "always")),
  tar_target(recording_check, recording_check_run(manifest_recording_check)),
  tar_target(
    mech_check3,
    mechanism_check3_holm(rbind(
      mechanism_check3(mech_m1, ss_data_filtered, "Run A (gamma 0.1-0.2)", gamma_range = c(0.1, 0.2)),
      mechanism_check3(mech_m2, ss_data_w0_filtered, "Run B")))
  ),
  # check 3 diagnostic (21 Oct): batch difference adjusted for the sampled parameters
  tar_target(
    mech_check3_adjusted,
    dplyr::bind_rows(
      mechanism_check3_adjusted(mech_m1, ss_data_filtered, "Run A (gamma 0.1-0.2)",
                                covariates = c("nb.gamma", "nb.alpha", "nb.omega"), gamma_range = c(0.1, 0.2)),
      mechanism_check3_adjusted(mech_m2, ss_data_w0_filtered, "Run B", covariates = "nb.gamma"))
  ),
  ## hypotheses
  tar_target(mech_h1, mechanism_h1(mech_m2)),
  tar_target(mech_h2, mechanism_h2(mech_m1)),
  tar_target(plot_mech_h1, plot_mechanism_h1(mech_h1)),
  tar_target(plot_mech_h2, plot_mechanism_h2(mech_h2, shade_of(shading, "tie1"))),
  # same size as Figure 9 (p3_b51_alpha_bins_by_gamma), set at 0.8\textwidth in the manuscript
  tar_target(export_plot_mech_h1, plot_mech_h1 %>% export_plots_if("mech_h1_seeding", FIG_W_FULL, fig_px(62))),
  tar_target(export_plot_mech_h2, plot_mech_h2 %>% export_plots_if("mech_h2_protective_cuts", FIG_W_FULL, fig_px(62))),
  ## H3 new ties (A6, 26 Oct): criteria fixed in deck_src/H3_new_ties_criteria.md; see R/05_mechanism.R
  tar_target(mech_h3_tx, read_mechanism_h3("m1", manifest_m1)),
  tar_target(mech_h3, mechanism_h3(mech_m1, mech_h3_tx)),
  tar_target(plot_mech_h3, plot_mechanism_h3(mech_h3, shade_of(shading, "tie1"))),
  tar_target(export_plot_mech_h3, plot_mech_h3 %>% export_plots_if("mech_h3_new_ties", FIG_W_FULL, fig_px(70))),
  tar_target(export_plot_mech_h3_pdf, plot_mech_h3 %>% export_pdf_if("mech_h3_new_ties", FIG_W_FULL, fig_px(70))),
  # the manuscript's \mech{} macros (style of ame_pp_macros.tex)
  # model figures drawn by script in Python (A34; R/18_model_figures.R): the
  # scripts and the pinned requirements are file targets, so an edit re-runs the export
  tar_target(python_requirements, "python/requirements.txt", format = "file"),
  tar_target(script_fig_model_schematic, "python/fig_model_schematic.py", format = "file"),
  tar_target(script_fig_model_cld, "python/fig_model_cld.py", format = "file"),
  tar_target(export_fig_model_schematic,
             { python_requirements; run_py_figure(script_fig_model_schematic, "plots/print/fig_model_schematic") },
             format = "file"),
  tar_target(export_fig_model_cld,
             { python_requirements; run_py_figure(script_fig_model_cld, "plots/print/fig_model_cld") },
             format = "file"),

  # tie-level routes by H_G at the outbreak's start, both batches (A33; R/05_mechanism.R)
  tar_target(route_runs_m1, route_runs("m1", manifest_m1)),
  tar_target(route_runs_m2, route_runs("m2", manifest_m2)),
  tar_target(mech_routes, mechanism_routes(route_runs_m1, route_runs_m2)),
  tar_target(mech_routes_csv, write_routes_csv(mech_routes, "reports/mech_routes.csv"), format = "file"),
  tar_target(plot_mech_routes, plot_mechanism_routes(mech_routes)),
  tar_target(export_plot_mech_routes, plot_mech_routes %>% export_plots_if("mech_routes_hg", FIG_W_FULL, fig_px(60))),
  tar_target(export_plot_mech_routes_pdf, plot_mech_routes %>% export_pdf_if("mech_routes_hg", FIG_W_FULL, fig_px(60))),
  tar_target(mechanism_macros, write_mechanism_macros(mech_h3, "reports/mechanism_macros.tex", routes = mech_routes),
             format = "file"),


  # Bug check Agent.java:1087 (A8, 27 Oct): two S6 batches, buggy and fixed, N = 80, omega = 0 ----
  # Criteria fixed beforehand (reports/memo/handoff-2026-10-14/bugcheck_criteria.md); see R/07_bugcheck.R.
  # The file listing is checked on every run, so unpacking the batches triggers the reads.
  # Scope "all": data/bugcheck/ and data/bugcheck2/ are not in the data deposit (A27).
  if (scope_all) list(
  tar_target(bugcheck_files, bugcheck_manifest(), cue = tar_cue(mode = "always")),
  tar_target(bugcheck_data, bugcheck_read(bugcheck_files)),
  tar_target(bugcheck_effects, bugcheck_analysis(bugcheck_data, ss_data_w0_filtered)),
  # extension (A8b, 27 Oct): 48,000 more runs per build in data/bugcheck2/, pooled with the first batch after
  # a check that no run repeats; the unchanged analysis runs once on the pooled runs (addendum to the criteria)
  tar_target(bugcheck2_files, bugcheck_manifest(BUGCHECK2_ROOT), cue = tar_cue(mode = "always")),
  tar_target(bugcheck2_data, bugcheck_read(bugcheck2_files, BUGCHECK2_ROOT)),
  tar_target(bugcheck_duplicates, bugcheck_duplicate_check(bugcheck_data, bugcheck2_data)),
  tar_target(bugcheck_pooled_data, bugcheck_pool(bugcheck_data, bugcheck2_data, bugcheck_duplicates)),
  tar_target(bugcheck_pooled_effects, bugcheck_analysis(bugcheck_pooled_data, ss_data_w0_filtered)),
  # pooled values under the main keys, the first batch under -first
  tar_target(bugcheck_csv,
             write_bugcheck_csv(list(pooled = bugcheck_pooled_effects, first = bugcheck_effects), "reports/bugcheck.csv"),
             format = "file"),
  tar_target(bugcheck_macros,
             write_bugcheck_macros(bugcheck_pooled_effects, bugcheck_effects, "reports/bugcheck_macros.tex"),
             format = "file")
  ),


  # Effects of s in percentage points (A3, 22 Oct 2026) ----
  # Every coefficient of s the manuscript quotes, as an average marginal effect
  # (or the effect at the values the text names) in pp; see R/06_ame.R.
  tar_target(
    ame_pp_main,
    ame_main(ss_data_filtered %>% as_proportion(), test_c3, gradient_main, twopart_main,
             s_by_alpha, test_c3_main_reduced)
  ),
  tar_target(
    ame_pp_omega0,
    ame_omega0(ss_data_w0_filtered %>% as_proportion(), test_c3_w0, gradient_endpoint_w0, twopart_w0)
  ),
  # the paired batch's statements: scope "all" only (A37); without them
  # ame_table() leaves out the inventory's rows of the paired batch
  if (scope_all) list(
  tar_target(
    ame_pp_phase3,
    ame_phase3(ss_data_p3_filtered, omega_gradient_p3, placebo_p3)
  )
  ),
  tar_target(
    ame_pp_table,
    ame_table(AME_INVENTORY, AME_PREVIOUS, ame_pp_main, ame_pp_omega0, !!!paired_args(ame_pp_phase3))
  ),
  tar_target(
    ame_pp_csv,
    write_ame_csv(ame_pp_table, "reports/ame_pp.csv"),
    format = "file"
  ),
  # the manuscript's \ppe / \ppv / \ppci macros, one key per statement (A4);
  # the keys of the H_G bins (to-h1 ... fs-h6) after them (A32)
  tar_target(
    ame_pp_macros,
    write_ame_macros(dplyr::bind_rows(ame_pp_table, ame_hg_keys(ame_pp_hg)), "reports/ame_pp_macros.tex"),
    format = "file"
  ),
  # H_G at the outbreak's start (A32, 25 Nov 2026): the within-band AMEs in bins
  # of H_G of the design with initial homophily, the predicted final size per
  # condition (premise figure) and Figure 2 by H_G; see R/06_ame.R
  tar_target(ame_pp_hg, ame_hg(ss_data_filtered %>% as_proportion())),
  tar_target(premise_levels_hg,
             premise_levels(ss_data_filtered %>% as_proportion(), ss_data_w0_filtered %>% as_proportion(),
                            ame_pp_hg, ame_pp_omega0)),
  tar_target(ame_pp_hg_csv, write_hg_csv(ame_pp_hg, premise_levels_hg, "reports/ame_pp_hg.csv"), format = "file"),
  tar_target(plot_c2_twopart_pp_hg,
             plot_twopart_pp(ame_pp_hg, ame_pp_omega0, labels = HG_BAND_LABELS, display = HG_BAND_DISPLAY,
                             x_title = HG_AXIS_TITLE, ref_vjust = -1)),
  tar_target(export_plot_c2_twopart_pp_hg,
             plot_c2_twopart_pp_hg %>% export_plots("c2_3_twopart_pp_hg", FIG_W_FULL, fig_px(65))),
  tar_target(plot_premise_levels_hg, plot_premise_levels(premise_levels_hg)),
  tar_target(export_plot_premise_levels_hg,
             plot_premise_levels_hg %>% export_plots("premise_levels_hg", FIG_W_FULL, fig_px(65))),
  # within-omega check of homophily (A32; A1 of a_results_2026-11-25.md): s x H_G
  # at fixed omega, pooled and in omega bins of width 0.1; see R/17_hg_vs_omega.R
  tar_target(hg_vs_omega_pooled, hgw_pooled(ss_data_filtered)),
  tar_target(hg_vs_omega_bins, hgw_bins(ss_data_filtered)),
  tar_target(hg_vs_omega_csv, write_hgw_csv(hg_vs_omega_pooled, hg_vs_omega_bins, "reports/hg_vs_omega.csv"),
             format = "file"),
  tar_target(hg_vs_omega_table, write_hgw_table(hg_vs_omega_pooled, hg_vs_omega_bins, "reports/hg_vs_omega_table.tex"),
             format = "file"),
  # pp versions of Figures c2_2 and c2_3 (the log-odds versions stay)
  tar_target(
    plot_c2_omega_gradient_pp,
    plot_omega_gradient_pp(ame_pp_main, ame_pp_omega0)
  ),
  tar_target(
    export_plot_c2_omega_gradient_pp,
    plot_c2_omega_gradient_pp %>% export_plots("c2_2_omega_gradient_pp", FIG_W_FULL, fig_px(65))
  ),
  tar_target(
    plot_c2_twopart_pp,
    plot_twopart_pp(ame_pp_main, ame_pp_omega0)
  ),
  tar_target(
    export_plot_c2_twopart_pp,
    plot_c2_twopart_pp %>% export_plots("c2_3_twopart_pp", FIG_W_FULL, fig_px(65))
  ),


  # Exploratory diagnostics R1-R7 (A12L; rules fixed 30 Oct) ----
  # See R/09_exploratory.R. Data: data/exploratory/<arm>/, unpacked from
  # selcor-handoff/exploratory-data/; the manifest is checked on every run.
  tar_target(manifest_exploratory, exploratory_manifest(), cue = tar_cue(mode = "always")),
  tar_target(exploratory_arms,
             setNames(lapply(EXPLORATORY_ARMS, read_exploratory, manifest = manifest_exploratory), EXPLORATORY_ARMS)),
  # the arms of the deposit only; R5's comparison with the earlier main design
  # is exploratory_r5_old below (scope "all"; A27)
  tar_target(exploratory, exploratory_diagnostics(exploratory_arms)),
  tar_target(exploratory_csv, write_exploratory_csv(exploratory, "reports/exploratory_diagnostics.csv"),
             format = "file"),
  # the same values as generated macros and the R1 table, for the supplement (A15)
  tar_target(exploratory_batch, exploratory_batch_info(manifest_exploratory)),
  tar_target(exploratory_macros, write_exploratory_macros(exploratory, exploratory_batch, "reports/exploratory_macros.tex"),
             format = "file"),
  tar_target(exploratory_r1_table,
             write_exploratory_r1_table(exploratory, exploratory_batch, "reports/exploratory_r1_table.tex"),
             format = "file"),
  tar_target(exploratory_md, write_exploratory_md(exploratory, "reports/exploratory_diagnostics.md"),
             format = "file"),
  # R5 (report only) for the earlier main design (the batch the draft reported,
  # the "manuscript" data root; A22): scope "all", its data are not in the
  # deposit and the manuscript uses none of its values (A27)
  if (scope_all) list(
    tar_target(ss_data_complete_earlier,
               read_ss_data(paste0(DATA_ROOTS$manuscript$main[["root"]], "simulation-summary-complete.csv"), filter = FALSE)),
    tar_target(exploratory_r5_old, ex_r5(list(), ss_data_complete_earlier)),
    tar_target(exploratory_r5_old_csv,
               write_exploratory_csv(list(table = exploratory_r5_old), "reports/exploratory_r5_old.csv"), format = "file")
  ),

  # Scope "all" from here to the report: data/exploratory/exa80/ and
  # data/robustness/ are not in the data deposit (A27).
  if (scope_all) list(
  ## cluster check: exa80 (AI-Lab cluster) against EX-A at N = 80 (A16) ----
  # See R/10_cluster_check.R. exa80 is unpacked under data/exploratory/exa80/,
  # so manifest_exploratory lists its files; the guard stops if they changed.
  tar_target(cluster_check_guard, exa80_guard(manifest_exploratory)),
  tar_target(cluster_check_data, read_cluster_check(manifest_exploratory, cluster_check_guard)),
  tar_target(cluster_check, cluster_check_exa80(cluster_check_data)),
  tar_target(cluster_check_csv, write_cluster_check_csv(cluster_check, "reports/cluster_check_exa80.csv"),
             format = "file"),
  tar_target(cluster_check_md, write_cluster_check_md(cluster_check, "reports/cluster_check_exa80.md"),
             format = "file"),
  tar_target(plot_cluster_check, plot_cluster_check_ecdf(cluster_check_data)),
  tar_target(export_plot_cluster_check, export_plot_check(plot_cluster_check, "cluster_check_exa80_ecdf")),

  ## robustness batch, part 1: build check, D1 and D2, rule B for the burn-in (A17) ----
  # See R/11_robustness.R. Data: data/robustness/<arm>-n<N>/ and final-log.txt,
  # unpacked from robust.tgz; the manifest is checked on every run and the
  # guard stops if the files changed. P1 also reads EX-A and exa80.
  tar_target(manifest_robustness, robustness_manifest(), cue = tar_cue(mode = "always")),
  tar_target(robustness_guard, robust_guard(manifest_robustness)),
  tar_target(robustness_data, read_robustness(manifest_robustness, robustness_guard)),
  tar_target(robustness_rounds, read_robust_rounds(manifest_robustness, robustness_guard)),
  tar_target(robustness_reference, read_robust_reference(manifest_exploratory, cluster_check_guard)),
  tar_target(robustness, robustness_part1(robustness_data, robustness_rounds, robustness_reference)),
  tar_target(robustness_csv, write_robustness_csv(robustness, "reports/robustness_part1.csv"), format = "file"),
  tar_target(robustness_md, write_robustness_md(robustness, "reports/robustness_part1.md"), format = "file"),
  tar_target(plot_robustness_rule_b, plot_rule_b(robustness)),
  tar_target(export_plot_robustness_rule_b,
             export_plot_check(plot_robustness_rule_b, "robustness_rule_b", height = fig_px(150))),

  ## robustness batch, part 2: effects of s in arms A, B, C (A18; report only) ----
  # See R/12_robustness_part2.R. Per arm the data as ss_data_filtered and
  # rs_data_filtered are built, then the main design's analyses unchanged.
  tar_target(robustness2_data_A, read_robust_arm("A", robustness_guard)),
  tar_target(robustness2_data_B, read_robust_arm("B", robustness_guard)),
  tar_target(robustness2_data_C, read_robust_arm("C", robustness_guard)),
  tar_target(robustness2_A, robust_arm_effects(robustness2_data_A)),
  tar_target(robustness2_B, robust_arm_effects(robustness2_data_B)),
  tar_target(robustness2_C, robust_arm_effects(robustness2_data_C)),
  tar_target(robustness2, robust2_table(list(A = robustness2_A, B = robustness2_B, C = robustness2_C))),
  tar_target(robustness2_csv, write_robust2_csv(robustness2, "reports/robustness_part2.csv"), format = "file"),
  tar_target(robustness2_md, write_robust2_md(robustness2, "reports/robustness_part2.md"), format = "file"),
  tar_target(robustness_macros, write_robust2_macros(robustness2, "reports/robustness_macros.tex"), format = "file"),
  tar_target(plot_robustness2_gradient, plot_robust2_gradient(robustness2)),
  tar_target(export_plot_robustness2_gradient,
             plot_robustness2_gradient %>% export_plots_if("robust_omega_gradient_pp", FIG_W_FULL, fig_px(70),
                                                           is_appendix = TRUE))
  ),


  # render the report ----
  tar_render(report_analysis, "reports/01_analysis.qmd")
  
)
