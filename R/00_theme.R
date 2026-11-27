# FIGURE CONVENTIONS ----
# One theme, one set of sizes and one palette per variable for every figure
# of the paper and the Supplementary Material (figure audit of 27 Oct 2026,
# figure_audit_2026-10-27.md). tar_source() reads R/ in alphabetical order,
# so everything here exists before 01_analysis.R ... 07_bugcheck.R are read.
# Only constants and functions; nothing in another file uses them at the top
# level.


## Sizes ----
# Figures are drawn at the size at which they are printed, so that the point
# sizes below are the printed sizes. The manuscript's \textwidth (elsarticle,
# preprint, 12pt) is 388.6 bp = 137 mm. A full-width figure is 140 mm wide
# (Elsevier's 1.5-column width) and is included at width=\textwidth; a
# half-width panel is 68 mm and is included in a 0.49\textwidth subfigure at
# width=\linewidth. Heights are set per figure in _targets.R (in mm).
FIG_DPI    <- 300
fig_px     <- function(mm) round(mm / 25.4 * FIG_DPI)
FIG_W_FULL <- fig_px(140)   # 1654 px
FIG_W_HALF <- fig_px(68)    #  803 px


## Text and geoms ----
FIG_BASE_SIZE     <- 9                   # pt: axis, legend and facet titles
                                         # (tick labels and legend entries: 8 pt)
FIG_LABEL_SIZE    <- 7 / ggplot2::.pt    # mm: text drawn as a geom (p values), 7 pt
FIG_LINEWIDTH     <- 0.6                 # lines and fitted curves
FIG_BAR_LINEWIDTH <- 0.45                # error bars, outlines, reference lines
FIG_POINT_SIZE    <- 1.2                 # points on lines
FIG_ESTIMATE_SIZE <- 1.8                 # point estimates with error bars
FIG_SCATTER_SIZE  <- 0.6                 # one point per run (Supplementary S3, S4)
FIG_IQR_ALPHA     <- 0.25                # interquartile ranges
FIG_CI_ALPHA      <- 0.15                # confidence intervals
FIG_REF_COLOUR    <- "grey55"            # y = 0 reference line

# One wording per quantity. Unicode Greek rather than plotmath, so that the
# titles are set in the same font and in bold like every other title
# (plotmath ignores element_text(face = "bold")).
FIG_LABELS <- list(
  time           = "Time step",
  homophily      = "Health behavior homophily",
  size           = "Final outbreak size (%)",
  condition      = "Contact selection",
  effect_pp      = "Effect of contact selection (pp)",
  effect_logodds = "Effect of contact selection (log-odds)",
  alpha          = "Preferred proportion of closed triads (α)",
  omega          = "Likelihood of ties similar in risk perception (ω)",
  omega_baseline = "Baseline likelihood of ties similar in risk perception (ω)",
  d              = "Weight of local risk perception (d)",
  gamma          = "Infectivity (γ)",
  N              = "Network size (N)",
  # half-width panels (68 mm): the long titles on two lines
  alpha_2l       = "Preferred proportion of\nclosed triads (α)",
  omega_2l       = "Likelihood of ties similar\nin risk perception (ω)",
  d_2l           = "Weight of local\nrisk perception (d)",
  gamma_short    = "Infectivity\n(γ)",
  N_short        = "Network\nsize (N)",
  # Supplementary S3, S4: the network just before the outbreak, as the captions say
  clustering_t9  = "Clustering coefficient\nat time step 9",
  pathlength_t9  = "Average path length\nat time step 9",
  homophily_t9   = "Health behavior homophily\nat time step 9"
)
# The y title of the model curves at set parameter values (A41: Figure 6 of the
# paper, Supplementary S9 and S10), so that they do not read like the figures
# of raw output, which keep FIG_LABELS$size (S1, S2, S5-S8). The half-width
# panels (Figure 6, and S10 built from them) on two lines: on one line the title
# is longer than the 55 mm panel is high.
FIG_SIZE_PREDICTED    <- "Predicted final outbreak size (%)"
FIG_SIZE_PREDICTED_2L <- "Predicted final\noutbreak size (%)"

# Ranges in figure labels with an en dash ("0.10–0.15"); the band keys stored
# in the results keep their hyphens.
band_display <- function(x) gsub("-", "\u2013", as.character(x), fixed = TRUE)

# Panel titles of the figures that set both designs side by side
# (plot_both_designs()): DESIGN_TITLES in R/03_specification.R, built from the
# term constant TERM_INIT (A32). Both on two lines, so that the titles and the
# panels line up. Kept apart from FIG_LABELS, which every figure target depends on.


## Theme ----
# Half-width panels add theme_selcor_half(): legend keys of 0.9 lines, so that
# a seven-level legend fits next to a 68 x 55 mm panel.
theme_selcor <- function(base_size = FIG_BASE_SIZE, legend_position = "right") {
  theme_minimal(base_size = base_size) +
    theme(
      axis.title      = element_text(face = "bold"),
      axis.text       = element_text(size = rel(8 / 9)),
      legend.title    = element_text(face = "bold"),
      legend.text     = element_text(size = rel(8 / 9)),
      legend.position = legend_position,
      strip.text      = element_text(size = rel(1)),
      plot.title      = element_blank(),
      plot.tag        = element_text(size = rel(1), face = "bold"),
      plot.caption    = element_text(size = rel(8 / 9), colour = "grey30", hjust = 0)
    )
}

theme_selcor_half <- function() {
  theme(legend.key.height = unit(0.9, "lines"), legend.key.width = unit(1.2, "lines"))
}

# Panel titles in combined figures, set like the facet strips (9 pt, plain),
# bottom-aligned so that a one-line title sits on its panel next to a two-line one
theme_selcor_panel_title <- function() {
  theme(plot.title = element_text(size = rel(1), hjust = 0.5, vjust = 0))
}

# The region where the connectivity exclusion removes a growing share of
# networks, shaded the same way in every alpha figure. Every shaded figure
# takes `from` from its batch's exclusion shares and runs to the panel edge
# (shading_bounds() and shade_of(), R/03_specification.R; rule of 1 Nov,
# option b of 2 Nov).
exclusion_shade <- function(from, to = Inf) {
  annotate("rect", xmin = from, xmax = to, ymin = -Inf, ymax = Inf, fill = "grey50", alpha = 0.08)
}

# Model predictions on the proportion scale, labelled in percent
scale_y_percent_of_proportion <- function(...) {
  scale_y_continuous(labels = function(y) 100 * y, ...)
}


## Palettes ----
# Contact selection: the two ends of viridis, viridis(2, direction = -1),
# fixed by name (e37098b) so that "yellow: random, purple: selective" holds in
# every caption. Not used for any other variable.
PAL_CONDITION    <- c(random = "#FDE725", selective = "#440154")
CONDITION_COLORS <- PAL_CONDITION   # the name the plotting code uses

# Comparisons of designs or batches (Figure 2, Supplementary S9): two viridis
# colours, viridis(2, begin = 0.2, end = 0.65) (A7, 27 Oct), the main design
# first and dark blue. Mapped by level order: the first level is the main
# design.
PAL_DESIGN <- c(main = "#414487", comparison = "#2FB47C")

# New-tie figure (Figure 7): grey for ties that existed before the outbreak,
# the first design colour for ties formed during it (A); the three shares in
# (b) from viridis(3, begin = 0.2, end = 0.65).
PAL_TIE   <- c(existing = "#BFBFBF", new = "#414487")
PAL_SHARE <- c("#414487", "#277E8E", "#2FB47C")

# Arms of the paired batch (Figure 6): fixed by name, not by level order
LINETYPE_ARM <- c(dynamic = "solid", static = "dashed")

# Continuous moderators, anchored on their values: a value of gamma (or N) has
# the same colour in every main-design figure, whichever other values the
# figure shows (exception: scale_gamma(anchored = FALSE) below).
# Sequential maps without their lightest tenth, so that the lowest level is
# still visible as a line on white. Low values light, high values dark, as
# before (direction = -1).
GAMMA_LIMITS <- c(0.1, 0.4)   # infectivity, main design
N_LIMITS     <- c(80, 480)    # network size

anchored_colours <- function(x, limits, option, end = 0.9) {
  q <- pmin(pmax((x - limits[1]) / diff(limits), 0), 1)
  vapply(q, function(v) substr(viridisLite::viridis(1, option = option, begin = end * (1 - v),
                                                    end = end * (1 - v)), 1, 7), character(1))
}
gamma_colours <- function(g) anchored_colours(g, GAMMA_LIMITS, "plasma")
n_colours     <- function(n) anchored_colours(n, N_LIMITS, "viridis")

# The value a level stands for: the number itself ("0.15", "240") or the
# midpoint of a band label ("0.10-0.15", "0.100-0.125").
level_value <- function(x) {
  x  <- trimws(as.character(x))
  lo <- suppressWarnings(as.numeric(sub("^([0-9.]+).*$", "\\1", x)))
  hi <- suppressWarnings(as.numeric(sub("^.*[-\u2013]([0-9.]+)$", "\\1", x)))
  ifelse(grepl("[-\u2013]", x), (lo + hi) / 2, lo)
}

# Colour and fill scale for levels of gamma or N; `labels` relabel the levels
# for display only.
scale_anchored <- function(levels, colour_fn, labels = levels, ...) {
  levels <- as.character(levels)
  v <- level_value(levels)
  if (anyNA(v)) {
    stop("scale_anchored: no value in level(s) ", paste(levels[is.na(v)], collapse = ", "), call. = FALSE)
  }
  scale_colour_manual(values = setNames(colour_fn(v), levels), breaks = levels, labels = labels,
                      aesthetics = c("colour", "fill"), ...)
}
# gamma: anchored = TRUE for the main design (gamma 0.10-0.40: Figures 3b-d, 5,
# S10). The paired and tie-level batches sample gamma in 0.10-0.20 only; on the
# anchored scale their four bands would all be yellow to orange and hard to tell
# apart with deuteranopia, protanopia or in greyscale, so those figures (6 and
# the H2 figure) spread plasma over their own bands (anchored = FALSE, the
# colours they had before) and their captions say so.
scale_gamma <- function(levels, labels = levels, anchored = TRUE, ...) {
  if (anchored) return(scale_anchored(levels, gamma_colours, labels, ...))
  levels <- as.character(levels)
  scale_colour_manual(values = setNames(substr(viridisLite::plasma(length(levels), end = 0.9, direction = -1), 1, 7), levels),
                      breaks = levels, labels = labels, aesthetics = c("colour", "fill"), ...)
}
scale_n     <- function(levels, labels = levels, ...) scale_anchored(levels, n_colours, labels, ...)
