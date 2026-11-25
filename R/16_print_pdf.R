# Figures of the paper and supplement as vector PDF with the manuscript's
# labels (A23, 11 Nov 2026).
#
# Every figure the manuscript includes is written once more, from its cached
# plot target, as a vector PDF (cairo_pdf, fonts embedded) to plots/print/ under
# the name and subfolder the manuscript uses, at the size of the print PNG. The
# labels are changed at export (relabel_print()), so no plot target rebuilds and
# the PNG exports stay as they are. pdf_check() reads the written file back:
# pages, fonts (embedded or not), raster images, page size.


# labels ----

# Titles of axes and legends: old -> new, as the manuscript text uses them.
PRINT_LABEL_MAP <- c(
  "Contact selection" = "Type of contact reduction",
  "Effect of contact selection\n(percentage points)" = "Effect of selective contact reduction\n(percentage points)",
  "Clustering coefficient\nat time step 9" = "Clustering coefficient\nat time step 30",
  "Health behavior homophily\nat time step 9" = "Health behavior homophily\nat time step 30",
  # A24; the term from TERM_INIT since A32 (plot titles go through this map too, A29)
  "Baseline likelihood of ties similar in risk perception (ω)" = paste0(cap1(TERM_INIT), " (ω)"))
# The panel titles of the figures with both designs (A29: the main design's
# relabelled here) and Figure 2's design keys (A24, A29) carry the designs'
# names from R/03_specification.R and R/06_ame.R since A32.
# Exceptions by figure name, list(<figure> = c(old = new)) (A29). None at
# present: Figure 1's panel (a) title was on three lines while its legend sat at
# the right (panel 28.9 mm wide); with the legend below (A31) the panel is 52 mm
# wide and the map's two lines fit.
PRINT_LABEL_MAP_FIGURE <- list()
print_label_map <- function(name = NULL) {
  m <- PRINT_LABEL_MAP
  o <- if (is.null(name)) NULL else PRINT_LABEL_MAP_FIGURE[[name]]
  if (length(o)) m[names(o)] <- o
  m
}
# Values of a discrete scale (legend keys): the arms of the paired batch (A24).
PRINT_LEVEL_MAP <- c(static = "frozen", dynamic = "adapting")
# Constant text drawn in a panel (A24: Figure 2's reference line).
PRINT_TEXT_MAP <- c("ω = 0 batch" = "ω = 0 design")
# Levels of a facet variable in the plot's data (A24: alpha is at most 0.9).
PRINT_FACET_MAP <- c("α = 0.8–1.0" = "α = 0.8–0.9")

# p labels of the violin figures (A24): the formatter of stats_macros.tex
# (st_p(): "< .001" or "= .xxx", no leading zero, never scientific), above the
# violins. A25: anchored at y = 100, where violins, whiskers and outliers end,
# and lifted by 1.2 text heights (vjust = -1.2; grid lifts by the cap height,
# 1.77 mm at 7 pt: the baseline 2.12 mm above y = 100), so that the descender of
# "p" (0.49 mm below the baseline) keeps about 1.3 mm from the violin outline
# and the outlier points in every panel, whatever its height (at 400 % at least
# 1 mm of white, anti-aliased edges counted as ink). The y scale runs to p_top
# (per figure in PRINT_PDFS) so that the label stays inside its panel; breaks 0-100.
fig_p_label <- function(p) paste("p", st_p(p))
P_LABEL_Y <- 100
P_LABEL_VJUST <- -1.2
P_SCALE_TOP <- 112

# A shallow copy of a layer (a ggproto environment), so that changing the copy
# leaves the cached plot as it is. (ggproto(NULL, layer) does not carry the
# layer's own data over.)
copy_layer <- function(l) {
  l2 <- rlang::env_clone(l)
  attributes(l2) <- attributes(l)
  l2
}

# Applies both maps to one ggplot; returns the plot and the changes made.
relabel_gg <- function(p, part = "", p_top = P_SCALE_TOP, label_map = PRINT_LABEL_MAP) {
  changes <- NULL
  lb <- p$labels
  new <- list()
  for (k in names(lb)) {
    v <- lb[[k]]
    if (is.character(v) && length(v) == 1 && v %in% names(label_map)) {
      new[[k]] <- unname(label_map[[v]])
      changes <- rbind(changes, data.frame(part = part, element = if (k == "title") "plot title" else paste(k, "title"),
                                           old = v, new = new[[k]]))
    }
  }
  if (length(new)) p <- p + do.call(labs, new)
  for (a in c("linetype", "colour", "fill")) {
    s <- p$scales$get_scales(a)
    if (is.null(s) || !s$is_discrete() || !inherits(s$labels, "waiver")) next
    vals <- unique(unlist(lapply(p$layers, function(l) {
      m <- l$mapping[[a]] %||% p$mapping[[a]]
      d <- if (is.data.frame(l$data)) l$data else p$data
      if (is.null(m)) NULL else tryCatch(as.character(rlang::eval_tidy(m, d)), error = function(e) NULL)
    })))
    hit <- intersect(vals, names(PRINT_LEVEL_MAP))
    if (!length(hit)) next
    s2 <- s$clone()
    s2$labels <- function(x) ifelse(x %in% names(PRINT_LEVEL_MAP), unname(PRINT_LEVEL_MAP[x]), x)
    p <- suppressMessages(p + s2)
    changes <- rbind(changes, data.frame(part = part, element = paste(a, "keys"), old = paste(hit, collapse = ", "),
                                         new = paste(PRINT_LEVEL_MAP[hit], collapse = ", ")))
  }
  # constant text in a layer, facet levels in the data, p labels
  for (i in seq_along(p$layers)) {
    l <- p$layers[[i]]
    lab <- l$aes_params$label
    if (is.character(lab) && length(lab) == 1 && lab %in% names(PRINT_TEXT_MAP)) {
      l2 <- copy_layer(l)
      l2$aes_params <- utils::modifyList(l$aes_params, list(label = unname(PRINT_TEXT_MAP[[lab]])))
      p$layers[[i]] <- l2
      changes <- rbind(changes, data.frame(part = part, element = "text in panel", old = lab, new = PRINT_TEXT_MAP[[lab]]))
    }
    if (inherits(l$stat, "StatCompareMeans")) {
      l2 <- copy_layer(l)
      l2$mapping <- utils::modifyList(unclass(l$mapping), list(label = rlang::quo(fig_p_label(after_stat(p)))))
      class(l2$mapping) <- class(l$mapping)
      l2$stat_params <- utils::modifyList(l$stat_params, list(label.y = P_LABEL_Y))
      l2$aes_params <- utils::modifyList(l$aes_params, list(vjust = P_LABEL_VJUST))
      p$layers[[i]] <- l2
      # minor grid lines only between 0 and 100: none runs through the labels (A25)
      p <- suppressMessages(p + scale_y_continuous(breaks = seq(0, 100, 25), minor_breaks = seq(12.5, 87.5, 25),
                                                   limits = c(0, p_top), expand = expansion(mult = c(0.02, 0))))
      changes <- rbind(changes, data.frame(part = part, element = "p labels",
                                           old = "p = %.2g, lower edge at y = 103 (head room by expansion)",
                                           new = sprintf("p < .001 / p = .xxx, %g text heights above y = %d, y scale to %d",
                                                         -P_LABEL_VJUST, P_LABEL_Y, p_top)))
    }
  }
  if (is.data.frame(p$data)) {
    d <- p$data
    for (v in names(d)) {
      if (!is.factor(d[[v]])) next
      hit <- intersect(levels(d[[v]]), names(PRINT_FACET_MAP))
      if (!length(hit)) next
      levels(d[[v]])[match(hit, levels(d[[v]]))] <- unname(PRINT_FACET_MAP[hit])
      changes <- rbind(changes, data.frame(part = part, element = paste("facet", v), old = paste(hit, collapse = ", "),
                                           new = paste(PRINT_FACET_MAP[hit], collapse = ", ")))
    }
    p$data <- d
  }
  attr(p, "print_changes") <- changes
  p
}

# The same for a patchwork, part by part. `name`: the figure, for its
# exceptions in PRINT_LABEL_MAP_FIGURE.
relabel_print <- function(p, p_top = P_SCALE_TOP, name = NULL) {
  label_map <- print_label_map(name)
  if (inherits(p, "patchwork")) {
    changes <- NULL
    for (i in seq_along(p)) {
      q <- relabel_gg(p[[i]], part = paste("panel", i), p_top = p_top, label_map = label_map)
      changes <- rbind(changes, attr(q, "print_changes"))
      attr(q, "print_changes") <- NULL
      p[[i]] <- q
    }
    attr(p, "print_changes") <- changes
    return(p)
  }
  relabel_gg(p, p_top = p_top, label_map = label_map)
}


# layout ----

# Layout changes at export, by figure name (A25); the plot targets stay as they
# are. Figure 2: the legend below the three panels, its two keys in one row with
# the title at the left, so that the panels share the full width: their titles
# keep apart and the seven angled band labels per panel no longer overlap (45
# degrees, the tick label size unchanged). Figure 1 (A31, Leonard: the legend
# at the right took too much width): the same, its two keys (colour and fill of
# one scale, so both guides in one row) below the two panels, which share the
# full width; `&` reaches both panels and the collected legend of the patchwork.
# A32: Figure 2 by H_G as Figure 2; the premise figure's legend below as Figure 1's.
layout_twopart_pp <- function(p) {
  p + guides(colour = guide_legend(nrow = 1)) +
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "left",
          legend.key.height = unit(1.2, "lines"), legend.key.spacing.x = unit(4, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"))
}
PRINT_LAYOUTS <- list(
  c2_3_twopart_pp = layout_twopart_pp,
  c2_3_twopart_pp_hg = layout_twopart_pp,
  c1_3_change_homophily_both = function(p) {
    p & guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) &
      theme(legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "left",
            legend.key.spacing.x = unit(4, "mm"),
            legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"))
  },
  premise_levels_hg = function(p) {
    p + guides(colour = guide_legend(nrow = 1)) +
      theme(legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "left",
            legend.key.spacing.x = unit(4, "mm"),
            legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"))
  })

print_layout <- function(p, name) {
  lay <- PRINT_LAYOUTS[[name]]
  if (is.null(lay)) p else lay(p)
}

# Where the panels of a ggplot fall when it is drawn at width x height inches on
# a cairo_pdf device, as export_print_pdf() draws it: one row per panel, its
# gtable name, left and bottom edge on the page and its width and height (mm).
# A patchwork is drawn with patchworkGrob() (ggplotGrob() would draw its last
# plot only); its panels are panel-1, panel-2, ... (A31).
print_panels_mm <- function(p, width, height) {
  f <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(f, width, height)
  on.exit({ grDevices::dev.off(); unlink(f) })
  g <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else ggplotGrob(p)
  grid::grid.newpage()
  grid::grid.draw(g)
  lay <- g$layout[grepl("^panel", g$layout$name) & g$layout$name != "panel-area", ]
  do.call(rbind, lapply(seq_len(nrow(lay)), function(i) {
    grid::downViewport(paste0(lay$name[i], ".", lay$t[i], "-", lay$r[i], "-", lay$b[i], "-", lay$l[i]))
    ll <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"))
    out <- data.frame(panel = lay$name[i],
                      left = grid::convertX(ll$x, "mm", valueOnly = TRUE),
                      bottom = grid::convertY(ll$y, "mm", valueOnly = TRUE),
                      width = grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE),
                      height = grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE))
    grid::upViewport(0)
    out
  }))
}


# figures ----

# The figures the manuscript includes (manuscript a1d658e, figures/): file name,
# plot target, print size (px at FIG_DPI, as the PNG export) and subfolder.
# mech_h3_new_ties has its PDF already (target export_plot_mech_h3_pdf).
PRINT_PDFS <- data.frame(
  target = c("pdf_c1_both", "pdf_c2_twopart_pp", "pdf_c3_alphagamma_both", "pdf_alpha_bins_p3", "pdf_c2",
             "pdf_w0_c2", "pdf_app_b11", "pdf_app_b12", "pdf_app_b31", "pdf_app_b32", "pdf_app_c10", "pdf_app_c43",
             "pdf_app_c30", "pdf_app_c23", "pdf_c3_me_02", "pdf_c3_me_03", "pdf_app_alpha_bins"),
  plot = c("plot_c1_both", "plot_c2_twopart_pp", "plot_c3_alphagamma_both", "plot_alpha_bins_p3", "plot_c2",
           "plot_w0_c2", "plot_app_b11", "plot_app_b12", "plot_app_b31", "plot_app_b32", "plot_app_c10", "plot_app_c43",
           "plot_app_c30", "plot_app_c23", "plot_c3_me_02", "plot_c3_me_03", "plot_app_alpha_bins"),
  name = c("c1_3_change_homophily_both", "c2_3_twopart_pp", "c3_alphagamma_both", "p3_b51_alpha_bins_by_gamma",
           "c2_final_size", "w0_c2_final_size", "b11_alpha_clustering_filtered", "b12_alpha_clustering_complete",
           "b31_omega_homophily_filtered", "b32_omega_homophily_complete", "c10_N_fos", "c43_alpha_omega_fos",
           "c30_d_fos", "c23_gamma_sigma_fos", "c3_me_02_dgamma", "c3_me_03_alphagamma", "b51_alpha_bins_by_gamma"),
  width_mm = c(140, 140, 140, 140, 140, 140, 68, 68, 68, 68, 140, 140, 140, 140, 68, 68, 140),
  # Figure 2: 75 mm since its legend went below the panels (A25; the PNG export stays at 65); Figure 1: 70 mm
  # since its legend went below (A31; panels 38.1 mm high, at least 37.5 as before A29; the PNG stays at 62)
  height_mm = c(70, 75, 60, 62, 65, 65, 55, 55, 55, 55, 55, 140, 55, 160, 55, 55, 65),
  appendix = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE,
               TRUE),
  # the four scatter plots (one point per run): the point layer rasterised (A24, Leonard 11 Nov)
  raster = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
             FALSE),
  # top of the y scale for the p labels (violin figures only; A25): the label (top 3.9 mm above y = 100)
  # inside its panel with at least 0.5 mm to spare: 116 for the one-row grids (panels 34 mm high), 126 for
  # the five- and six-row grids (22 mm); c2_final_size and w0_c2_final_size have no p label (show_p = FALSE)
  p_top = c(NA, NA, NA, NA, 112, 112, NA, NA, NA, NA, 116, 126, 116, 126, NA, NA, NA),
  stringsAsFactors = FALSE)
# A32: Figure 2 by H_G at the outbreak's start and the premise figure, both at
# Figure 2's print size (the PNG exports at 65 mm)
PRINT_PDFS <- rbind(PRINT_PDFS, data.frame(
  target = c("pdf_c2_twopart_pp_hg", "pdf_premise_levels_hg"), plot = c("plot_c2_twopart_pp_hg", "plot_premise_levels_hg"),
  name = c("c2_3_twopart_pp_hg", "premise_levels_hg"), width_mm = 140, height_mm = 75, appendix = FALSE, raster = FALSE,
  p_top = NA, stringsAsFactors = FALSE))
RASTER_DPI <- 600

print_pdf_path <- function(name, appendix) paste0(if (appendix) "plots/print/appendix/" else "plots/print/", name, ".pdf")

# Writes the relabelled plot as a vector PDF at the PNG's size (width and height
# in px at FIG_DPI, as export_plots() takes them); returns the path. raster =
# TRUE draws the point layer as an image at RASTER_DPI (axes and text stay vector).
export_print_pdf <- function(plot, name, width, height, is_appendix = FALSE, raster = FALSE, p_top = NA) {
  path <- print_pdf_path(name, is_appendix)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  p <- relabel_print(plot, p_top = if (is.na(p_top)) P_SCALE_TOP else p_top, name = name)
  p <- print_layout(p, name)
  if (raster) p <- ggrastr::rasterise(p, layers = "Point", dpi = RASTER_DPI, dev = "ragg")
  grDevices::cairo_pdf(path, width = width / FIG_DPI, height = height / FIG_DPI, onefile = TRUE)
  print(p)
  grDevices::dev.off()
  path
}

# The label changes the export applies, one row per change.
print_label_changes <- function(plots, p_top = NULL) {
  do.call(rbind, lapply(names(plots), function(nm) {
    top <- if (is.null(p_top) || is.na(p_top[nm])) P_SCALE_TOP else p_top[[nm]]
    ch <- attr(relabel_print(plots[[nm]], p_top = top, name = nm), "print_changes")
    if (is.null(ch)) NULL else cbind(figure = nm, ch)
  }))
}


# reports/print_pdfs.csv: one row per PDF (check) with its label changes.
write_print_pdfs <- function(checks, changes, path = "reports/print_pdfs.csv") {
  checks$path <- gsub("\\\\", "/", checks$path)
  checks$name <- sub("\\.pdf$", "", basename(checks$path))
  ch <- if (is.null(changes)) NULL else
    tapply(sprintf("%s %s: %s -> %s", changes$part, changes$element, gsub("\n", " ", changes$old),
                   gsub("\n", " ", changes$new)), changes$figure, paste, collapse = "; ")
  checks$label_changes <- if (is.null(ch)) "" else ifelse(is.na(ch[checks$name]), "", ch[checks$name])
  write.csv(checks[, c("name", "path", "pages", "fonts", "fonts_embedded", "images", "width_cm", "height_cm",
                       "size_kb", "label_changes")], path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}


# checking a written PDF ----

# The file's text with every Flate stream inflated (cairo puts the page and font
# dictionaries into compressed object streams).
pdf_text <- function(path) {
  raw <- readBin(path, "raw", file.info(path)$size)
  txt <- rawToChar(raw[raw != as.raw(0)])
  out <- txt
  sm <- setdiff(grepRaw("stream\r?\n", raw, all = TRUE), grepRaw("endstream", raw, all = TRUE) + 3)
  em <- grepRaw("endstream", raw, all = TRUE)
  if (length(sm)) {
    inflated <- vapply(seq_along(sm), function(i) {
      s <- sm[i] + if (raw[sm[i] + 6] == as.raw(13)) 8 else 7
      e <- em[em > s][1] - 1
      if (is.na(e) || e <= s) return("")
      chunk <- raw[s:e]
      while (length(chunk) && chunk[length(chunk)] %in% as.raw(c(10, 13))) chunk <- chunk[-length(chunk)]
      res <- tryCatch(memDecompress(chunk, type = "gzip"), error = function(e) NULL)
      if (is.null(res)) "" else { r <- res[res != as.raw(0)]; tryCatch(rawToChar(r), error = function(e) "") }
    }, "")
    out <- paste(c(txt, inflated), collapse = "\n")
  }
  out
}

pdf_check <- function(path) {
  t <- pdf_text(path)
  Encoding(t) <- "bytes"
  count <- function(re) sum(gregexpr(re, t, perl = TRUE, useBytes = TRUE)[[1]] > 0)
  box <- regmatches(t, regexpr("/MediaBox\\s*\\[\\s*[-0-9. ]+\\]", t, perl = TRUE, useBytes = TRUE))
  wh <- if (length(box)) as.numeric(strsplit(trimws(gsub("[^0-9. -]", "", box)), "\\s+")[[1]]) else rep(NA, 4)
  data.frame(path = path, pages = count("/Type\\s*/Page(?![s\\w])"),
             fonts = count("/Type\\s*/FontDescriptor"), fonts_embedded = count("/FontFile[23]?\\s"),
             images = count("/Subtype\\s*/Image"),
             width_cm = round((wh[3] - wh[1]) / 72 * 2.54, 2), height_cm = round((wh[4] - wh[2]) / 72 * 2.54, 2),
             size_kb = round(file.info(path)$size / 1024))
}
