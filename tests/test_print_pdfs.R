# Tests for the figures as vector PDF (A23, R/16_print_pdf.R).
#   Rscript tests/test_print_pdfs.R
# 1. relabel_print() and pdf_check() on toy plots and files.
# 2. Every figure the manuscript includes exists in plots/print/ as a one-page
#    PDF with embedded fonts, at its print size, with the manuscript's labels.
source("tests/setup.R")
suppressPackageStartupMessages(library(patchwork))

cat("\n## relabel_print()\n")
d <- data.frame(x = 1:4, y = 1:4, arm = c("static", "dynamic"), s = c("random", "selective"))
p <- ggplot(d, aes(x, y, linetype = arm, colour = s)) + geom_line() +
  scale_linetype_manual(values = c(static = 2, dynamic = 1)) +
  labs(colour = "Contact selection", y = "Clustering coefficient\nat time step 9")
q <- relabel_print(p)
check("legend and axis titles from PRINT_LABEL_MAP; other titles unchanged",
      q$labels$colour == "Type of contact reduction" && q$labels$y == "Clustering coefficient\nat time step 30" &&
        identical(q$labels$x, p$labels$x))
check("... static / dynamic keys read frozen / adapting, the data and the line types unchanged",
      identical(ggplot_build(q)$plot$scales$get_scales("linetype")$get_labels(), c("adapting", "frozen")) &&
        identical(q$data, p$data) &&
        identical(ggplot_build(q)$data[[1]]$linetype, ggplot_build(p)$data[[1]]$linetype))
check("... the changes are recorded, one row each", nrow(attr(q, "print_changes")) == 3)
pw <- relabel_print(p + p)
check("patchwork: every panel relabelled", pw[[1]]$labels$colour == "Type of contact reduction" &&
        pw[[2]]$labels$colour == "Type of contact reduction" && nrow(attr(pw, "print_changes")) == 6)
check("a plot without old labels is returned as it was, with no changes",
      is.null(attr(relabel_print(ggplot(d, aes(x, y)) + geom_point()), "print_changes")))

cat("\n## A29, A32: plot titles and the designs' names\n")
old_title <- FIG_LABELS$omega_baseline
t2 <- relabel_print(ggplot(d, aes(x, y)) + geom_point() + ggtitle(old_title))
check("plot titles go through PRINT_LABEL_MAP (e.g. omega's title -> 'Initial homophily (ω)'), recorded as 'plot title'",
      t2$labels$title == "Initial homophily (ω)" && identical(attr(t2, "print_changes")$element, "plot title"))
t3 <- relabel_print(ggplot(d, aes(x, y)) + geom_point() + ggtitle(old_title), name = "c1_3_change_homophily_both")
check("... no figure has an exception since A31: Figure 1 (c1_3_change_homophily_both) takes the map too",
      t3$labels$title == "Initial homophily (ω)" && length(PRINT_LABEL_MAP_FIGURE) == 0 &&
        identical(print_label_map("c1_3_change_homophily_both"), PRINT_LABEL_MAP) && identical(print_label_map(), PRINT_LABEL_MAP))
saved_exceptions <- PRINT_LABEL_MAP_FIGURE
PRINT_LABEL_MAP_FIGURE <- list(toy = setNames("three\nline\ntitle", old_title))
t4 <- relabel_print(ggplot(d, aes(x, y)) + geom_point() + ggtitle(old_title), name = "toy")
check("... an exception by figure name still overrides the map for that figure only (toy)",
      t4$labels$title == "three\nline\ntitle" && identical(print_label_map("other"), PRINT_LABEL_MAP))
PRINT_LABEL_MAP_FIGURE <- saved_exceptions
dk <- data.frame(x = 1:2, y = 1:2, design = factor(PP_DESIGNS, levels = PP_DESIGNS))
k <- relabel_print(ggplot(dk, aes(x, y, colour = design)) + geom_point() +   # a scale of its own, as in Figure 2
                     scale_colour_manual(values = c("navy", "seagreen")))
check("Figure 2's keys are the designs' names (A32), left as they are at export",
      identical(ggplot_build(k)$plot$scales$get_scales("colour")$get_labels(),
                c("with initial homophily\n(ω from 0 to 1)", "without initial homophily\n(ω = 0)")) &&
        is.null(attr(k, "print_changes")))

cat("\n## pdf_check()\n")
f1 <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f1, 4, 3); print(q); grDevices::dev.off()
c1 <- pdf_check(f1)
check("a cairo_pdf of a vector plot: one page, every font embedded, no raster image, 4 x 3 in",
      c1$pages == 1 && c1$fonts > 0 && c1$fonts == c1$fonts_embedded && c1$images == 0 &&
        abs(c1$width_cm - 10.16) < 0.01 && abs(c1$height_cm - 7.62) < 0.01)
f2 <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f2, 3, 3)
print(ggplot(expand.grid(x = 1:9, y = 1:9), aes(x, y, fill = x * y)) + geom_raster()); grDevices::dev.off()
check("... a raster layer is found", pdf_check(f2)$images > 0)
f3 <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f3, 3, 3, onefile = TRUE); print(p); print(p); grDevices::dev.off()
check("... two pages are counted as two", pdf_check(f3)$pages == 2)
unlink(c(f1, f2, f3))

cat("\n## the manuscript's figures in plots/print/\n")
# PRINT_PDFS_SCOPE (_targets.R): the paired batch's figure in scope "all" only (A37)
paths <- c(mapply(print_pdf_path, PRINT_PDFS_SCOPE$name, PRINT_PDFS_SCOPE$appendix, USE.NAMES = FALSE),
           "plots/print/mech_h3_new_ties.pdf", "plots/print/mech_routes_hg.pdf")   # the routes figure: A33
check(sprintf("all %d figure files exist", length(paths)), all(file.exists(paths)))
if (all(file.exists(paths))) {
  ck <- do.call(rbind, lapply(paths, pdf_check))
  check("each is a one-page PDF with every font embedded", all(ck$pages == 1) && all(ck$fonts == ck$fonts_embedded))
  # the PNG export's size: fig_px(mm) at FIG_DPI; cairo writes the page size in whole points (1 pt = 0.035 cm)
  w <- fig_px(c(PRINT_PDFS_SCOPE$width_mm, 140, 140)) / FIG_DPI * 2.54
  h <- fig_px(c(PRINT_PDFS_SCOPE$height_mm, 70, 60)) / FIG_DPI * 2.54
  check("each at its print size (the PNG export's width and height, within one point)",
        all(abs(ck$width_cm - w) < 0.036) && all(abs(ck$height_cm - h) < 0.036))
  ch <- tryCatch(tar_read(print_label_changes_tab), error = function(e) NULL)
  check("the label changes include Figure 1's legend and, in scope \"all\" only (A37), the paired batch's arms",
        !is.null(ch) && any(ch$figure == "c1_3_change_homophily_both" & ch$new == "Type of contact reduction") &&
          any(ch$figure == "p3_b51_alpha_bins_by_gamma" & ch$new == "frozen, adapting") == scope_all &&
          all(ch$figure %in% PRINT_PDFS_SCOPE$name))
  # A24
  ras <- c(PRINT_PDFS_SCOPE$raster, FALSE, FALSE)
  check("raster content only in the four scatter plots (b11, b12, b31, b32), each under 1 MB",
        all((ck$images > 0) == ras) && all(ck$size_kb[ras] < 1024))
  check("Figure 2: x 'Initial homophily (ω)' (A32), text 'ω = 0 design'; the keys are the designs' names (no change at export)",
        !is.null(ch) && all(c("Initial homophily (ω)", "ω = 0 design") %in% ch$new[ch$figure == "c2_3_twopart_pp"]) &&
          !any(ch$figure == "c2_3_twopart_pp" & ch$element == "colour keys") &&
          identical(levels(tar_read(plot_c2_twopart_pp)$data$design), PP_DESIGNS))
  check("c43: the last alpha column reads 'α = 0.8–0.9'",
        !is.null(ch) && any(ch$figure == "c43_alpha_omega_fos" & ch$new == "α = 0.8–0.9"))
  check("p labels in the four violin grids (c2_final_size and w0_c2_final_size carry none: show_p = FALSE)",
        !is.null(ch) && setequal(ch$figure[ch$element == "p labels"],
                                 c("c10_N_fos", "c43_alpha_omega_fos", "c30_d_fos", "c23_gamma_sigma_fos")))
  # A29; A32: the panel titles are the designs' names in the plots themselves
  pt <- function(p) c(p[[1]]$labels$title, p$labels$title)
  check("panel titles of Figures 1 and 3: the designs' names on two lines, set in the plots (no plot title changed at export)",
        identical(pt(tar_read(plot_c1_both)), unname(DESIGN_TITLES)) &&
          identical(pt(tar_read(plot_c3_alphagamma_both)), unname(DESIGN_TITLES)) &&
          !is.null(ch) && !any(ch$element == "plot title"))
  check("... no 'main design' in any new label", !is.null(ch) && !any(grepl("main design", ch$new, ignore.case = TRUE)))
}

cat("\n## A32: no 'pre-existing' in any figure the manuscript includes\n")
# every string drawn in a figure, from its grob tree as export_print_pdf() builds it (expressions deparsed)
grob_text <- function(g) {
  out <- character()
  walk <- function(x) {
    if (!is.null(x$label)) out <<- c(out, if (is.language(x$label) || is.expression(x$label))
      paste(deparse(x$label), collapse = "") else as.character(x$label))
    if (inherits(x, "gtable")) lapply(x$grobs, walk)
    if (inherits(x, "gTree")) lapply(x$children, walk)
    invisible()
  }
  walk(g)
  out
}
grDevices::pdf(NULL)
texts <- lapply(seq_len(nrow(PRINT_PDFS_SCOPE)), function(i) {
  r <- PRINT_PDFS_SCOPE[i, ]
  p <- tryCatch(tar_read_raw(r$plot), error = function(e) NULL)
  if (is.null(p)) return(NULL)
  q <- print_layout(relabel_print(p, p_top = if (is.na(r$p_top)) P_SCALE_TOP else r$p_top, name = r$name), r$name)
  grob_text(if (inherits(q, "patchwork")) patchwork::patchworkGrob(q) else ggplotGrob(q))
})
grDevices::dev.off()
check(sprintf("%d figures, %d strings: none contains 'pre-existing'; the designs' names where they are drawn",
              sum(lengths(texts) > 0), length(unlist(texts))),
      all(lengths(texts) > 0) && !any(grepl("pre-existing", unlist(texts), ignore.case = TRUE)) &&
        any(grepl("initial homophily", unlist(texts[PRINT_PDFS_SCOPE$name == "c1_3_change_homophily_both"]), fixed = TRUE)))

cat("\n## A29: the panel (a) titles fit their panels\n")
# width of panel i and of its title in a patchwork, drawn as export_print_pdf() draws it (mm)
title_vs_panel_mm <- function(p, width, height, i = 1) {
  f <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f, width, height)
  on.exit({ grDevices::dev.off(); unlink(f) })
  g <- patchwork::patchworkGrob(p)
  grid::grid.newpage(); grid::grid.draw(g)
  lay <- g$layout[g$layout$name == paste0("panel-", i), ]
  grid::downViewport(sprintf("panel-%d.%d-%d-%d-%d", i, lay$t, lay$r, lay$b, lay$l))
  pw <- grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  grid::upViewport(0)
  tg <- g$grobs[[which(g$layout$name == paste0("title-", i))]]
  c(panel = pw, title = grid::convertWidth(grid::grobWidth(tg), "mm", valueOnly = TRUE))
}
both <- tryCatch(list(c1_3_change_homophily_both = tar_read(plot_c1_both),
                      c3_alphagamma_both = tar_read(plot_c3_alphagamma_both)), error = function(e) NULL)
if (is.null(both)) {
  cat("plot_c1_both / plot_c3_alphagamma_both not built -- skipped\n")
} else {
  for (nm in names(both)) for (i in 1:2) {   # A32: panel (b) too, both titles from TERM_INIT
    r <- PRINT_PDFS[PRINT_PDFS$name == nm, ]
    m <- title_vs_panel_mm(print_layout(relabel_print(both[[nm]], name = nm), nm),
                           fig_px(r$width_mm) / FIG_DPI, fig_px(r$height_mm) / FIG_DPI, i)
    check(sprintf("%s (%s): the title %.1f mm wide, at least 2 mm narrower than its panel (%.1f mm)", nm, letters[i],
                  m[["title"]], m[["panel"]]), m[["title"]] <= m[["panel"]] - 2)
  }
}

cat("\n## Figure 1 layout (A31)\n")
r <- PRINT_PDFS[PRINT_PDFS$name == "c1_3_change_homophily_both", ]
if (!is.null(both)) {
  q <- print_layout(relabel_print(both$c1_3_change_homophily_both, name = r$name), r$name)
  w_in <- fig_px(r$width_mm) / FIG_DPI; h_in <- fig_px(r$height_mm) / FIG_DPI
  f <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f, w_in, h_in); g <- patchwork::patchworkGrob(q)
  grDevices::dev.off(); unlink(f)
  gl <- g$layout
  leg <- g$grobs[[which(gl$name == "guide-box")]]
  ll <- leg$grobs[[which(leg$layout$name == "guides")]]$layout
  check("the legend below the two panels, one legend (colour and fill merged), two keys in one row, the title at their left",
        sum(grepl("^guide-box", gl$name)) == 1 && gl$t[gl$name == "guide-box"] > max(gl$b[gl$name %in% c("panel-1", "panel-2")]) &&
          sum(leg$layout$name == "guides") == 1 && sum(grepl("^label", ll$name)) == 2 &&
          length(unique(ll$t[grepl("^(key|label)", ll$name)])) == 1 && ll$l[ll$name == "title"] < min(ll$l[grepl("^key", ll$name)]) &&
          q[[1]]$labels$colour == "Type of contact reduction")
  pm <- print_panels_mm(q, w_in, h_in)
  page_w <- w_in * 25.4
  check(sprintf("two panels of equal width (%.1f mm; 29.1 with the legend at the right) sharing the full width, %.1f mm to the right edge",
                pm$width[1], page_w - max(pm$left + pm$width)),
        nrow(pm) == 2 && diff(range(pm$width)) < 0.01 && min(pm$width) > 50 && page_w - max(pm$left + pm$width) < 5)
  check(sprintf("panels %.1f mm high at %d mm (at least 37.5, their height before A29; the figure at most 75 mm)",
                min(pm$height), r$height_mm), min(pm$height) >= 37.5 && r$height_mm <= 75)
  mb <- title_vs_panel_mm(q, w_in, h_in, i = 2)
  check(sprintf("panel (b)'s title %.1f mm wide, at least 2 mm narrower than its panel (%.1f mm)", mb[["title"]], mb[["panel"]]),
        mb[["title"]] <= mb[["panel"]] - 2)
}

cat("\n## p labels of the violin figures (A24, A25)\n")
check("fig_p_label(): 'p < .001' or 'p = .xxx', no leading zero, never scientific",
      identical(fig_p_label(c(1.3e-10, 0.0123, 0.30914, 0.99)), c("p < .001", "p = .012", "p = .309", "p = .990")))
# text metrics on the device the PDFs are drawn with: grid lifts text by vjust x the cap height ("M")
mm_h <- function(u) grid::convertHeight(u, "mm", valueOnly = TRUE)
mm_w <- function(u) grid::convertWidth(u, "mm", valueOnly = TRUE)
metrics <- function(size, fun) {
  f <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f, 4, 3)
  on.exit({ grDevices::dev.off(); unlink(f) })
  grid::pushViewport(grid::viewport(gp = grid::gpar(fontsize = size)))
  fun()
}
lm7 <- metrics(FIG_LABEL_SIZE * .pt, function()
  c(cap = mm_h(grid::unit(1, "strheight", "M")), asc = mm_h(grid::stringAscent("p = .001")),
    desc = mm_h(grid::stringDescent("p < .001"))))
# what reaches above y = 100 under a label: half the outline of violins and whiskers (linewidth in mm at
# 96 lwd per inch), the radius of an outlier point (size 0.4, stroke 0.5; pch 19 radius 0.375 x fontsize)
under <- max(FIG_BAR_LINEWIDTH * .pt / 96 * 25.4 / 2, (0.4 * .pt + 0.5 * .stroke / 2) * 0.375 / 72 * 25.4)
grids <- PRINT_PDFS[PRINT_PDFS$name %in% c("c10_N_fos", "c43_alpha_omega_fos", "c30_d_fos", "c23_gamma_sigma_fos"), ]
for (i in seq_len(nrow(grids))) {
  r <- grids[i, ]
  vp <- tryCatch(tar_read_raw(r$plot), error = function(e) NULL)
  if (is.null(vp)) next
  q <- relabel_print(vp, p_top = r$p_top)
  b <- ggplot_build(q)
  is_layer <- function(cl, what) which(vapply(b$plot$layers, function(l) inherits(l[[what]], cl), logical(1)))
  k <- is_layer("StatCompareMeans", "stat")
  lab <- b$data[[k]]
  vio <- b$data[[is_layer("GeomViolin", "geom")]]
  box <- b$data[[is_layer("GeomBoxplot", "geom")]]
  pp <- b$layout$panel_params[[1]]
  # in mm on the page: the panels, y = 100, the label's baseline, lowest glyph and top
  pm <- print_panels_mm(q, fig_px(r$width_mm) / FIG_DPI, fig_px(r$height_mm) / FIG_DPI)
  mpu <- min(pm$height) / diff(pp$y.range)
  y100 <- (100 - pp$y.range[1]) * mpu
  base <- y100 - lab$vjust[1] * lm7[["cap"]]
  gap <- base - lm7[["desc"]] - (y100 + under)
  room <- min(pm$height) - (base + lm7[["asc"]])
  check(sprintf("%s (%d panels, %.1f mm high): labels 'p < .001' / 'p = .xxx' at y = 100, vjust %g; data end at 100",
                r$name, nrow(pm), min(pm$height), P_LABEL_VJUST),
        nrow(lab) == nrow(pm) && all(grepl("^p (< \\.001|= \\.[0-9]{3})$", lab$label)) && all(lab$y == P_LABEL_Y) &&
          all(lab$vjust == P_LABEL_VJUST) && max(vio$y) <= 100 && max(box$ymax) <= 100 &&
          max(unlist(box$outliers), -Inf) <= 100)
  check(sprintf("... lowest glyph %.2f mm above outline and outliers (>= 1), label top %.2f mm inside the panel; scale to %d, minor grid <= 100",
                gap, room, r$p_top),
        gap >= 1 && room >= 0.3 && isTRUE(all.equal(b$layout$panel_scales_y[[1]]$limits, c(0, r$p_top))) &&
          all(pp$y$minor_breaks <= 100, na.rm = TRUE) && identical(pp$y$breaks[!is.na(pp$y$breaks)], seq(0, 100, 25)))
  if (r$name == "c10_N_fos")
    check("... the cached plot is left as it was (layers copied, not changed)",
          identical(vp$layers[[k]]$stat_params$label.y, 103))
}

cat("\n## Figure 2 layout (A25), by omega bands and by H_G bins (A32)\n")
for (nm in c("c2_3_twopart_pp", "c2_3_twopart_pp_hg")) {
  r <- PRINT_PDFS[PRINT_PDFS$name == nm, ]
  fp <- tryCatch(tar_read_raw(r$plot), error = function(e) NULL)
  if (is.null(fp)) next
  cat(nm, "\n")
  q <- print_layout(relabel_print(fp), r$name)
  w_in <- fig_px(r$width_mm) / FIG_DPI; h_in <- fig_px(r$height_mm) / FIG_DPI
  f <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f, w_in, h_in); g <- ggplotGrob(q); grDevices::dev.off(); unlink(f)
  gb <- function(n) g$grobs[[which(g$layout$name == n)]]
  leg <- gb("guide-box-bottom")
  ll <- leg$grobs[[which(leg$layout$name == "guides")]]$layout
  check("the legend below the panels (none at the right), its two keys in one row, the title 'Design' at their left",
        inherits(leg, "gtable") && inherits(gb("guide-box-right"), "zeroGrob") &&
          sum(grepl("^label", ll$name)) == 2 && length(unique(ll$t[grepl("^(key|label)", ll$name)])) == 1 &&
          ll$l[ll$name == "title"] < min(ll$l[grepl("^key", ll$name)]) && q$labels$colour == "Design")
  pm <- print_panels_mm(q, w_in, h_in)
  title_w <- metrics(FIG_BASE_SIZE, function() vapply(unlist(strsplit(levels(fp$data$part), "\n")),
                                                       function(s) mm_w(grid::stringWidth(s)), 0))
  check(sprintf("three panels of equal width (%.1f mm) at 140 x %d mm, each wider than its longest title line (%.1f mm)",
                pm$width[1], r$height_mm, max(title_w)),
        nrow(pm) == 3 && diff(range(pm$width)) < 0.01 && min(pm$width) > max(title_w) + 2 && r$height_mm <= 65 + 20)
  bands <- levels(fp$data$band)
  tick <- metrics(FIG_BASE_SIZE * 8 / 9, function()
    max(vapply(bands, function(s) mm_h(grid::stringAscent(s)) + mm_h(grid::stringDescent(s)), 0)))
  spacing <- pm$width[1] / (length(bands) - 1 + 2 * 0.6)   # n - 1 steps, and 0.6 of a step added at each end
  check(sprintf("the band labels at 45 degrees keep apart: %.2f mm between neighbours, text %.2f mm high (+0.5)",
                spacing * sin(pi / 4), tick),
        q$theme$axis.text.x$angle == 45 && spacing * sin(pi / 4) >= tick + 0.5)
  if (nm == "c2_3_twopart_pp_hg")
    check("... by H_G: the bins in the order of the omega bands after 'ω = 0', the x title H with subscript G (plotmath, bold)",
          identical(bands, c("ω = 0", HG_BAND_DISPLAY)) && is.expression(q$labels$x) &&
            identical(deparse(q$labels$x[[1]]), deparse(quote(bold(H[G] ~ "at the outbreak's start")))))
}

cat("\n## premise figure (A32)\n")
r <- PRINT_PDFS[PRINT_PDFS$name == "premise_levels_hg", ]
pp <- tryCatch(tar_read(plot_premise_levels_hg), error = function(e) NULL)
if (!is.null(pp)) {
  q <- print_layout(relabel_print(pp), r$name)
  w_in <- fig_px(r$width_mm) / FIG_DPI; h_in <- fig_px(r$height_mm) / FIG_DPI
  f <- tempfile(fileext = ".pdf"); grDevices::cairo_pdf(f, w_in, h_in); g <- ggplotGrob(q); grDevices::dev.off(); unlink(f)
  gb <- function(n) g$grobs[[which(g$layout$name == n)]]
  leg <- gb("guide-box-bottom")
  ll <- leg$grobs[[which(leg$layout$name == "guides")]]$layout
  check("the legend below the panel as in Figure 1: 'Type of contact reduction' at the left of its two keys, one row",
        inherits(leg, "gtable") && inherits(gb("guide-box-right"), "zeroGrob") && sum(grepl("^label", ll$name)) == 2 &&
          length(unique(ll$t[grepl("^(key|label)", ll$name)])) == 1 &&
          ll$l[ll$name == "title"] < min(ll$l[grepl("^key", ll$name)]) && q$labels$colour == "Type of contact reduction")
  pm <- print_panels_mm(q, w_in, h_in)
  cats <- levels(pp$data$bin)
  lab_w <- metrics(FIG_BASE_SIZE * 8 / 9, function() max(vapply(cats, function(s) mm_w(grid::stringWidth(s)), 0)))
  step <- pm$width[1] / (length(cats) - 1 + 2 * 0.6)
  check(sprintf("one panel %.1f x %.1f mm at 140 x %d mm; the seven x labels upright, %.1f mm apart for %.1f mm of text (+1)",
                pm$width[1], pm$height[1], r$height_mm, step, lab_w),
        nrow(pm) == 1 && r$height_mm == 75 && step >= lab_w + 1 && identical(cats, c("ω = 0", HG_BAND_DISPLAY)) &&
          is.expression(q$labels$x))
}

done()
