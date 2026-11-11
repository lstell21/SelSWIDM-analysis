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
paths <- c(mapply(print_pdf_path, PRINT_PDFS$name, PRINT_PDFS$appendix, USE.NAMES = FALSE),
           "plots/print/mech_h3_new_ties.pdf")
check(sprintf("all %d figure files exist", length(paths)), all(file.exists(paths)))
if (all(file.exists(paths))) {
  ck <- do.call(rbind, lapply(paths, pdf_check))
  check("each is a one-page PDF with every font embedded", all(ck$pages == 1) && all(ck$fonts == ck$fonts_embedded))
  # the PNG export's size: fig_px(mm) at FIG_DPI; cairo writes the page size in whole points (1 pt = 0.035 cm)
  w <- fig_px(c(PRINT_PDFS$width_mm, 140)) / FIG_DPI * 2.54; h <- fig_px(c(PRINT_PDFS$height_mm, 70)) / FIG_DPI * 2.54
  check("each at its print size (the PNG export's width and height, within one point)",
        all(abs(ck$width_cm - w) < 0.036) && all(abs(ck$height_cm - h) < 0.036))
  ch <- tryCatch(tar_read(print_label_changes_tab), error = function(e) NULL)
  check("the label changes include Figure 1's legend and the paired batch's arms",
        !is.null(ch) && any(ch$figure == "c1_3_change_homophily_both" & ch$new == "Type of contact reduction") &&
          any(ch$figure == "p3_b51_alpha_bins_by_gamma" & ch$new == "frozen, adapting"))
  # A24
  ras <- c(PRINT_PDFS$raster, FALSE)
  check("raster content only in the four scatter plots (b11, b12, b31, b32), each under 1 MB",
        all((ck$images > 0) == ras) && all(ck$size_kb[ras] < 1024))
  check("Figure 2: x 'Pre-existing homophily (ω)', key 'design without pre-existing homophily (ω = 0)', text 'ω = 0 design'",
        !is.null(ch) && all(c("Pre-existing homophily (ω)", "design without pre-existing\nhomophily (ω = 0)", "ω = 0 design") %in%
                               ch$new[ch$figure == "c2_3_twopart_pp"]))
  check("c43: the last alpha column reads 'α = 0.8–0.9'",
        !is.null(ch) && any(ch$figure == "c43_alpha_omega_fos" & ch$new == "α = 0.8–0.9"))
  check("p labels in the four violin grids (c2_final_size and w0_c2_final_size carry none: show_p = FALSE)",
        !is.null(ch) && setequal(ch$figure[ch$element == "p labels"],
                                 c("c10_N_fos", "c43_alpha_omega_fos", "c30_d_fos", "c23_gamma_sigma_fos")))
}

cat("\n## p labels of the violin figures (A24)\n")
check("fig_p_label(): 'p < .001' or 'p = .xxx', no leading zero, never scientific",
      identical(fig_p_label(c(1.3e-10, 0.0123, 0.30914, 0.99)), c("p < .001", "p = .012", "p = .309", "p = .990")))
vp <- tryCatch(tar_read(plot_app_c10), error = function(e) NULL)
if (!is.null(vp)) {
  b <- ggplot_build(relabel_print(vp, p_top = 112))
  k <- which(vapply(b$plot$layers, function(l) inherits(l$stat, "StatCompareMeans"), logical(1)))
  lab <- b$data[[k]]
  vio <- b$data[[which(vapply(b$plot$layers, function(l) inherits(l$geom, "GeomViolin"), logical(1)))]]
  box <- b$data[[which(vapply(b$plot$layers, function(l) inherits(l$geom, "GeomBoxplot"), logical(1)))]]
  check("... drawn on c10 (six panels): the format, lower edge at 102 above violins and whiskers (<= 100), scale to 112",
        nrow(lab) == 6 && all(grepl("^p (< \\.001|= \\.[0-9]{3})$", lab$label)) && all(lab$y == 102) &&
          all(lab$vjust == 0) && max(vio$y) <= 100 && max(box$ymax) <= 100 &&
          isTRUE(all.equal(b$layout$panel_scales_y[[1]]$limits, c(0, 112))))
  check("... the cached plot is left as it was (layers copied, not changed)",
        identical(vp$layers[[k]]$stat_params$label.y, 103))
}

done()
