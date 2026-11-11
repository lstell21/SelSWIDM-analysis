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
  "Health behavior homophily\nat time step 9" = "Health behavior homophily\nat time step 30")
# Values of a discrete scale (legend keys): the arms of the paired batch.
PRINT_LEVEL_MAP <- c(static = "frozen", dynamic = "adapting")

# Applies both maps to one ggplot; returns the plot and the changes made.
relabel_gg <- function(p, part = "") {
  changes <- NULL
  lb <- p$labels
  new <- list()
  for (k in names(lb)) {
    v <- lb[[k]]
    if (is.character(v) && length(v) == 1 && v %in% names(PRINT_LABEL_MAP)) {
      new[[k]] <- unname(PRINT_LABEL_MAP[[v]])
      changes <- rbind(changes, data.frame(part = part, element = paste(k, "title"), old = v, new = new[[k]]))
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
  attr(p, "print_changes") <- changes
  p
}

# The same for a patchwork, part by part.
relabel_print <- function(p) {
  if (inherits(p, "patchwork")) {
    changes <- NULL
    for (i in seq_along(p)) {
      q <- relabel_gg(p[[i]], part = paste("panel", i))
      changes <- rbind(changes, attr(q, "print_changes"))
      attr(q, "print_changes") <- NULL
      p[[i]] <- q
    }
    attr(p, "print_changes") <- changes
    return(p)
  }
  relabel_gg(p)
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
  height_mm = c(62, 65, 60, 62, 65, 65, 55, 55, 55, 55, 55, 140, 55, 160, 55, 55, 65),
  appendix = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE,
               TRUE),
  stringsAsFactors = FALSE)

print_pdf_path <- function(name, appendix) paste0(if (appendix) "plots/print/appendix/" else "plots/print/", name, ".pdf")

# Writes the relabelled plot as a vector PDF at the PNG's size (width and height
# in px at FIG_DPI, as export_plots() takes them); returns the path.
export_print_pdf <- function(plot, name, width, height, is_appendix = FALSE) {
  path <- print_pdf_path(name, is_appendix)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  p <- relabel_print(plot)
  grDevices::cairo_pdf(path, width = width / FIG_DPI, height = height / FIG_DPI, onefile = TRUE)
  print(p)
  grDevices::dev.off()
  path
}

# The label changes the export applies, one row per change.
print_label_changes <- function(plots) {
  do.call(rbind, lapply(names(plots), function(nm) {
    ch <- attr(relabel_print(plots[[nm]]), "print_changes")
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
