# Model figures exported by script (A34; R/18_model_figures.R, python/).
#   Rscript tests/test_model_figures.R
#   1. venv_python(): the venv's Python, or a stop with the two commands that create it.
#   2. The scripts: the schematic as Claude Science's version plus a main block; the causal loop diagram's
#      A42 changes (labels, the proposed links dashed, the key).
#   3. The exports: PDF and PNG of each, the PDFs one page, 140 mm wide, vector only.
#   4. The loop check of the causal loop diagram: 8 cycles, 6 labelled; a polarity that does
#      not match its loop's letter stops the script with an error.
source("tests/setup.R")

cat("\n## venv_python()\n")
msg <- tryCatch({ venv_python("python/.no-such-venv"); "" }, error = function(e) conditionMessage(e))
check("a missing venv stops with the two commands that create it (Python 3.14, the pinned requirements)",
      grepl("python/.no-such-venv, which is missing", msg, fixed = TRUE) && grepl("-m venv python/.venv", msg, fixed = TRUE) &&
        grepl("-m pip install -r python/requirements.txt", msg, fixed = TRUE) && grepl("3.14", msg, fixed = TRUE))
req <- readLines("python/requirements.txt")
check("python/requirements.txt pins matplotlib 3.10.9, numpy 2.4.6, networkx 3.7",
      all(c("matplotlib==3.10.9", "numpy==2.4.6", "networkx==3.7") %in% req))
check("python/.venv is ignored by git", any(trimws(readLines(".gitignore")) == "python/.venv/"))

cat("\n## the scripts\n")
src <- "reports/memo/handoff-2026-10-14/handover/A36"   # A36: signs placed, TrueType fonts (A34's versions before)
if (!file.exists(file.path(src, "model_schematic.py"))) {
  cat("Claude Science's original (reports/memo/, not deposited) not here -- skipped\n")
} else {
  orig <- readLines(file.path(src, "model_schematic.py"), encoding = "UTF-8")
  copy <- readLines("python/fig_model_schematic.py", encoding = "UTF-8")
  check("python/fig_model_schematic.py: the A36 original unchanged, then a main block",
        identical(copy[seq_along(orig)], orig) && any(grepl('^if __name__ == "__main__":', copy[-seq_along(orig)])))
}
# fig_model_cld.py departs from the A36 original since A42 (Figure 7: two node labels reworded, the links we only
# propose drawn dashed, with a key), so its A42 changes are checked instead.
cld <- readLines("python/fig_model_cld.py", encoding = "UTF-8")
node_line <- function(k) cld[grepl(sprintf('^ *"%s": *\\(', k), cld)]
check("python/fig_model_cld.py: the labels \"Tie changes chosen / by risk perception\" and \"Ties between / agents who differ / in risk perception\" (A42)",
      length(node_line("choice")) == 1 && length(node_line("bridges")) == 1 &&
        grepl('"Tie changes chosen\\nby risk perception"', node_line("choice"), fixed = TRUE) &&
        grepl('"Ties between\\nagents who differ\\nin risk perception"', node_line("bridges"), fixed = TRUE))
prop <- grep("^PROPOSED = ", cld, value = TRUE)
prop_edges <- if (length(prop) == 1) regmatches(sub("#.*", "", prop), gregexpr('\\("[a-z]+", "[a-z]+"\\)', sub("#.*", "", prop)))[[1]]
check("... PROPOSED holds exactly the two proposed links (low-risk ties -> transmission, bridging ties -> transmission), drawn dashed",
      length(prop) == 1 && length(prop_edges) == 2 &&
        setequal(prop_edges, c('("lowrisk", "transmission")', '("bridges", "transmission")')) &&
        any(grepl("if (a, b) in PROPOSED", cld, fixed = TRUE)))
check("... the key texts \"model rule or result\" and \"proposed link\"",
      any(grepl('"model rule or result"', cld, fixed = TRUE)) && any(grepl('"proposed link"', cld, fixed = TRUE)))

cat("\n## the exports\n")
ex <- tryCatch(list(schematic = tar_read(export_fig_model_schematic), cld = tar_read(export_fig_model_cld)),
               error = function(e) NULL)
if (is.null(ex)) {
  cat("export_fig_model_* not built -- skipped\n")
} else {
  check("each export: <base>.pdf and <base>.png in plots/print/",
        identical(unname(unlist(ex)), paste0("plots/print/", rep(c("fig_model_schematic", "fig_model_cld"), each = 2),
                                             c(".pdf", ".png"))) && all(file.exists(unlist(ex))))
  ck <- do.call(rbind, lapply(c(ex$schematic[1], ex$cld[1]), pdf_check))
  check(sprintf("the PDFs: one page each, 140 mm wide (%.2f and %.2f cm), no raster image",
                ck$width_cm[1], ck$width_cm[2]),
        all(ck$pages == 1) && all(abs(ck$width_cm - 14) < 0.036) && all(ck$images == 0))
  check(sprintf("... every font embedded as TrueType (A36: pdf.fonttype 42; %d and %d fonts)", ck$fonts[1], ck$fonts[2]),
        all(ck$fonts > 0) && all(ck$fonts == ck$fonts_embedded) &&
          all(vapply(c(ex$schematic[1], ex$cld[1]), function(f) grepl("/FontFile2", pdf_text(f), fixed = TRUE, useBytes = TRUE),
                     logical(1))))
}

cat("\n## the loop check\n")
py <- tryCatch(venv_python(), error = function(e) NULL)
if (is.null(py)) {
  cat("python/.venv missing -- skipped\n")
} else {
  out <- system2(py, c("-c", shQuote("import sys; sys.path.insert(0, 'python'); import fig_model_cld as c; print(c.check_loops(), len(c.LOOPS))")),
                 stdout = TRUE, stderr = TRUE)
  check("check_loops(): 8 cycles in the edge list, 6 of them labelled loops, every polarity as its letter says",
        identical(trimws(out), "8 6"))
  bad <- tempfile(fileext = ".py")
  x <- readLines("python/fig_model_cld.py", encoding = "UTF-8")
  i <- grep('("choice", "homophily", "+", 0.0)', x, fixed = TRUE)
  x[i] <- sub('("choice", "homophily", "+", 0.0)', '("choice", "homophily", "-", 0.0)', x[i], fixed = TRUE)
  writeLines(x, bad, useBytes = TRUE)
  res <- suppressWarnings(system2(py, c(shQuote(bad), shQuote(file.path(tempdir(), "bad_cld"))), stdout = TRUE, stderr = TRUE))
  check("... one link's polarity flipped (choice -> homophily): the script exits with an error and draws nothing",
        length(i) == 1 && !is.null(attr(res, "status")) && attr(res, "status") != 0 &&
          any(grepl("does not match its label", res)) && !file.exists(file.path(tempdir(), "bad_cld.pdf")))
  unlink(bad)
}

done()
