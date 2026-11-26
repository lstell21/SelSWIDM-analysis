# The paired batch in scope "all" only (A37, 26 Nov 2026).   Rscript tests/test_scope.R
#   1. The pipelines of both scopes: "paper" has none of the paired batch's targets and no command that names it;
#      "all" adds them and its shared commands are those of before A37.
#   2. "paper" needs no paired data: no target depends on the readers of data/rerun/paired, no file target lies there.
#   3. The writers without and with the paired batch: keys and comments (with it, the text of before A37).
#   4. The macro files as built: the paired batch's keys and comments only in scope "all".
source("tests/setup.R")

PAIRED_ONLY <- c("manifest_p3", "check_layout_p3", "ss_data_p3_filtered", "ss_data_p3_complete", "rs_data_p3_filtered",
                 "check_paired_start_p3", "paired_p3", "placebo_p3", "alpha_bins_p3", "plot_alpha_bins_p3",
                 "export_plot_alpha_bins_p3", "model_p3", "omega_gradient_p3", "twopart_p3", "check_p3", "plot_c1_p3",
                 "export_plot_c1_p3", "ame_pp_phase3", "pdf_alpha_bins_p3")
# tar_manifest() and tar_network() run the pipeline script in a new R process, which reads SELCOR_SCOPE
in_scope_of <- function(scope, expr) {
  old <- Sys.getenv("SELCOR_SCOPE", NA)
  Sys.setenv(SELCOR_SCOPE = scope)
  on.exit(if (is.na(old)) Sys.unsetenv("SELCOR_SCOPE") else Sys.setenv(SELCOR_SCOPE = old))
  expr
}
manifest_of <- function(scope) in_scope_of(scope, tar_manifest(fields = c("name", "command", "format")))

cat("\n## 1. the pipelines of both scopes\n")
mp <- manifest_of("paper"); ma <- manifest_of("all")
check(sprintf("scope \"paper\": %d targets, none of the paired batch's %d; no command names p3 or paired",
              nrow(mp), length(PAIRED_ONLY)),
      !any(PAIRED_ONLY %in% mp$name) && !any(grepl("p3|paired", mp$command)))
check(sprintf("scope \"all\": %d targets, the paper's and %d more, among them the paired batch's %d",
              nrow(ma), nrow(ma) - nrow(mp), length(PAIRED_ONLY)),
      all(mp$name %in% ma$name) && all(PAIRED_ONLY %in% ma$name))
cmd <- function(m, n) gsub("\\s+", " ", m$command[m$name == n])   # the manifest wraps long commands
check("... the shared targets take the paired batch in \"all\" only (exclusion, data checks, run counts, precision, stats, AMEs)",
      grepl("paired = ss_data_p3_complete, tie1", cmd(ma, "exclusion_by_alpha"), fixed = TRUE) &&
        grepl("paired_start = check_paired_start_p3, frozen = check_p3", cmd(ma, "data_check_results"), fixed = TRUE) &&
        grepl("paired = ss_data_p3_complete", cmd(ma, "batch_macros"), fixed = TRUE) &&
        startsWith(cmd(ma, "precision"), "precision_table(ame_pp_table, paired_p3,") &&
        grepl("placebo_p3 = placebo_p3", cmd(ma, "stats_values"), fixed = TRUE) &&
        grepl("ame_pp_omega0, ame_pp_phase3)", cmd(ma, "ame_pp_table"), fixed = TRUE) &&
        startsWith(cmd(mp, "precision"), "precision_table(ame_pp_table, NULL,") &&
        grepl("ame_pp_omega0)$", cmd(mp, "ame_pp_table")))

cat("\n## 2. scope \"paper\" needs no paired data\n")
net <- in_scope_of("paper", tar_network(targets_only = FALSE, reporter = "silent"))
readers <- c("read_ss_data_p3", "read_rs_data_p3", "check_paired_start", "check_static_frozen", "plot_homophily_dynamic_arm")
check("no target of \"paper\" depends on a reader of the paired batch (tar_network)",
      !any(net$edges$from %in% readers & net$edges$to %in% mp$name) &&
        !any(net$vertices$name[net$vertices$type == "stem"] %in% PAIRED_ONLY))
meta <- tar_meta(fields = c("format", "path"), targets_only = TRUE)
paths <- unlist(meta$path[meta$name %in% mp$name[mp$format == "file"]])
check(sprintf("no file target of \"paper\" lies under data/rerun/paired (%d paths)", length(paths)),
      length(paths) > 0 && !any(grepl("data/rerun/paired", gsub("\\\\", "/", paths), fixed = TRUE)))

cat("\n## 3. the writers without and with the paired batch\n")
ex_tab <- function(b) do.call(rbind, lapply(b, function(x) data.frame(batch = x, bin = EXCLUSION_BINS[1:7], alpha_from = (0:6) / 10,
                                                                       n = 100, excluded_pct = c(0, 0, 1, 2, 6, 30, 50))))
above <- function(p) rbind(data.frame(figure = "Figure S11", gamma_band = "0.10-0.15", n_band = 10, n_above = 1),
                           if (p) data.frame(figure = "Figure 4", gamma_band = "0.100-0.125", n_band = 10, n_above = 2))
excl <- function(p) {
  b <- c("main", "w0", if (p) "paired", "tie1", "tie2"); t <- ex_tab(b)
  f <- tempfile(fileext = ".tex"); on.exit(unlink(f))
  write_exclusion_macros(t, above(p), shading_bounds(t, c(main = 0.9, w0 = 0.9, if (p) c(paired = 0.9))), f)
  readLines(f)
}
e0 <- excl(FALSE); e1 <- excl(TRUE)
check("write_exclusion_macros() without the paired batch: no key and no comment of it or of its Figure 4",
      !any(grepl("paired|fig4", e0)) && !any(grepl("Figures 3, 4|S11 and 4", e0)) &&
        any(e0 == "% Keys <batch>-<bin>: batches main, w0 (omega = 0), tie1, tie2 (first and second tie-level batch);") &&
        any(e0 == "% shade-end-<batch> (main, w0): where the alpha bins of Figure S11 end. One decimal."))
check("... with it: its keys, and the comments of before A37 word for word",
      all(c("% Keys <batch>-<bin>: batches main, w0 (omega = 0), paired, tie1, tie2 (first and second tie-level batch);",
            "% Keys above09-s11-<gamma band>, above09-fig4-<gamma band> and the totals above09-s11, above09-fig4:",
            "% connected runs with alpha > 0.9, which the alpha bins of Figures S11 and 4 leave out, in \\num{}.",
            "% Keys shade-<batch> (main, w0, paired, tie1, tie2): where the shaded alpha region of Figures 3, 4, S11 and the",
            "% shade-end-<batch> (main, w0, paired): where the alpha bins of Figures S11 and 4 end. One decimal.") %in% e1) &&
        any(grepl("excl@paired-a0", e1, fixed = TRUE)) && any(grepl("excl@above09-fig4\\endcsname", e1, fixed = TRUE)) &&
        identical(setdiff(e0[-2], e1[-2]), e0[c(3, 6:8, 10)]))
bm <- function(p) {
  b <- list(main = data.frame(nb.N = 80, net.pathlength.pre.epidemic.av = c(3, 150)),
            paired = if (p) data.frame(nb.N = 80, net.pathlength.pre.epidemic.av = 3),
            tie1 = data.frame(nb.N = 240, net.pathlength.pre.epidemic.av = 3))
  f <- tempfile(fileext = ".tex"); on.exit(unlink(f))
  write_batch_macros(b, data.frame(nb.selective = "selective"), list(share_above_015 = 0.8), data.frame(n = 1, cut = 0.5), f)
  readLines(f)
}
b0 <- bm(FALSE); b1 <- bm(TRUE)
check("write_batch_macros(): the batch list of the comment without and with the paired batch (with: as before A37)",
      any(b0 == "% -excluded-pct (one decimal, no % sign), -analyzed; batches main, w0 (omega = 0), tie1, tie2.") &&
        any(b1 == "% -excluded-pct (one decimal, no % sign), -analyzed; batches main, w0 (omega = 0), paired, tie1, tie2.") &&
        !any(grepl("paired", b0)) && sum(grepl("batch@paired-", b1, fixed = TRUE)) == 5)
pr_rows <- function(keys) list(rows = data.frame(key = keys, unit = "pp", half_width = 1),
                               batch_max = data.frame(key = keys[1], half_width = 1), band_max = data.frame(key = keys[1], half_width = 1))
pm <- function(keys) { f <- tempfile(fileext = ".tex"); on.exit(unlink(f)); write_precision_macros(pr_rows(keys), f); readLines(f) }
p0 <- pm(c("fs-w1", "to-w0-unadj")); p1 <- pm(c("fs-w1", "p3-delta"))
check("write_precision_macros(): p3-delta in the comment only with its row (with it: as before A37)",
      p0[3] == "% Keys: the AME keys of reports/ame_pp.csv (pp, two decimals);" &&
        p1[3] == "% Keys: the AME keys of reports/ame_pp.csv (pp, two decimals); p3-delta (paired batch, difference in mean Delta);")
inv <- tibble::tibble(id = c("main | a | final", "phase3 frozen | s alone | final"), key = c("k1", "p3-frozen"),
                      model_target = c("test_c3", "placebo_p3"), location = "x", statement = c("s1", "s2"), b_printed = "0")
res <- function(ids) data.frame(key = ids, ame_pp = 1, lo = 0, hi = 2, n = 10, part = "final", conditioning = "c", b_model = 0.1)
prev0 <- tibble::tibble(location = character(), statement = character(), column = character(), prev_id = character())
a0 <- ame_table(inv, prev0, res("main | a | final"))
a1 <- ame_table(inv, prev0, res("main | a | final"), res("phase3 frozen | s alone | final"))
check("ame_table(): the paired batch's statements only with its results (ame_pp_phase3); a missing other effect still stops",
      identical(a0$key, "k1") && identical(a1$key, c("k1", "p3-frozen")) &&
        inherits(tryCatch(ame_table(inv, prev0, res("phase3 frozen | s alone | final")), error = identity), "error"))
st <- function(tg) stats_table(tg, STATS_SPEC[STATS_SPEC$key %in% c("p3-delta-p", "burnin-all-degree"), ])
bmc <- data.frame(scope = "all", quantity = "degree", mean_change = 0.1, batch = "main", N = 80, alpha_bin = "[0,0.1]")
check("stats_table(): the paired batch's keys only with its targets; any other missing target stops",
      identical(st(list(burn_in_max_cells = bmc))$key, "burnin-all-degree") &&
        identical(st(list(burn_in_max_cells = bmc, paired_p3 = list(welch = list(p = 0.5))))$key, c("p3-delta-p", "burnin-all-degree")) &&
        inherits(tryCatch(st(list(paired_p3 = list(welch = list(p = 0.5)))), error = identity), "error"))

cat("\n## 4. the macro files as built\n")
files <- c("exclusion_macros", "batch_macros", "precision_macros", "stats_macros", "ame_pp_macros")
txt <- setNames(lapply(sprintf("reports/%s.tex", files), readLines, encoding = "UTF-8"), files)
has_paired <- vapply(txt, function(x) any(grepl("paired|@p3-|@placebo-|fig4|S11 and 4|Figures 3, 4", x)), logical(1))
check(sprintf("%s: the paired batch's keys and comments %s", paste(files, collapse = ", "),
              if (scope_all) "in each (scope \"all\")" else "in none (scope \"paper\")"),
      all(has_paired == scope_all))

done()
