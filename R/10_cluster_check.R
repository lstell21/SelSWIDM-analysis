# Cluster check (task A16, 3 Nov 2026): exa80 against EX-A at N = 80.
#
# exa80 ran on 3 Nov on the AI-Lab cluster (Slurm) with exactly EX-A's options
# at N = 80, 300 runs. The runs are unseeded, so the check is distributional.
# Rule as for the exploratory data: everything pooled over s; nothing split by
# s or by omega; no regression with an outcome. Data: exa80.tgz from
# selcor-handoff/exploratory-data/, unpacked under data/exploratory/exa80/, so
# exploratory_manifest() lists its files; exa80_guard() stops the pipeline when
# their content differs from what was unpacked on 3 Nov.
#
# Comparisons, fixed before looking at the data (A16, step 4), exa80 against
# EX-A at N = 80, differences exa80 - EX-A:
#   (a) share excluded as disconnected, overall and in the alpha bands [0, 0.6],
#       (0.6, 0.9], (0.9, 1];
#   among connected runs: (b) final size (KS; difference of means with 95 % CI),
#   (c) take-off share (difference with 95 % CI), (d) pre-outbreak mean degree,
#   clustering and risk-perception assortativity (KS; difference of means),
#   (e) rounds to the end of the outbreak (KS).
# Tests: shares by Fisher's exact test, with Newcombe's hybrid score interval
# for the difference; means by Welch's t-test; distributions by the two-sample
# Kolmogorov-Smirnov test (asymptotic p, conservative with ties). Holm over all
# 14 p-values; the check passes if every Holm-adjusted p is at least 0.05.

EXA80_ROOT    <- paste0(EXPLORATORY_ROOT, "exa80/")
CC_N          <- 80
CC_ALPHA_BANDS <- list("[0, 0.6]" = c(-Inf, 0.6), "(0.6, 0.9]" = c(0.6, 0.9), "(0.9, 1]" = c(0.9, Inf))
CC_COLS <- c("nb.alpha", "nb.omega", "nb.gamma", "nb.sigma", "nb.d", "nb.selective", "nb.N",
             "net.pathlength.pre.epidemic.av", "net.degree.pre.epidemic.av", "net.clustering.pre.epidemic.av",
             "net.assortativity.risk.perception.pre.epidemic", "net.dynamic.pct.rec", "net.dynamic.epidemic.duration")
CC_PARAMS <- c(alpha = "nb.alpha", omega = "nb.omega", gamma = "nb.gamma", sigma = "nb.sigma", d = "nb.d")
CC_BATCHES <- c(exa80 = "exa80", ex_a = "EX-A")
# batch-info lines that may differ: the options the task expects to differ,
# the provenance lines, and the N grid (EX-A ran every N; it is restricted to
# N = 80 here)
CC_EXPECTED_DIFF <- c("shards", "platform", "jvm options")
CC_PROVENANCE    <- c("started", "finished", "git commit", "bundle", "jar", "jar built from", "command",
                      "exploratory arm", "final batch", "bundle jar", "java runtime", "shards from", "slurm job")
CC_BY_DESIGN     <- "ngrid"
# MD5 of the exa80 files the pipeline reads (path relative to EXA80_ROOT and
# md5 per file, one line each, sorted), when they were unpacked on 3 Nov
EXA80_MD5 <- "14683482dd0de3c14ba33aec53dab5b6"   # 33 files: 16 x (summary, config), batch-info


# data ----

exa80_files_md5 <- function(manifest, root = EXA80_ROOT) {
  files <- sort(manifest$path[startsWith(manifest$path, root)])
  if (length(files) == 0) return(NA_character_)
  lines <- paste(substring(files, nchar(root) + 1), unname(tools::md5sum(files)))
  f <- tempfile()
  on.exit(unlink(f))
  writeLines(lines, f)
  unname(tools::md5sum(f))
}

# NULL while exa80 is not unpacked; stops when its files changed.
exa80_guard <- function(manifest, root = EXA80_ROOT, expected = EXA80_MD5) {
  got <- exa80_files_md5(manifest, root)
  if (is.na(got)) return(NULL)
  if (got != expected) {
    stop("exa80: the files under ", root, " differ from those unpacked on 3 Nov (md5 ", got, ", expected ",
         expected, "). Unpack exa80.tgz again or update EXA80_MD5 deliberately.", call. = FALSE)
  }
  got
}

# Both batches at N = CC_N, the columns of the check, with `excluded` and
# `takeoff` as in the pipeline.
read_cluster_check <- function(manifest, guard, root = EXPLORATORY_ROOT) {
  if (is.null(guard)) return(NULL)
  lapply(CC_BATCHES, function(b) {
    d <- read_and_merge_csvs("simulation-summary.csv", paste0(root, b, "/split"))
    d <- d[d$nb.N == CC_N, intersect(CC_COLS, names(d))]
    d$excluded <- d$net.pathlength.pre.epidemic.av >= 100
    d$takeoff  <- d$net.dynamic.pct.rec > TAKEOFF_PCT
    d
  })
}


# settings ----

# The cluster job's directory in batch-info's command and jar paths
# (/home/<user>/.../jobs/<job id>) is written as "<job dir>" in the reports
# (A38: the repository is public); the files after it stay as they are.
JOB_DIR_PATTERN <- "/home/[^ ]*/jobs/[0-9a-f-]{36}"
mask_job_dir <- function(x) gsub(JOB_DIR_PATTERN, "<job dir>", x)
mask_job_dir_df <- function(d) { d[] <- lapply(d, function(v) if (is.character(v)) mask_job_dir(v) else v); d }

read_batch_info <- function(path) {
  l <- grep(" : ", readLines(path), value = TRUE, fixed = TRUE)
  setNames(trimws(sub("^[^:]+: ", "", l)), trimws(sub(" *:.*$", "", l)))
}

# nb.* settings of every shard at N (CC_N here; R/11_robustness.R passes its
# own); stops if the shards of one batch differ in anything but nb.n (their
# share of the runs).
read_nb_config <- function(batch, root = EXPLORATORY_ROOT, N = CC_N) {
  files <- list.files(paste0(root, batch, "/split"), pattern = "^config\\.properties$", recursive = TRUE,
                      full.names = TRUE)
  files <- files[grepl(sprintf("/n%d-s[0-9]+/", N), files)]
  kv <- lapply(files, function(f) {
    l <- trimws(grep("^nb\\.", readLines(f), value = TRUE))
    setNames(trimws(sub("^[^=]+=", "", l)), sub("=.*$", "", l))
  })
  rest <- lapply(kv, function(x) x[names(x) != "nb.n"])
  if (!all(vapply(rest, identical, logical(1), rest[[1]]))) stop("the shards of ", batch,
                                                                     " differ in their nb.* settings", call. = FALSE)
  list(settings = rest[[1]], runs = sum(as.integer(vapply(kv, `[[`, "", "nb.n"))), shards = length(files))
}

cluster_check_settings <- function(data, root = EXPLORATORY_ROOT) {
  info <- lapply(CC_BATCHES, function(b) read_batch_info(paste0(root, b, "/batch-info.txt")))
  keys <- union(names(info$ex_a), names(info$exa80))
  opt <- data.frame(option = keys, exa80 = unname(info$exa80[keys]), ex_a = unname(info$ex_a[keys]))
  same <- !is.na(opt$exa80) & !is.na(opt$ex_a) & opt$exa80 == opt$ex_a
  opt$status <- ifelse(same, "identical",
                ifelse(opt$option %in% CC_EXPECTED_DIFF, "differs (expected: shards, platform, JVM options)",
                ifelse(opt$option %in% CC_PROVENANCE, "differs (provenance)",
                ifelse(opt$option %in% CC_BY_DESIGN, "differs (by design: exa80 has N = 80 only)",
                       "differs (NOT expected)"))))
  cfg <- lapply(CC_BATCHES, read_nb_config, root = root)
  ck <- union(names(cfg$exa80$settings), names(cfg$ex_a$settings))
  cfg_diff <- ck[!mapply(identical, cfg$exa80$settings[ck], cfg$ex_a$settings[ck])]
  # drawn parameters: configured range and the observed one, all runs
  par <- do.call(rbind, lapply(names(CC_PARAMS), function(p) {
    v <- CC_PARAMS[[p]]
    rng <- function(b) paste0("U[", cfg[[b]]$settings[[paste0(v, ".random.min")]], ", ",
                              cfg[[b]]$settings[[paste0(v, ".random.max")]], "]")
    data.frame(item = p, configured_exa80 = rng("exa80"), configured_ex_a = rng("ex_a"),
               exa80_min = min(data$exa80[[v]]), exa80_max = max(data$exa80[[v]]), exa80_mean = mean(data$exa80[[v]]),
               ex_a_min = min(data$ex_a[[v]]), ex_a_max = max(data$ex_a[[v]]), ex_a_mean = mean(data$ex_a[[v]]))
  }))
  fixed <- function(b) {
    s <- cfg[[b]]$settings
    sel <- tolower(as.character(data[[b]]$nb.selective)) %in% c("true", "selective")
    c("s share (%)" = 100 * mean(sel), "N" = as.numeric(s[["nb.N"]]),
      "encounters (nb.phi x (N - 1))" = as.numeric(s[["nb.phi"]]) * (as.numeric(s[["nb.N"]]) - 1),
      "burn-in cap (nb.zeta)" = as.numeric(s[["nb.zeta"]]), "runs" = nrow(data[[b]]),
      "runs in the config files (nb.n)" = cfg[[b]]$runs, "shards at N = 80" = cfg[[b]]$shards)
  }
  fx <- data.frame(item = names(fixed("exa80")), exa80 = unname(fixed("exa80")), ex_a = unname(fixed("ex_a")))
  ok <- !any(opt$status == "differs (NOT expected)") && length(cfg_diff) == 0 &&
    all(par$configured_exa80 == par$configured_ex_a) &&
    all(fx$exa80[fx$item %in% c("N", "encounters (nb.phi x (N - 1))", "burn-in cap (nb.zeta)")] ==
          fx$ex_a[fx$item %in% c("N", "encounters (nb.phi x (N - 1))", "burn-in cap (nb.zeta)")])
  list(options = opt, config_keys = length(ck), config_diff = cfg_diff, params = par, fixed = fx, ok = ok)
}


# tests ----

# Newcombe's hybrid score interval (method 10, Newcombe 1998) for p1 - p2, from
# the Wilson intervals of both shares (wilson_pct(), R/09_exploratory.R); in pp.
newcombe_diff_pp <- function(x1, n1, x2, n2) {
  p1 <- x1 / n1; p2 <- x2 / n2
  w1 <- wilson_pct(x1, n1) / 100; w2 <- wilson_pct(x2, n2) / 100
  d <- p1 - p2
  100 * c(estimate = d,
          lo = d - sqrt((p1 - w1[["lo"]])^2 + (w2[["hi"]] - p2)^2),
          hi = d + sqrt((w1[["hi"]] - p1)^2 + (p2 - w2[["lo"]])^2))
}

cc_row <- function(comparison, quantity, test, value, n1, n2, v1, v2, diff = NA_real_, lo = NA_real_,
                   hi = NA_real_, statistic = NA_real_, p) {
  data.frame(comparison = comparison, quantity = quantity, test = test, value = value, n_exa80 = n1, n_ex_a = n2,
             exa80 = v1, ex_a = v2, difference = diff, ci_lo = lo, ci_hi = hi, statistic = statistic, p = p)
}

cc_share <- function(comparison, quantity, x1, x2) {
  nd <- newcombe_diff_pp(sum(x1), length(x1), sum(x2), length(x2))
  ft <- fisher.test(matrix(c(sum(x1), length(x1) - sum(x1), sum(x2), length(x2) - sum(x2)), 2))
  cc_row(comparison, quantity, "Fisher exact; Newcombe CI (pp)", "%", length(x1), length(x2),
         100 * mean(x1), 100 * mean(x2), nd[["estimate"]], nd[["lo"]], nd[["hi"]], unname(ft$estimate), ft$p.value)
}

cc_mean <- function(comparison, quantity, x1, x2) {
  tt <- t.test(x1, x2)
  cc_row(comparison, quantity, "Welch t", "mean", length(x1), length(x2), mean(x1), mean(x2),
         mean(x1) - mean(x2), tt$conf.int[1], tt$conf.int[2], unname(tt$statistic), tt$p.value)
}

cc_ks <- function(comparison, quantity, x1, x2) {
  ks <- suppressWarnings(ks.test(x1, x2))   # ties: the asymptotic p, conservative
  cc_row(comparison, quantity, "Kolmogorov-Smirnov", "median", length(x1), length(x2), median(x1), median(x2),
         median(x1) - median(x2), statistic = unname(ks$statistic), p = ks$p.value)
}

# `bands`: the alpha bands of (a); R/11_robustness.R drops (0.9, 1], empty at
# alpha <= 0.9.
cluster_check_tests <- function(data, bands = CC_ALPHA_BANDS) {
  a <- data$exa80; b <- data$ex_a
  ca <- a[!a$excluded, ]; cb <- b[!b$excluded, ]
  fin <- function(x) x[is.finite(x)]
  rows <- list(cc_share("a", "excluded as disconnected, all runs", a$excluded, b$excluded))
  for (band in names(bands)) {
    r <- bands[[band]]
    ka <- a$nb.alpha > r[1] & a$nb.alpha <= r[2]; kb <- b$nb.alpha > r[1] & b$nb.alpha <= r[2]
    rows <- c(rows, list(cc_share("a", paste0("excluded as disconnected, alpha ", band), a$excluded[ka], b$excluded[kb])))
  }
  rows <- c(rows, list(
    cc_ks("b", "final size (%), connected", ca$net.dynamic.pct.rec, cb$net.dynamic.pct.rec),
    cc_mean("b", "final size (%), connected", ca$net.dynamic.pct.rec, cb$net.dynamic.pct.rec),
    cc_share("c", "take-off (> 10 % infected), connected", ca$takeoff, cb$takeoff)))
  pre <- c("mean degree" = "net.degree.pre.epidemic.av", "clustering" = "net.clustering.pre.epidemic.av",
           "risk-perception assortativity" = "net.assortativity.risk.perception.pre.epidemic")
  for (q in names(pre)) {
    x1 <- fin(ca[[pre[[q]]]]); x2 <- fin(cb[[pre[[q]]]])
    rows <- c(rows, list(cc_ks("d", paste0("pre-outbreak ", q, ", connected"), x1, x2),
                         cc_mean("d", paste0("pre-outbreak ", q, ", connected"), x1, x2)))
  }
  rows <- c(rows, list(cc_ks("e", "rounds to the end of the outbreak, connected", ca$net.dynamic.epidemic.duration,
                             cb$net.dynamic.epidemic.duration)))
  out <- do.call(rbind, rows)
  out$p_holm <- p.adjust(out$p, "holm")
  rownames(out) <- NULL
  out
}

cluster_check_exa80 <- function(data) {
  if (is.null(data)) return(NULL)
  results <- cluster_check_tests(data)
  list(settings = cluster_check_settings(data), results = results,
       consistent = all(results$p_holm >= 0.05), min_p_holm = min(results$p_holm))
}


# outputs ----

write_cluster_check_csv <- function(cc, path = "reports/cluster_check_exa80.csv") {
  if (is.null(cc)) return(NULL)
  s <- cc$settings
  num <- function(x) as.character(x)
  set <- rbind(
    data.frame(section = "settings: batch-info", item = s$options$option, exa80 = s$options$exa80,
               ex_a = s$options$ex_a, status = s$options$status),
    data.frame(section = "settings: nb.* keys in config.properties (all shards, except nb.n)", item = "keys compared",
               exa80 = num(s$config_keys), ex_a = num(s$config_keys),
               status = if (length(s$config_diff)) paste("differ:", paste(s$config_diff, collapse = ", ")) else "identical"),
    do.call(rbind, lapply(seq_len(nrow(s$params)), function(i) {
      p <- s$params[i, ]
      data.frame(section = "settings: drawn parameters, all runs", item = paste(p$item, c("configured", "min", "max", "mean")),
                 exa80 = c(p$configured_exa80, num(c(p$exa80_min, p$exa80_max, p$exa80_mean))),
                 ex_a = c(p$configured_ex_a, num(c(p$ex_a_min, p$ex_a_max, p$ex_a_mean))),
                 status = c(if (p$configured_exa80 == p$configured_ex_a) "identical" else "differs", "", "", ""))
    })),
    data.frame(section = "settings: fixed and counted", item = s$fixed$item, exa80 = num(s$fixed$exa80),
               ex_a = num(s$fixed$ex_a), status = ifelse(s$fixed$exa80 == s$fixed$ex_a, "identical", "differs")))
  r <- cc$results
  res <- data.frame(section = paste0("comparison (", r$comparison, ")"), item = r$quantity,
                    exa80 = num(r$exa80), ex_a = num(r$ex_a), status = "")
  res <- cbind(res, r[, c("test", "value", "n_exa80", "n_ex_a", "difference", "ci_lo", "ci_hi", "statistic", "p", "p_holm")])
  set[setdiff(names(res), names(set))] <- NA
  verdict <- data.frame(section = "verdict", item = "every Holm-adjusted p >= 0.05",
                        exa80 = if (cc$consistent) "consistent" else "not consistent", ex_a = NA,
                        status = paste("smallest Holm-adjusted p:", num(cc$min_p_holm)))
  verdict[setdiff(names(res), names(verdict))] <- NA
  write.csv(mask_job_dir_df(rbind(set, res, verdict)), path, row.names = FALSE, na = "")
  path
}

write_cluster_check_md <- function(cc, path = "reports/cluster_check_exa80.md") {
  if (is.null(cc)) return(NULL)
  s <- cc$settings; r <- cc$results
  f <- function(x, d = 2) ifelse(is.na(x), "", trimws(formatC(x, format = "f", digits = d)))
  # fixed and counted settings: s share one decimal, encounters two, counts without decimals
  fx <- function(x) ifelse(s$fixed$item == "s share (%)", f(x, 1), ifelse(startsWith(s$fixed$item, "encounters"), f(x, 2),
                                                                            sprintf("%d", as.integer(round(x)))))
  fp <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
  info <- s$options
  lines <- c(
    "# Cluster check: exa80 against EX-A at N = 80",
    "",
    paste("Generated by target cluster_check_md of SelSWIDM-analysis (R/10_cluster_check.R). Do not edit: rerun the",
          "pipeline. Written", format(Sys.Date()), "from data/exploratory/exa80/ and data/exploratory/EX-A/ (N = 80)."),
    "Not for the paper. Unseeded runs, so the check is distributional. Everything pooled over s; nothing split by s",
    "or by omega; no regression with an outcome.",
    "",
    sprintf("**Verdict: %s.** The check passes if every Holm-adjusted p is at least 0.05; the smallest is %s (%d tests).",
            if (cc$consistent) "consistent" else "NOT consistent", fp(cc$min_p_holm), nrow(r)),
    sprintf("Settings check: %s.", if (s$ok) "as expected (identical options except shards, platform and JVM options; parameter ranges identical)"
            else "NOT as expected, see below"),
    "",
    "## Comparisons (fixed before looking; differences exa80 - EX-A)",
    "",
    paste("Shares in % and differences in pp: Fisher's exact test (statistic: odds ratio), Newcombe's hybrid score 95 % CI.",
          "Means: Welch's t-test (statistic: t), 95 % CI. Distributions: two-sample Kolmogorov-Smirnov (statistic: D;",
          "asymptotic p, conservative with ties; the value columns give the medians). Holm over all p-values."),
    "",
    "| | quantity | test | n exa80 | n EX-A | exa80 | EX-A | difference | 95 % CI | statistic | p | p (Holm) |",
    "|---|---|---|---|---|---|---|---|---|---|---|---|",
    sprintf("| (%s) | %s | %s | %d | %d | %s | %s | %s | %s | %s | %s | %s |", r$comparison, r$quantity, r$test,
            r$n_exa80, r$n_ex_a, f(r$exa80, 3), f(r$ex_a, 3), f(r$difference, 3),
            ifelse(is.na(r$ci_lo), "", paste0("[", f(r$ci_lo, 3), ", ", f(r$ci_hi, 3), "]")), f(r$statistic, 3),
            fp(r$p), fp(r$p_holm)),
    "",
    "## Settings: batch-info",
    "",
    "| option | exa80 | EX-A | status |", "|---|---|---|---|",
    sprintf("| %s | %s | %s | %s |", info$option, ifelse(is.na(info$exa80), "", info$exa80),
            ifelse(is.na(info$ex_a), "", info$ex_a), info$status),
    "",
    sprintf("nb.* keys in config.properties (every shard at N = 80, except nb.n, each shard's share of the runs): %d compared, %s.",
            s$config_keys, if (length(s$config_diff)) paste("differ:", paste(s$config_diff, collapse = ", ")) else "all identical"),
    "",
    "## Settings: drawn parameters (all runs at N = 80)",
    "",
    "| parameter | configured exa80 | configured EX-A | exa80 min | max | mean | EX-A min | max | mean |",
    "|---|---|---|---|---|---|---|---|---|",
    sprintf("| %s | %s | %s | %s | %s | %s | %s | %s | %s |", s$params$item, s$params$configured_exa80,
            s$params$configured_ex_a, f(s$params$exa80_min, 4), f(s$params$exa80_max, 4), f(s$params$exa80_mean, 4),
            f(s$params$ex_a_min, 4), f(s$params$ex_a_max, 4), f(s$params$ex_a_mean, 4)),
    "",
    "| fixed or counted | exa80 | EX-A |", "|---|---|---|",
    sprintf("| %s | %s | %s |", s$fixed$item, fx(s$fixed$exa80), fx(s$fixed$ex_a)))
  writeLines(mask_job_dir(lines), path, useBytes = TRUE)
  path
}

# Diagnostic figure (not for the paper): ECDFs of final size and of
# pre-outbreak clustering, connected runs, both batches.
plot_cluster_check_ecdf <- function(data) {
  if (is.null(data)) return(NULL)
  long <- do.call(rbind, lapply(names(CC_BATCHES), function(b) {
    d <- data[[b]][!data[[b]]$excluded, ]
    lab <- if (b == "exa80") "exa80 (cluster)" else "EX-A, N = 80"
    rbind(data.frame(batch = lab, what = "Final size (%), connected runs", x = d$net.dynamic.pct.rec),
          data.frame(batch = lab, what = "Pre-outbreak clustering, connected runs", x = d$net.clustering.pre.epidemic.av))
  }))
  ggplot(long, aes(x, colour = batch, linetype = batch)) +
    stat_ecdf(linewidth = FIG_LINEWIDTH) +
    facet_wrap(~ what, scales = "free_x") +
    scale_colour_manual(values = setNames(unname(PAL_DESIGN), c("EX-A, N = 80", "exa80 (cluster)"))) +
    labs(x = NULL, y = "Cumulative share of runs", colour = "Batch", linetype = "Batch") +
    theme_selcor(legend_position = "bottom")
}

export_plot_check <- function(plot, name, width = FIG_W_FULL, height = fig_px(70)) {
  if (is.null(plot)) return(NULL)
  export_plot(plot, name, "./plots/check/", width, height, FIG_DPI)
  paste0("./plots/check/", name, ".png")
}
