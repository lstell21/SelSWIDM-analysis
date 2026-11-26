# Robustness batch, part 1 (task A17, 4 Nov 2026): build check, what the two
# fixes change, rule B for the burn-in.
#
# Rules: robustness_criteria.md (selcor-handoff; Claude Science, 3 Nov 2026,
# approved by Leonard 3 Nov with the 18:10 clarification), sections 3, 4 and 6,
# all fixed before any robustness run. AI-Lab Slurm job 24252 (64 CPUs, bundle
# selcor-final-70dcf43), alpha ~ U[0, 0.9], options as the main batch; three
# arms at N = 80, 240 and 480 (20,000, 5,000 and 1,000 runs per arm):
#   A  agent order and second-degree draw as 3e4e86d (switches off), zeta 10;
#   B  random agent order (D1), each second-degree neighbour once (D2), zeta 10;
#   C  as B with a burn-in of zeta = 30 (the stage after each outbreak stays 10).
# Each cell is run-batch.sh's --out, unpacked from robust.tgz under
# data/robustness/<arm>-n<N>/ (split/, batch-info.txt, shard-list.txt), the job
# log is data/robustness/final-log.txt; robust_guard() stops the pipeline when
# these files differ from what was unpacked on 4 Nov.
# Part 1 is blind to s: everything pooled over s; nothing split by s or by
# omega; no regression with an outcome. s is read only for the uniformity check
# of its share. Definitions as in the pipeline: excluded as disconnected when
# net.pathlength.pre.epidemic.av >= 100; take-off when more than TAKEOFF_PCT
# (10 %) were infected.
#
#   settings  report only: runs, switches, stage lengths, batch-info options,
#             uniformity of the drawn parameters (Holm over all of them).
#   P1        build check (stop rule): arm A against EX-A (N = 80, 240) and
#             against exa80 (N = 80), alpha <= 0.9, with A16's tests; Holm over
#             all P1 p-values; every Holm p >= 0.05 passes.
#   P2        report only: B - A by N x alpha bin, differences with 95 % CIs.
#   rule B    C - B by N x alpha bin, cells with >= 100 connected runs in both
#             arms: zeta = 30 for the final batches if any cell triggers.
#   P4        R2 again in the arm rule B selects: take-off share in gamma
#             [0.10, 0.15), connected runs; >= 5 % keeps gamma_min = 0.1.
#   P5        report only: time per run, and the five final batches projected.

ROBUST_ROOT  <- "./data/robustness/"
ROBUST_ARMS  <- c("A", "B", "C")
ROBUST_N     <- c(80, 240, 480)
ROBUST_RUNS  <- c("80" = 20000, "240" = 5000, "480" = 1000)
ROBUST_CELLS <- paste0(rep(ROBUST_ARMS, length(ROBUST_N)), "-n", rep(ROBUST_N, each = length(ROBUST_ARMS)))
# what each arm must have run with (section 3; nb.zeta.post: simulation S11b)
ROBUST_DESIGN <- data.frame(arm = ROBUST_ARMS, fix_order = c(FALSE, TRUE, TRUE), fix_d2 = c(FALSE, TRUE, TRUE),
                            zeta = c(10, 10, 30), zeta_post = 10)
ROBUST_ALPHA_MAX    <- 0.9
ROBUST_ALPHA_BREAKS <- EXCLUSION_ALPHA_BREAKS[EXCLUSION_ALPHA_BREAKS <= ROBUST_ALPHA_MAX]
ROBUST_COLS <- c(CC_COLS, "nb.fix.order", "nb.fix.d2", "nb.zeta.post")
# drawn parameters and the ranges they are drawn from
ROBUST_UNIFORM <- data.frame(param = names(CC_PARAMS), column = unname(CC_PARAMS),
                             min = c(0, 0, 0.1, 1, 0), max = c(ROBUST_ALPHA_MAX, 1, 0.4, 3, 1))
# P1 quantities, in the order of A16
ROBUST_QUANTITIES <- c(excluded = "excluded as disconnected (%), all runs", final_size = "final size (%), connected",
                       takeoff = "take-off (%), connected", degree = "mean degree at onset, connected",
                       clustering = "clustering at onset, connected",
                       assortativity = "risk-perception assortativity at onset, connected",
                       rounds = "rounds to the end of the outbreak, connected")
# rule B: |C - B| above the threshold (relative: as a share of arm B's mean)
# and a 95 % CI that excludes 0
RULE_B <- data.frame(criterion = c("a", "b", "c", "d"), quantity = c("clustering", "degree", "assortativity", "excluded"),
                     threshold = c(0.02, 0.01, 0.02, 5), relative = c(TRUE, TRUE, FALSE, FALSE))
RULE_B_MIN_CONNECTED <- 100
# batch-info lines that differ between the cells by design, and provenance
ROBUST_BY_DESIGN  <- c("ngrid", "reps per N", "zeta", "zeta post", "fix order", "fix d2", "command", "robust cell")
ROBUST_PROVENANCE <- c("started", "finished")
# MD5 of the files the pipeline reads under ROBUST_ROOT (path relative to it
# and md5 per file, one line each, sorted), when they were unpacked on 4 Nov
ROBUST_MD5 <- "8bdd6f4429ea3429ffa268b7f56d9427"   # 1,747 files: 9 x (64 x 3 + 2), final-log.txt

# P5: the S11b projections at 64 cluster CPUs (simulation repository,
# HANDOVER_REPORT.md 2026-11-03 18:45 and batch/README.md "Projections"), in
# hours: the robust cells by N (rows) and arm, and the five final batches
S11B_ROBUST_H <- matrix(c(0.2, 0.2, 0.3, 1.0, 1.0, 1.5, 2.0, 2.0, 3.0), 3, byrow = TRUE,
                        dimnames = list(ROBUST_N, ROBUST_ARMS))
S11B_ROBUST_TOTAL_H <- 11.1
S11B_FINAL <- data.frame(batch = c("main", "w0", "paired", "tie1", "tie2"),
                         wall_10 = c(40, 43, 42, 1.0, 0.9), cpuh_10 = c(2400, 2510, 2470, NA, NA),
                         wall_30 = c(60, 64, 53, 1.5, 1.4), cpuh_30 = c(3570, 3730, 3120, NA, NA))
# their per-N basis: leost shard-seconds per run (per pair in EX-P) of the
# exploratory arms (Claude Science's exploratory_diagnostics.md, R6), runs per
# N and the N grid of each final batch (batch/slurm/final.sh)
LEOST_S_PER_RUN <- data.frame(N = c(80, 160, 240, 320, 400, 480),
                              main = c(1.6, 10.1, 36.0, 91.4, 185.2, 346.0),
                              w0 = c(1.8, 9.3, 32.8, 91.7, 195.5, 372.2),
                              paired = c(1.9, 9.7, 31.9, 88.7, 190.5, 370.0))
FINAL_REPS  <- c(main = 10000, w0 = 10000, paired = 10000, tie1 = 5000, tie2 = 5000)
FINAL_NGRID <- list(main = LEOST_S_PER_RUN$N, w0 = LEOST_S_PER_RUN$N, paired = LEOST_S_PER_RUN$N, tie1 = 240, tie2 = 240)
FINAL_CPUS  <- 64


# data ----

# Files the robustness targets depend on (path, size, time), checked on every
# tar_make() like exploratory_manifest().
robustness_manifest <- function(root = ROBUST_ROOT) {
  files <- list.files(root, recursive = TRUE, full.names = TRUE,
                      pattern = paste0("^(simulation-summary\\.csv|round-summary\\.csv|config\\.properties|",
                                       "batch-info\\.txt|shard-list\\.txt|final-log\\.txt)$"))
  info <- file.info(files)
  data.frame(path = files, size = info$size, mtime = format(info$mtime, "%Y-%m-%d %H:%M:%OS3"),
             row.names = NULL, stringsAsFactors = FALSE)
}

# NULL while the batch is not unpacked; stops when its files changed
# (exa80_files_md5(), R/10_cluster_check.R, hashes whatever lies under root).
robust_guard <- function(manifest, root = ROBUST_ROOT, expected = ROBUST_MD5) {
  got <- exa80_files_md5(manifest, root)
  if (is.na(got)) return(NULL)
  if (got != expected) {
    stop("robustness batch: the files under ", root, " differ from those unpacked on 4 Nov (md5 ", got,
         ", expected ", expected, "). Unpack robust.tgz again or update ROBUST_MD5 deliberately.", call. = FALSE)
  }
  got
}

# One cell, every shard's run summaries with the shard and nb.N from its
# config.properties (anchored as in read_and_merge_csvs()); `excluded`,
# `takeoff` and the alpha bin of width 0.1 (closed on the right, as R1).
read_robust_cell <- function(cell, root = ROBUST_ROOT) {
  dirs <- list.dirs(paste0(root, cell, "/split"), recursive = FALSE)
  d <- do.call(rbind, lapply(dirs, function(s) {
    x <- as.data.frame(data.table::fread(file.path(s, "data", "nunnerbuskens", "simulation-summary.csv"), sep = ";",
                                         colClasses = list(character = "sim.uid")))
    n <- sub("^nb\\.N=", "", grep("^nb\\.N=", readLines(file.path(s, "config.properties")), value = TRUE))
    if (length(n) != 1 || is.na(as.numeric(n))) stop("no single nb.N= setting in ", s, "/config.properties")
    x$nb.N <- as.numeric(n)
    x$shard <- basename(s)
    x[, c(ROBUST_COLS, "shard")]
  }))
  d$excluded  <- d$net.pathlength.pre.epidemic.av >= 100
  d$takeoff   <- d$net.dynamic.pct.rec > TAKEOFF_PCT
  d$alpha_bin <- cut(d$nb.alpha, ROBUST_ALPHA_BREAKS, include.lowest = TRUE)
  d
}

read_robustness <- function(manifest, guard, root = ROBUST_ROOT) {
  if (is.null(guard)) return(NULL)
  setNames(lapply(ROBUST_CELLS, read_robust_cell, root = root), ROBUST_CELLS)
}

# Burn-in and post-outbreak rounds of every run, from the round summaries:
# per cell the smallest and largest count of pre-epidemic and post-epidemic
# rounds per run.
read_robust_rounds <- function(manifest, guard, root = ROBUST_ROOT) {
  if (is.null(guard)) return(NULL)
  do.call(rbind, lapply(ROBUST_CELLS, function(cell) {
    files <- list.files(paste0(root, cell, "/split"), pattern = "^round-summary\\.csv$", recursive = TRUE,
                        full.names = TRUE)
    per_run <- do.call(rbind, lapply(files, function(f) {
      x <- data.table::fread(f, sep = ";", select = c("sim.uid", "sim.stage"), colClasses = list(character = "sim.uid"))
      data.frame(pre = as.vector(tapply(x$sim.stage == "pre-epidemic", x$sim.uid, sum)),
                 post = as.vector(tapply(x$sim.stage == "post-epidemic", x$sim.uid, sum)))
    }))
    data.frame(cell = cell, runs = nrow(per_run), pre_min = min(per_run$pre), pre_max = max(per_run$pre),
               post_min = min(per_run$post), post_max = max(per_run$post))
  }))
}

# P1's references, alpha <= 0.9: EX-A at N = 80 and 240, exa80 (N = 80),
# read as read_cluster_check() reads them. NULL until both are unpacked.
read_robust_reference <- function(manifest, guard, root = EXPLORATORY_ROOT) {
  if (is.null(guard) || !any(startsWith(manifest$path, paste0(root, "EX-A/split")))) return(NULL)
  one <- function(b, N) {
    d <- read_and_merge_csvs("simulation-summary.csv", paste0(root, b, "/split"))
    d <- d[d$nb.N %in% N & d$nb.alpha <= ROBUST_ALPHA_MAX, intersect(CC_COLS, names(d))]
    d$excluded <- d$net.pathlength.pre.epidemic.av >= 100
    d$takeoff  <- d$net.dynamic.pct.rec > TAKEOFF_PCT
    d
  }
  list(ex_a = one("EX-A", c(80, 240)), exa80 = one("exa80", 80))
}

robust_arm <- function(cell) substr(cell, 1, 1)
robust_n   <- function(cell) as.numeric(sub("^[A-Z]-n", "", cell))


# settings (report only) ----

# One row per cell and item: what the files say, what section 3 asks for.
robust_cell_settings <- function(data, rounds, root = ROBUST_ROOT) {
  do.call(rbind, lapply(ROBUST_CELLS, function(cell) {
    d <- data[[cell]]; N <- robust_n(cell)
    want <- ROBUST_DESIGN[ROBUST_DESIGN$arm == robust_arm(cell), ]
    sl <- read.table(paste0(root, cell, "/shard-list.txt"), col.names = c("shard", "N", "runs"))
    per_shard <- table(factor(d$shard, levels = union(sl$shard, unique(d$shard))))
    shards_ok <- sum(per_shard[sl$shard] == sl$runs) - sum(!names(per_shard) %in% sl$shard)
    s <- read_nb_config(cell, root, N)$settings
    zp <- if ("nb.zeta.post" %in% names(s)) s[["nb.zeta.post"]] else paste0("absent (as nb.zeta = ", s[["nb.zeta"]], ")")
    zp_eff <- if ("nb.zeta.post" %in% names(s)) s[["nb.zeta.post"]] else s[["nb.zeta"]]
    r <- rounds[rounds$cell == cell, ]
    span <- function(lo, hi) if (lo == hi) as.character(lo) else paste(lo, "to", hi)
    runs_of <- function(x) paste(sort(unique(tolower(as.character(x)))), collapse = ", ")
    tf <- function(x) tolower(as.character(x))
    rows <- list(
      c("runs (simulation summaries)", nrow(d), sum(sl$runs), nrow(d) == sum(sl$runs)),
      c("shards whose runs match shard-list.txt", sprintf("%d of %d", shards_ok, nrow(sl)),
        sprintf("%d of %d", nrow(sl), nrow(sl)), shards_ok == nrow(sl)),
      c("nb.N (config; every run)", runs_of(d$nb.N), N, all(d$nb.N == N) && s[["nb.N"]] == N),
      c("encounters nb.phi x (N - 1) (config)", format(round(as.numeric(s[["nb.phi"]]) * (N - 1), 4)), 16,
        abs(as.numeric(s[["nb.phi"]]) * (N - 1) - 16) < 1e-3),
      c("alpha range (config)", paste0("U[", s[["nb.alpha.random.min"]], ", ", s[["nb.alpha.random.max"]], "]"),
        "U[0.0, 0.9]", as.numeric(s[["nb.alpha.random.min"]]) == 0 && as.numeric(s[["nb.alpha.random.max"]]) == 0.9),
      c("nb.fix.order (config)", s[["nb.fix.order"]], tf(want$fix_order), s[["nb.fix.order"]] == tf(want$fix_order)),
      c("nb.fix.order (every run)", runs_of(d$nb.fix.order), tf(want$fix_order), runs_of(d$nb.fix.order) == tf(want$fix_order)),
      c("nb.fix.d2 (config)", s[["nb.fix.d2"]], tf(want$fix_d2), s[["nb.fix.d2"]] == tf(want$fix_d2)),
      c("nb.fix.d2 (every run)", runs_of(d$nb.fix.d2), tf(want$fix_d2), runs_of(d$nb.fix.d2) == tf(want$fix_d2)),
      c("nb.zeta (config)", s[["nb.zeta"]], want$zeta, as.numeric(s[["nb.zeta"]]) == want$zeta),
      c("nb.zeta.post (config)", zp, want$zeta_post, as.numeric(zp_eff) == want$zeta_post),
      c("nb.zeta.post (every run)", runs_of(d$nb.zeta.post), want$zeta_post, runs_of(d$nb.zeta.post) == want$zeta_post),
      c("burn-in rounds per run (round summaries)", span(r$pre_min, r$pre_max), want$zeta,
        r$pre_min == want$zeta && r$pre_max == want$zeta && r$runs == nrow(d)),
      c("post-outbreak rounds per run (round summaries)", span(r$post_min, r$post_max), want$zeta_post,
        r$post_min == want$zeta_post && r$post_max == want$zeta_post && r$runs == nrow(d)))
    out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
    names(out) <- c("item", "value", "expected", "ok")
    data.frame(cell = cell, out[, 1:3], ok = out$ok == "TRUE")
  }))
}

# batch-info.txt of every cell: lines identical in all cells, lines that
# differ by design (checked against section 3), provenance, anything else.
robust_batch_info <- function(root = ROBUST_ROOT) {
  info <- lapply(setNames(ROBUST_CELLS, ROBUST_CELLS), function(cell) read_batch_info(paste0(root, cell, "/batch-info.txt")))
  keys <- unique(unlist(lapply(info, names)))
  vals <- sapply(ROBUST_CELLS, function(cell) unname(info[[cell]][keys]))
  if (!is.matrix(vals)) vals <- matrix(vals, nrow = 1)
  # what a by-design line must say in each cell
  expect <- function(key, cell) {
    want <- ROBUST_DESIGN[ROBUST_DESIGN$arm == robust_arm(cell), ]; N <- robust_n(cell); v <- info[[cell]][[key]]
    has <- function(opt) grepl(paste0(" ", opt, "( |$)"), v)
    switch(key,
      "ngrid" = v == N,
      "reps per N" = v == ROBUST_RUNS[[as.character(N)]],
      "zeta" = v == want$zeta,
      "zeta post" = if (want$zeta == want$zeta_post) v %in% c(want$zeta_post, "config (absent: as zeta)") else v == want$zeta_post,
      "fix order" = grepl("true", v) == want$fix_order,
      "fix d2" = grepl("true", v) == want$fix_d2,
      "robust cell" = startsWith(v, paste0(cell, " -- arm ", want$arm)),
      "command" = has(paste("--reps", ROBUST_RUNS[[as.character(N)]])) && has(paste("--ngrid", N)) &&
        has(paste("--zeta", want$zeta)) && has("--fix-order") == want$fix_order && has("--fix-d2") == want$fix_d2 &&
        has("--zeta-post 10") == (want$zeta != want$zeta_post) &&
        has("--encounters 16") && has("--no-centralities") && has("--omega-random") && has("--alpha-max 0.9"))
  }
  status <- vapply(seq_along(keys), function(i) {
    k <- keys[i]; v <- vals[i, ]
    if (all(!is.na(v)) && length(unique(v)) == 1) return("identical")
    if (k %in% ROBUST_BY_DESIGN) {
      ok <- all(vapply(ROBUST_CELLS, function(cell) !is.na(info[[cell]][k]) && isTRUE(expect(k, cell)), logical(1)))
      return(if (ok) "differs by design, as section 3 asks" else "differs by design, NOT as section 3 asks")
    }
    if (k %in% ROBUST_PROVENANCE) return("differs (provenance)")
    "differs (NOT expected)"
  }, character(1))
  data.frame(option = keys, status = status, vals, check.names = FALSE, row.names = NULL)
}

# Uniformity of the drawn parameters per cell (report only; follows up exa80's
# d draws, A16): one-sample KS against the uniform range, the s = 1 share
# against 0.5 (exact binomial); Holm over all of them.
robust_uniformity <- function(data) {
  out <- do.call(rbind, lapply(ROBUST_CELLS, function(cell) {
    d <- data[[cell]]
    ks <- do.call(rbind, lapply(seq_len(nrow(ROBUST_UNIFORM)), function(i) {
      u <- ROBUST_UNIFORM[i, ]; x <- d[[u$column]]
      t <- ks.test(x, "punif", u$min, u$max)
      data.frame(cell = cell, param = u$param, test = sprintf("KS against U[%g, %g]", u$min, u$max), n = length(x),
                 value = mean(x), statistic = unname(t$statistic), p = t$p.value)
    }))
    s <- tolower(as.character(d$nb.selective)) %in% c("true", "selective")
    b <- binom.test(sum(s), length(s), 0.5)
    rbind(ks, data.frame(cell = cell, param = "s", test = "s = 1 share against 0.5 (binomial)", n = length(s),
                         value = 100 * mean(s), statistic = sum(s), p = b$p.value))
  }))
  out$p_holm <- p.adjust(out$p, "holm")
  rownames(out) <- NULL
  out
}

# The nb.* keys that differ between cells (all shards of a cell agree except
# in nb.n, read_nb_config() stops otherwise).
robust_config_diff <- function(root = ROBUST_ROOT) {
  cfg <- lapply(ROBUST_CELLS, function(cell) read_nb_config(cell, root, robust_n(cell))$settings)
  keys <- unique(unlist(lapply(cfg, names)))
  same <- vapply(keys, function(k) length(unique(vapply(cfg, function(s) if (k %in% names(s)) s[[k]] else NA_character_,
                                                           character(1)))) == 1, logical(1))
  list(keys = length(keys), differ = keys[!same])
}

robust_settings <- function(data, rounds, root = ROBUST_ROOT) {
  cells <- robust_cell_settings(data, rounds, root)
  info <- robust_batch_info(root)
  cfg <- robust_config_diff(root)
  cfg_ok <- all(cfg$differ %in% c("nb.N", "nb.phi", "nb.fix.order", "nb.fix.d2", "nb.zeta", "nb.zeta.post"))
  list(cells = cells, batch_info = info, config = cfg, uniformity = robust_uniformity(data),
       ok = all(cells$ok) && !any(grepl("NOT", info$status)) && cfg_ok)
}


# P1: build check ----

# Arm A against EX-A (N = 80, 240) and exa80 (N = 80), all at alpha <= 0.9,
# each with A16's 13 tests that remain (the band (0.9, 1] is empty); Holm over
# all of them. Differences A - reference.
robust_p1 <- function(data, ref) {
  if (is.null(data) || is.null(ref)) return(NULL)
  bands <- Filter(function(r) r[1] < ROBUST_ALPHA_MAX, CC_ALPHA_BANDS)
  comps <- list("A against EX-A, N = 80" = list(data[["A-n80"]], ref$ex_a[ref$ex_a$nb.N == 80, ]),
                "A against EX-A, N = 240" = list(data[["A-n240"]], ref$ex_a[ref$ex_a$nb.N == 240, ]),
                "A against exa80, N = 80" = list(data[["A-n80"]], ref$exa80))
  out <- do.call(rbind, lapply(names(comps), function(cp) {
    r <- cluster_check_tests(list(exa80 = comps[[cp]][[1]], ex_a = comps[[cp]][[2]]), bands)
    r$p_holm <- NULL
    names(r) <- sub("^comparison$", "test_id", sub("exa80$", "arm_a", sub("ex_a$", "reference", names(r))))
    cbind(comparison = cp, r)
  }))
  out$p_holm <- p.adjust(out$p, "holm")
  list(results = out, pass = all(out$p_holm >= 0.05), min_p_holm = min(out$p_holm))
}


# P2 and rule B: differences by N x alpha bin ----

# x - y with its 95 % CI and the runs each value rests on: shares in % with
# Newcombe's hybrid score interval in pp, means with Welch's interval.
rb_share <- function(x, y) {
  if (length(x) == 0 || length(y) == 0) return(c(n_x = length(x), n_y = length(y), value_x = NA, value_y = NA,
                                                 difference = NA, ci_lo = NA, ci_hi = NA))
  nd <- newcombe_diff_pp(sum(x), length(x), sum(y), length(y))
  c(n_x = length(x), n_y = length(y), value_x = 100 * mean(x), value_y = 100 * mean(y), difference = nd[["estimate"]],
    ci_lo = nd[["lo"]], ci_hi = nd[["hi"]])
}

rb_mean <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  ci <- tryCatch(t.test(x, y)$conf.int[1:2], error = function(e) c(NA, NA))
  c(n_x = length(x), n_y = length(y), value_x = if (length(x)) mean(x) else NA, value_y = if (length(y)) mean(y) else NA,
    difference = if (length(x) && length(y)) mean(x) - mean(y) else NA, ci_lo = ci[1], ci_hi = ci[2])
}

# The quantities of ROBUST_QUANTITIES for two sets of runs, x - y; conn_x and
# conn_y are the connected runs.
robust_diffs <- function(x, y, quantities = names(ROBUST_QUANTITIES)) {
  cx <- x[!x$excluded, ]; cy <- y[!y$excluded, ]
  one <- function(q) switch(q,
    excluded      = rb_share(x$excluded, y$excluded),
    final_size    = rb_mean(cx$net.dynamic.pct.rec, cy$net.dynamic.pct.rec),
    takeoff       = rb_share(cx$takeoff, cy$takeoff),
    degree        = rb_mean(cx$net.degree.pre.epidemic.av, cy$net.degree.pre.epidemic.av),
    clustering    = rb_mean(cx$net.clustering.pre.epidemic.av, cy$net.clustering.pre.epidemic.av),
    assortativity = rb_mean(cx$net.assortativity.risk.perception.pre.epidemic,
                            cy$net.assortativity.risk.perception.pre.epidemic),
    rounds        = rb_mean(cx$net.dynamic.epidemic.duration, cy$net.dynamic.epidemic.duration))
  out <- as.data.frame(do.call(rbind, lapply(quantities, one)))
  cbind(quantity = quantities, conn_x = nrow(cx), conn_y = nrow(cy), out)
}

# Arm x against arm y in every N x alpha bin (bins of width 0.1 over [0, 0.9],
# closed on the right, include.lowest, as R1), and over all bins per N when
# `all_bins`.
robust_by_cell <- function(data, arm_x, arm_y, quantities = names(ROBUST_QUANTITIES), all_bins = TRUE) {
  out <- do.call(rbind, lapply(ROBUST_N, function(N) {
    x <- data[[paste0(arm_x, "-n", N)]]; y <- data[[paste0(arm_y, "-n", N)]]
    bins <- c(levels(x$alpha_bin), if (all_bins) "all")
    do.call(rbind, lapply(bins, function(b) {
      kx <- if (b == "all") rep(TRUE, nrow(x)) else x$alpha_bin == b
      ky <- if (b == "all") rep(TRUE, nrow(y)) else y$alpha_bin == b
      cbind(N = N, alpha_bin = b, robust_diffs(x[kx, ], y[ky, ], quantities))
    }))
  }))
  rownames(out) <- NULL
  out
}

robust_p2 <- function(data) {
  if (is.null(data)) return(NULL)
  robust_by_cell(data, "B", "A")
}

# Rule B on a table of robust_by_cell(data, "C", "B", RULE_B$quantity, FALSE):
# a cell is evaluated with at least RULE_B_MIN_CONNECTED connected runs in
# both arms; a criterion triggers when |C - B| exceeds its threshold (for (a)
# and (b) as a share of arm B's mean) and the 95 % CI excludes 0.
rule_b_decide <- function(cells) {
  th <- RULE_B[match(cells$quantity, RULE_B$quantity), ]
  cells$criterion <- th$criterion
  cells$threshold <- th$threshold
  cells$relative  <- ifelse(cells$value_y == 0, NA, cells$difference / cells$value_y)
  size <- ifelse(th$relative, abs(cells$difference) / abs(cells$value_y), abs(cells$difference))
  cells$evaluated  <- cells$conn_x >= RULE_B_MIN_CONNECTED & cells$conn_y >= RULE_B_MIN_CONNECTED
  cells$excludes_0 <- !is.na(cells$ci_lo) & (cells$ci_lo > 0 | cells$ci_hi < 0)
  cells$triggered  <- cells$evaluated & !is.na(size) & size > th$threshold & cells$excludes_0
  hit <- unique(cells[cells$triggered, c("N", "alpha_bin")])
  list(cells = cells, zeta = if (any(cells$triggered)) 30 else 10,
       triggering = if (nrow(hit)) paste0("N = ", hit$N, ", alpha ", hit$alpha_bin) else character(0),
       evaluated = sum(!duplicated(cells[cells$evaluated, c("N", "alpha_bin")])),
       cells_total = sum(!duplicated(cells[, c("N", "alpha_bin")])))
}

robust_rule_b <- function(data) {
  if (is.null(data)) return(NULL)
  rule_b_decide(robust_by_cell(data, "C", "B", RULE_B$quantity, all_bins = FALSE))
}


# P4: R2 again in the selected arm ----

# Take-off share (%) in the gamma band [0.10, 0.15) among connected runs,
# pooled over N, s and alpha, in arm B (zeta 10) or C (zeta 30), with the
# Wilson 95 % interval; per N for the report.
robust_p4 <- function(data, zeta) {
  if (is.null(data)) return(NULL)
  arm <- if (zeta == 30) "C" else "B"
  runs <- do.call(rbind, lapply(ROBUST_N, function(N) data[[paste0(arm, "-n", N)]]))
  runs <- runs[!runs$excluded & runs$nb.gamma >= 0.10 & runs$nb.gamma < 0.15, ]
  one <- function(k, key) {
    w <- wilson_pct(sum(runs$takeoff[k]), sum(k))
    data.frame(arm = arm, N = key, n = sum(k), takeoff = sum(runs$takeoff[k]), pct = 100 * mean(runs$takeoff[k]),
               ci_lo = w[["lo"]], ci_hi = w[["hi"]])
  }
  tab <- rbind(one(rep(TRUE, nrow(runs)), "pooled"), do.call(rbind, lapply(ROBUST_N, function(N) one(runs$nb.N == N, N))))
  list(table = tab, arm = arm, keeps = tab$pct[1] >= EX_R2_MIN_PCT)
}


# P5: runtime ----

# Shards per N as run-batch.sh allocates them: one per level, then each
# further shard to the level with the highest reps x N^e per shard.
run_batch_shards <- function(ngrid, reps, shards = FINAL_CPUS, e = 3.1) {
  cost <- reps * ngrid^e
  s <- rep(1, length(ngrid))
  for (k in seq_len(shards - length(ngrid))) {
    i <- which.max(cost / s)
    s[i] <- s[i] + 1
  }
  s
}

# The job log: every cell's start and end, and every shard's elapsed seconds
# with its runs from the cell's shard-list.txt.
read_final_log <- function(path = paste0(ROBUST_ROOT, "final-log.txt"), root = ROBUST_ROOT) {
  l <- readLines(path)
  ev <- regmatches(l, regexec("^\\[([0-9-]+ [0-9:]+)\\] ([A-Z]-n[0-9]+): (starting|done)", l))
  sh <- regmatches(l, regexec("^ +(n[0-9]+-s[0-9]+) +N=([0-9]+) +rc=([0-9]+) +elapsed=([0-9]+)s", l))
  cell <- NA_character_; times <- list(); shards <- list()
  for (i in seq_along(l)) {
    if (length(ev[[i]]) == 4) {
      cell <- ev[[i]][3]
      times[[length(times) + 1]] <- data.frame(cell = cell, event = ev[[i]][4], time = ev[[i]][2])
    } else if (length(sh[[i]]) == 5) {
      shards[[length(shards) + 1]] <- data.frame(cell = cell, shard = sh[[i]][2], N = as.numeric(sh[[i]][3]),
                                                 rc = as.integer(sh[[i]][4]), elapsed = as.numeric(sh[[i]][5]))
    }
  }
  times <- do.call(rbind, times); shards <- do.call(rbind, shards)
  t <- function(cl, e) as.POSIXct(times$time[times$cell == cl & times$event == e], format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  runs <- do.call(rbind, lapply(unique(shards$cell), function(cl) {
    sl <- read.table(paste0(root, cl, "/shard-list.txt"), col.names = c("shard", "N", "runs"))
    data.frame(cell = cl, shard = sl$shard, runs = sl$runs)
  }))
  shards <- merge(shards, runs, by = c("cell", "shard"), all.x = TRUE)
  cells <- do.call(rbind, lapply(unique(times$cell), function(cl) {
    s <- shards[shards$cell == cl, ]
    data.frame(cell = cl, arm = robust_arm(cl), N = robust_n(cl), shards = nrow(s), rc_nonzero = sum(s$rc != 0),
               runs = sum(s$runs), wall_h = as.numeric(difftime(t(cl, "done"), t(cl, "starting"), units = "hours")),
               max_shard_h = max(s$elapsed) / 3600, s_per_run = mean(s$elapsed / s$runs),
               s_per_run_min = min(s$elapsed / s$runs), s_per_run_max = max(s$elapsed / s$runs))
  }))
  job <- grep("^\\[[0-9-]+ [0-9:]+\\] === final batch robust complete", l, value = TRUE)
  first <- grep("^\\[[0-9-]+ [0-9:]+\\] === final batch robust:", l, value = TRUE)
  stamp <- function(x) as.POSIXct(sub("^\\[([^]]+)\\].*$", "\\1", x[1]), format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  list(cells = cells, shards = shards,
       job_h = if (length(job) && length(first)) as.numeric(difftime(stamp(job), stamp(first), units = "hours")) else NA)
}

# The five final batches at FINAL_CPUS, scaled from S11b by the measured over
# projected wall time of the matching robust cells (arm B for zeta 10, C for
# zeta 30): r(N) at N = 80, 240, 480, linear in log N in between. S11b's
# projections rest on per-N times per run (LEOST_S_PER_RUN, times common
# factors), and a batch's wall time is its slowest shard under run-batch.sh's
# allocation: so a batch's wall time is S11b's times max_N(T(N) r(N)) /
# max_N T(N), with T(N) = ceil(runs per N / shards at N) x leost seconds per
# run, and its CPU-hours S11b's times sum_N(t(N) r(N)) / sum_N t(N) (equal
# runs at every N). The tie batches (one N) scale by r(240). `shift` moves
# every S11b cell projection by that many hours (rounding to 0.1 h).
robust_projection <- function(cells, zeta, shift = 0) {
  arm <- if (zeta == 30) "C" else "B"
  m <- cells[cells$arm == arm, ]
  m <- m[match(ROBUST_N, m$N), ]
  r <- m$wall_h / (S11B_ROBUST_H[as.character(ROBUST_N), arm] + shift)
  r_at <- function(N) approx(log(ROBUST_N), r, xout = log(N), rule = 2)$y
  out <- do.call(rbind, lapply(S11B_FINAL$batch, function(b) {
    wall <- S11B_FINAL[S11B_FINAL$batch == b, paste0("wall_", zeta)]
    cpuh <- S11B_FINAL[S11B_FINAL$batch == b, paste0("cpuh_", zeta)]
    N <- FINAL_NGRID[[b]]
    if (length(N) == 1) {
      return(data.frame(batch = b, zeta = zeta, s11b_wall_h = wall, s11b_cpuh = cpuh, slowest_N = N, factor_wall = r_at(N),
                        wall_h = wall * r_at(N), factor_cpuh = r_at(N), cpuh = cpuh * r_at(N)))
    }
    t <- LEOST_S_PER_RUN[[b]][match(N, LEOST_S_PER_RUN$N)]
    shard_t <- ceiling(FINAL_REPS[[b]] / run_batch_shards(N, FINAL_REPS[[b]])) * t
    fw <- max(shard_t * r_at(N)) / max(shard_t)
    fc <- sum(t * r_at(N)) / sum(t)
    data.frame(batch = b, zeta = zeta, s11b_wall_h = wall, s11b_cpuh = cpuh, slowest_N = N[which.max(shard_t * r_at(N))],
               factor_wall = fw, wall_h = wall * fw, factor_cpuh = fc, cpuh = cpuh * fc)
  }))
  list(arm = arm, ratio = data.frame(N = ROBUST_N, measured_h = m$wall_h,
                                     projected_h = S11B_ROBUST_H[as.character(ROBUST_N), arm] + shift, ratio = r),
       ratio_interpolated = data.frame(N = LEOST_S_PER_RUN$N, ratio = r_at(LEOST_S_PER_RUN$N)),
       batches = out, total_h = sum(out$wall_h))
}

robust_p5 <- function(log, zeta) {
  proj <- lapply(c(10, 30), function(z) robust_projection(log$cells, z))
  names(proj) <- c("10", "30")
  sel <- as.character(zeta)
  list(cells = log$cells, job_h = log$job_h, projection = proj, selected = sel,
       range_h = range(vapply(c(-0.05, 0.05), function(s) robust_projection(log$cells, zeta, s)$total_h, numeric(1))))
}


# all of part 1 ----

robustness_part1 <- function(data, rounds, ref, log_path = paste0(ROBUST_ROOT, "final-log.txt"), root = ROBUST_ROOT) {
  if (is.null(data)) return(NULL)
  rb <- robust_rule_b(data)
  list(settings = robust_settings(data, rounds, root), p1 = robust_p1(data, ref), p2 = robust_p2(data), rule_b = rb,
       p4 = robust_p4(data, rb$zeta), p5 = robust_p5(read_final_log(log_path, root), rb$zeta))
}


# outputs ----

ROBUST_CSV_COLS <- c("section", "comparison", "N", "alpha_bin", "item", "n_1", "n_2", "value_1", "value_2",
                     "difference", "ci_lo", "ci_hi", "relative", "statistic", "p", "p_holm", "result")

robust_csv_rows <- function(section, ...) {
  d <- data.frame(section = section, ..., stringsAsFactors = FALSE)
  d[setdiff(ROBUST_CSV_COLS, names(d))] <- NA
  d[, ROBUST_CSV_COLS]
}

# Every number of part 1 in one long table; value_1 / value_2 are the first and
# second arm of the comparison column (settings: the value and what section 3
# asks for).
write_robustness_csv <- function(rp, path = "reports/robustness_part1.csv") {
  if (is.null(rp)) return(NULL)
  s <- rp$settings; p1 <- rp$p1$results; rb <- rp$rule_b; p5 <- rp$p5
  num <- function(x) as.character(x)
  bi <- s$batch_info
  out <- rbind(
    robust_csv_rows("settings: cell", comparison = s$cells$cell, item = s$cells$item, value_1 = s$cells$value,
                    value_2 = s$cells$expected, result = ifelse(s$cells$ok, "as expected", "NOT as expected")),
    do.call(rbind, lapply(ROBUST_CELLS, function(cell)
      robust_csv_rows("settings: batch-info", comparison = cell, item = bi$option, value_1 = bi[[cell]], result = bi$status))),
    robust_csv_rows("settings: nb.* keys that differ between cells", item = "keys compared", value_1 = num(s$config$keys),
                    result = paste(s$config$differ, collapse = ", ")),
    robust_csv_rows("settings: uniformity", comparison = s$uniformity$cell, item = paste(s$uniformity$param, "-", s$uniformity$test),
                    n_1 = s$uniformity$n, value_1 = num(s$uniformity$value), statistic = s$uniformity$statistic,
                    p = s$uniformity$p, p_holm = s$uniformity$p_holm),
    robust_csv_rows("settings: verdict", item = "settings as section 3 asks", result = if (s$ok) "yes" else "NO"),
    robust_csv_rows("P1 build check", comparison = p1$comparison, item = paste0("(", p1$test_id, ") ", p1$quantity, " [", p1$test, "; ", p1$value, "]"),
                    n_1 = p1$n_arm_a, n_2 = p1$n_reference, value_1 = num(p1$arm_a), value_2 = num(p1$reference),
                    difference = p1$difference, ci_lo = p1$ci_lo, ci_hi = p1$ci_hi, statistic = p1$statistic,
                    p = p1$p, p_holm = p1$p_holm),
    robust_csv_rows("P1 verdict", item = "every Holm-adjusted p >= 0.05", value_1 = num(rp$p1$min_p_holm),
                    result = if (rp$p1$pass) "pass" else "FAIL"),
    robust_csv_rows("P2 B - A", comparison = "B - A", N = rp$p2$N, alpha_bin = rp$p2$alpha_bin,
                    item = ROBUST_QUANTITIES[rp$p2$quantity], n_1 = rp$p2$n_x, n_2 = rp$p2$n_y,
                    value_1 = num(rp$p2$value_x), value_2 = num(rp$p2$value_y), difference = rp$p2$difference,
                    ci_lo = rp$p2$ci_lo, ci_hi = rp$p2$ci_hi),
    robust_csv_rows("rule B C - B", comparison = "C - B", N = rb$cells$N, alpha_bin = rb$cells$alpha_bin,
                    item = paste0("(", rb$cells$criterion, ") ", ROBUST_QUANTITIES[rb$cells$quantity]),
                    n_1 = rb$cells$n_x, n_2 = rb$cells$n_y, value_1 = num(rb$cells$value_x), value_2 = num(rb$cells$value_y),
                    difference = rb$cells$difference, ci_lo = rb$cells$ci_lo, ci_hi = rb$cells$ci_hi,
                    relative = rb$cells$relative,
                    result = ifelse(!rb$cells$evaluated, sprintf("not evaluated (connected runs C %d, B %d)", rb$cells$conn_x, rb$cells$conn_y),
                                    ifelse(rb$cells$triggered, "triggered", "not triggered"))),
    robust_csv_rows("rule B verdict", item = "zeta for the final batches", value_1 = num(rb$zeta),
                    result = if (length(rb$triggering)) paste("triggered in", paste(rb$triggering, collapse = "; ")) else "no cell triggers"),
    robust_csv_rows("P4", comparison = paste("arm", rp$p4$arm), N = rp$p4$table$N, item = "take-off (%) in gamma [0.10, 0.15), connected",
                    n_1 = rp$p4$table$n, value_1 = num(rp$p4$table$pct), ci_lo = rp$p4$table$ci_lo, ci_hi = rp$p4$table$ci_hi,
                    result = c(if (rp$p4$keeps) "gamma_min stays 0.1" else "gamma_min does NOT stay 0.1", rep("report only", length(ROBUST_N)))),
    robust_csv_rows("P5 measured", comparison = p5$cells$cell, N = p5$cells$N,
                    item = "wall h (log) / shard-seconds per run, mean (min, max) / S11b projection h",
                    n_1 = p5$cells$runs, value_1 = num(p5$cells$wall_h), value_2 = num(S11B_ROBUST_H[cbind(as.character(p5$cells$N), p5$cells$arm)]),
                    difference = p5$cells$s_per_run, ci_lo = p5$cells$s_per_run_min, ci_hi = p5$cells$s_per_run_max,
                    relative = p5$cells$wall_h / S11B_ROBUST_H[cbind(as.character(p5$cells$N), p5$cells$arm)]),
    robust_csv_rows("P5 measured", comparison = "job", item = "job wall h (log) / S11b projection h", value_1 = num(p5$job_h),
                    value_2 = num(S11B_ROBUST_TOTAL_H), relative = p5$job_h / S11B_ROBUST_TOTAL_H),
    do.call(rbind, lapply(names(p5$projection), function(z) {
      pr <- p5$projection[[z]]
      rbind(robust_csv_rows(paste("P5 ratio, zeta", z), comparison = paste("arm", pr$arm), N = pr$ratio_interpolated$N,
                            item = "measured / projected wall time (80, 240, 480 measured; others linear in log N)",
                            relative = pr$ratio_interpolated$ratio),
            robust_csv_rows(paste("P5 projection, zeta", z), comparison = pr$batches$batch, N = pr$batches$slowest_N,
                            item = "wall h at 64 CPUs (value_1: S11b, value_2: scaled; N: slowest level); CPU-hours (n_1: S11b, n_2: scaled)",
                            value_1 = num(pr$batches$s11b_wall_h), value_2 = num(pr$batches$wall_h),
                            n_1 = pr$batches$s11b_cpuh, n_2 = pr$batches$cpuh, relative = pr$batches$factor_wall,
                            result = if (z == p5$selected) "rule B selects this zeta" else "for comparison"),
            robust_csv_rows(paste("P5 projection, zeta", z), comparison = "all five, one after another", item = "wall h",
                            value_2 = num(pr$total_h),
                            result = if (z == p5$selected) sprintf("range %.1f to %.1f h with every S11b cell projection -0.05 / +0.05 h",
                                                                   p5$range_h[1], p5$range_h[2]) else ""))
    })))
  write.csv(mask_job_dir_df(out), path, row.names = FALSE, na = "")   # <job dir>: R/10_cluster_check.R (A38)
  path
}

write_robustness_md <- function(rp, path = "reports/robustness_part1.md") {
  if (is.null(rp)) return(NULL)
  s <- rp$settings; p1 <- rp$p1; rb <- rp$rule_b; p4 <- rp$p4; p5 <- rp$p5
  f <- function(x, d = 2) ifelse(is.na(x), "", trimws(formatC(x, format = "f", digits = d)))
  fp <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3)))
  ci <- function(lo, hi, d) ifelse(is.na(lo), "", paste0("[", f(lo, d), ", ", f(hi, d), "]"))
  digits <- c(excluded = 1, final_size = 1, takeoff = 1, degree = 2, clustering = 3, assortativity = 3, rounds = 1)
  dc <- function(d, q) {
    x <- d[d$quantity == q, ]
    paste0(f(x$difference, digits[[q]] + 1), " ", ci(x$ci_lo, x$ci_hi, digits[[q]] + 1))
  }
  pr <- p5$projection[[p5$selected]]
  # a batch projected faster at zeta 30 than at zeta 10 (see the note under the P5 table)
  w10 <- p5$projection[["10"]]$batches; w30 <- p5$projection[["30"]]$batches
  low <- w30$wall_h < w10$wall_h
  low_note <- if (any(low)) paste0(
    "Note: for ", paste(w30$batch[low], collapse = ", "), " the scaled zeta-30 wall time (",
    paste(f(w30$wall_h[low], 1), collapse = ", "), " h) is below the zeta-10 one (", paste(f(w10$wall_h[low], 1), collapse = ", "),
    " h), which cannot be. S11b's zeta-30 projection of ", paste(w30$batch[low], collapse = ", "), " already assumes a smaller ",
    "burn-in overhead (", paste(sprintf("x %s", f(w30$s11b_wall_h[low] / w10$s11b_wall_h[low], 2)), collapse = ", "),
    " over zeta 10; main: x ", f(w30$s11b_wall_h[1] / w10$s11b_wall_h[1], 2), "; a paired run has one burn-in for two ",
    "outbreaks), while arm C's ratio divides by the full overhead of a run with one outbreak. The zeta-10 value is a lower ",
    "bound; with it, all five take at least ", f(sum(pmax(w30$wall_h, w10$wall_h)), 1), " h at zeta 30.") else character(0)
  sc <- s$cells
  cells_wide <- do.call(rbind, lapply(unique(sc$item), function(it) {
    x <- sc[sc$item == it, ]
    c(it, x$value[match(ROBUST_CELLS, x$cell)], if (all(x$ok)) "yes" else "**NO**")
  }))
  bi <- s$batch_info
  bi_val <- vapply(seq_len(nrow(bi)), function(i) {
    v <- unlist(bi[i, ROBUST_CELLS])
    if (bi$status[i] == "identical") return(v[1])
    if (bi$option[i] %in% c("command", "robust cell")) return("(per cell, see the CSV)")
    paste(sprintf("%s: %s", ROBUST_CELLS, ifelse(is.na(v), "(absent)", v)), collapse = "; ")
  }, character(1))
  un <- s$uniformity
  un_wide <- do.call(rbind, lapply(ROBUST_CELLS, function(cell) {
    x <- un[un$cell == cell, ]
    c(cell, sprintf("%s (%s)", fp(x$p), fp(x$p_holm))[match(c(ROBUST_UNIFORM$param, "s"), x$param)],
      f(x$value[x$param == "s"], 1))
  }))
  r1 <- p1$results
  p2 <- rp$p2
  rbc <- rb$cells
  rb_rows <- unique(rbc[, c("N", "alpha_bin")])
  rb_line <- function(N, b) {
    x <- rbc[rbc$N == N & rbc$alpha_bin == b, ]
    cell <- function(q, d, rel) {
      y <- x[x$quantity == q, ]
      paste0(f(y$difference, d), " ", ci(y$ci_lo, y$ci_hi, d), if (rel) paste0(" (", f(100 * y$relative, 1), " %)") else "",
             if (y$triggered) " **trig.**" else "")
    }
    ev <- x$evaluated[1]
    sprintf("| %d | %s | %d / %d | %d / %d | %s | %s | %s | %s | %s |", N, b, x$n_y[x$quantity == "excluded"],
            x$n_x[x$quantity == "excluded"], x$conn_y[1], x$conn_x[1],
            cell("clustering", 4, TRUE), cell("degree", 3, TRUE), cell("assortativity", 4, FALSE), cell("excluded", 1, FALSE),
            if (!ev) "not evaluated (< 100 connected)" else if (any(x$triggered)) paste0("**yes** (", paste(x$criterion[x$triggered], collapse = ", "), ")") else "no")
  }
  lines <- c(
    "# Robustness batch, part 1: build check, what the two fixes change, rule B for the burn-in",
    "",
    paste("Generated by target robustness_md of SelSWIDM-analysis (R/11_robustness.R). Do not edit: rerun the pipeline.",
          "Written", format(Sys.Date()), "from data/robustness/ (robust.tgz, AI-Lab Slurm job 24252, bundle selcor-final-70dcf43;",
          "unpacked 4 Nov 2026) and, for P1, data/exploratory/EX-A/ and exa80/."),
    paste("Rules: robustness_criteria.md, sections 3, 4 and 6, fixed before any robustness run. Part 1 is blind to s:",
          "everything pooled over s; nothing split by s or by omega; no regression with an outcome. Excluded as disconnected:",
          "path length at onset >= 100; take-off: more than 10 % infected. Not for the paper."),
    "",
    "## Verdicts",
    "",
    sprintf("- **P1, build check: %s.** Every Holm-adjusted p must be at least 0.05; the smallest of %d is %s.",
            if (p1$pass) "pass" else "FAIL", nrow(r1), fp(p1$min_p_holm)),
    sprintf("- **Rule B: zeta = %d for the final batches.** %s (%d of %d N x alpha cells evaluated, the others have fewer than %d connected runs in an arm).",
            rb$zeta, if (length(rb$triggering)) sprintf("%d cells trigger: %s.", length(rb$triggering), paste(rb$triggering, collapse = "; ")) else "No cell triggers.",
            rb$evaluated, rb$cells_total, RULE_B_MIN_CONNECTED),
    sprintf("- **P4: take-off %s %% in gamma [0.10, 0.15) in arm %s (Wilson 95 %% CI %s, %d connected runs): gamma_min %s.**",
            f(p4$table$pct[1], 1), p4$arm, ci(p4$table$ci_lo[1], p4$table$ci_hi[1], 1), p4$table$n[1],
            if (p4$keeps) "stays 0.1" else "does NOT stay 0.1"),
    paste0(sprintf("- **P5: the five final batches at zeta = %s, 64 CPUs: %s h (%s days) one after another** (S11b: %s h); range %s to %s h from the rounding of S11b's cell projections. The robust batch took %s h (S11b: %s h).",
                   p5$selected, f(pr$total_h, 0), f(pr$total_h / 24, 1), f(sum(pr$batches$s11b_wall_h), 0),
                   f(p5$range_h[1], 0), f(p5$range_h[2], 0), f(p5$job_h, 2), f(S11B_ROBUST_TOTAL_H, 1)),
           if (p5$selected == "30" && any(low)) sprintf(" At least %s h with %s at its zeta-10 value (see the note under P5).",
                                                        f(sum(pmax(w30$wall_h, w10$wall_h)), 0), paste(w30$batch[low], collapse = ", ")) else ""),
    sprintf("- **Settings: %s.**", if (s$ok) "as section 3 asks in every cell" else "NOT as section 3 asks, see below"),
    "",
    "## Settings (report only)",
    "",
    paste0("| item | ", paste(ROBUST_CELLS, collapse = " | "), " | as expected |"),
    paste0("|", strrep("---|", length(ROBUST_CELLS) + 2)),
    apply(cells_wide, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")),
    "",
    sprintf("nb.* keys in config.properties (every shard; the shards of a cell agree except in nb.n): %d compared; differing between cells: %s.",
            s$config$keys, paste(s$config$differ, collapse = ", ")),
    "",
    "batch-info.txt:",
    "",
    "| option | status | value |", "|---|---|---|",
    sprintf("| %s | %s | %s |", bi$option, bi$status, gsub("|", "\\|", bi_val, fixed = TRUE)),
    "",
    paste("Uniformity of the drawn parameters (report only; follows up exa80's d draws, A16): one-sample Kolmogorov-Smirnov",
          "against alpha U[0, 0.9], omega U[0, 1], gamma U[0.1, 0.4], sigma U[1, 3], d U[0, 1]; the s = 1 share against 0.5",
          sprintf("(exact binomial). p (Holm over all %d).", nrow(un))),
    "",
    "| cell | alpha | omega | gamma | sigma | d | s | s = 1 (%) |", "|---|---|---|---|---|---|---|---|",
    apply(un_wide, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")),
    "",
    "## P1: build check (stop rule)",
    "",
    paste("Arm A against EX-A (N = 80 and 240) and against exa80 (N = 80), all restricted to alpha <= 0.9, with A16's",
          "comparisons and tests, pooled over s. A16's band (0.9, 1] is empty here, which leaves 13 tests per comparison.",
          "Differences A - reference. Shares in % and differences in pp: Fisher's exact test (statistic: odds ratio),",
          "Newcombe's hybrid score 95 % CI. Means: Welch's t-test (statistic: t), 95 % CI. Distributions: two-sample",
          "Kolmogorov-Smirnov (statistic: D; asymptotic p; the value columns give the medians). Holm over all",
          sprintf("%d p-values.", nrow(r1))),
    "",
    "| comparison | | quantity | test | n A | n ref. | A | ref. | difference | 95 % CI | statistic | p | p (Holm) |",
    "|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    sprintf("| %s | (%s) | %s | %s | %d | %d | %s | %s | %s | %s | %s | %s | %s |", r1$comparison, r1$test_id, r1$quantity,
            r1$test, r1$n_arm_a, r1$n_reference, f(r1$arm_a, 3), f(r1$reference, 3), f(r1$difference, 3),
            ci(r1$ci_lo, r1$ci_hi, 3), f(r1$statistic, 3), fp(r1$p), fp(r1$p_holm)),
    "",
    "## P2: what D1 and D2 change, B - A (report only)",
    "",
    paste("By N and alpha bin of width 0.1 over [0, 0.9] (closed on the right, include.lowest, as R1), and over all bins per N.",
          "Differences B - A with 95 % CIs: shares in pp (Newcombe), means (Welch). Exclusion over all runs of the cell;",
          "the other quantities over its connected runs. n: runs B / A (all; connected)."),
    "",
    "| N | alpha | n all | n connected | excluded (pp) | final size (pp) | take-off (pp) | degree | clustering | assortativity | rounds to the end |",
    "|---|---|---|---|---|---|---|---|---|---|---|",
    vapply(seq_len(nrow(unique(p2[, c("N", "alpha_bin")]))), function(i) {
      key <- unique(p2[, c("N", "alpha_bin")])[i, ]
      x <- p2[p2$N == key$N & p2$alpha_bin == key$alpha_bin, ]
      sprintf("| %d | %s | %d / %d | %d / %d | %s | %s | %s | %s | %s | %s | %s |", key$N, key$alpha_bin,
              x$n_x[x$quantity == "excluded"], x$n_y[x$quantity == "excluded"], x$conn_x[1], x$conn_y[1],
              dc(x, "excluded"), dc(x, "final_size"), dc(x, "takeoff"), dc(x, "degree"), dc(x, "clustering"),
              dc(x, "assortativity"), dc(x, "rounds"))
    }, character(1)),
    "",
    "## Rule B: the burn-in, C - B",
    "",
    paste("By N x alpha bin as in P2, in every cell with at least 100 connected runs in both arms. Differences C - B with",
          "unadjusted 95 % CIs (Welch for means, Newcombe for the share); for (a) and (b) in parentheses relative to arm B's mean. A cell",
          "triggers when (a) |clustering difference| > 2 % of arm B's mean, (b) |degree difference| > 1 % of arm B's mean,",
          "(c) |assortativity difference| > 0.02, or (d) |exclusion difference| > 5 pp, each with a CI that excludes 0.",
          "Degree, clustering and assortativity at onset over the connected runs; exclusion over all runs. n: runs B / C."),
    "",
    "| N | alpha | n all | n connected | (a) clustering | (b) degree | (c) assortativity | (d) excluded (pp) | triggers |",
    "|---|---|---|---|---|---|---|---|---|",
    vapply(seq_len(nrow(rb_rows)), function(i) rb_line(rb_rows$N[i], rb_rows$alpha_bin[i]), character(1)),
    "",
    sprintf("**Verdict: zeta = %d.** %s", rb$zeta,
            if (length(rb$triggering)) paste0("Triggering cells: ", paste(rb$triggering, collapse = "; "), ".") else "No cell triggers."),
    "",
    "## P4: R2 again",
    "",
    sprintf(paste("Take-off share in the gamma band [0.10, 0.15) among connected runs in arm %s (the arm rule B selects),",
                  "pooled over N, s and alpha as R2 is written: at least 5 %% keeps gamma_min = 0.1. Per N for the report only;",
                  "the pooled value is dominated by N = 80."), p4$arm),
    "",
    "| N | connected runs | take-off | % | Wilson 95 % CI |", "|---|---|---|---|---|",
    sprintf("| %s | %d | %d | %s | %s |", p4$table$N, p4$table$n, p4$table$takeoff, f(p4$table$pct, 1), ci(p4$table$ci_lo, p4$table$ci_hi, 1)),
    "",
    "## P5: runtime (report only)",
    "",
    sprintf("Job log (final-log.txt): the robust batch took %s h at 64 CPUs; S11b projected %s h.", f(p5$job_h, 2), f(S11B_ROBUST_TOTAL_H, 1)),
    "Per cell: wall time from the log's start and end lines; shard-seconds per run = shard elapsed / shard runs (shard-list.txt).",
    "",
    "| cell | runs | wall (h) | slowest shard (h) | s per run, mean | min | max | S11b (h) | measured / S11b |",
    "|---|---|---|---|---|---|---|---|---|",
    sprintf("| %s | %d | %s | %s | %s | %s | %s | %s | %s |", p5$cells$cell, p5$cells$runs, f(p5$cells$wall_h, 3),
            f(p5$cells$max_shard_h, 3), f(p5$cells$s_per_run, 2), f(p5$cells$s_per_run_min, 2), f(p5$cells$s_per_run_max, 2),
            f(S11B_ROBUST_H[cbind(as.character(p5$cells$N), p5$cells$arm)], 1),
            f(p5$cells$wall_h / S11B_ROBUST_H[cbind(as.character(p5$cells$N), p5$cells$arm)], 3)),
    "",
    paste("**How the final batches are projected.** S11b projects each batch from per-N times per run (leost shard-seconds per",
          "run of the exploratory arm: EX-A for main, EX-B for w0, EX-P per pair for paired; Claude Science's",
          "exploratory_diagnostics.md, R6) times common factors (cluster speed f = 1.25, alpha <= 0.9, zeta), placed on 64 shards",
          "by run-batch.sh's allocation (main, w0, paired: 1, 1, 4, 9, 18, 31 shards for N = 80, 160, 240, 320, 400, 480; 10,000",
          "runs per N); the wall time is the slowest shard. Here:"),
    "1. r(N) = measured wall time of the robust cell / S11b's projection of that cell, at N = 80, 240, 480, in arm B for zeta 10 and arm C for zeta 30; at N = 160, 320 and 400 linear in log N between the neighbouring measured values.",
    "2. Per level, T(N) = ceil(10,000 / shards at N) x leost seconds per run: the slowest shard at N on S11b's basis, up to the common factors.",
    "3. Wall time = S11b's wall time x max_N(T(N) r(N)) / max_N T(N): each level's shards slowed or sped up by r(N), the slowest decides. CPU-hours = S11b's x sum_N(t(N) r(N)) / sum_N t(N), t the leost seconds per run (equal runs at every N).",
    "4. tie1 and tie2 (N = 240 only, 5,000 runs): S11b's wall time x r(240).",
    paste("S11b prints its cell projections to 0.1 h, so r carries that rounding (at most +-25 % at N = 80 in arm B, +-17 % in C;",
          "+-5 % and +-3 % at 240; +-2.5 % and +-1.7 % at 480); the range in the verdict moves every cell projection by -0.05 and +0.05 h."),
    "",
    "| N | 80 | 160 | 240 | 320 | 400 | 480 |", "|---|---|---|---|---|---|---|",
    vapply(names(p5$projection), function(z) {
      x <- p5$projection[[z]]
      sprintf("| r(N), zeta %s (arm %s) | %s |", z, x$arm, paste(f(x$ratio_interpolated$ratio, 3), collapse = " | "))
    }, character(1)),
    "",
    "| batch | zeta | S11b wall (h) | factor | wall (h) | slowest N | S11b CPU-hours | CPU-hours | |",
    "|---|---|---|---|---|---|---|---|---|",
    unlist(lapply(names(p5$projection), function(z) {
      x <- p5$projection[[z]]$batches
      c(sprintf("| %s | %s | %s | %s | %s | %d | %s | %s | %s |", x$batch, z, f(x$s11b_wall_h, 1), f(x$factor_wall, 3),
                f(x$wall_h, 1), x$slowest_N, ifelse(is.na(x$s11b_cpuh), "", formatC(x$s11b_cpuh, format = "d", big.mark = ",")),
                ifelse(is.na(x$cpuh), "", formatC(round(x$cpuh), format = "d", big.mark = ",")),
                if (z == p5$selected) "rule B" else ""),
        sprintf("| all five, one after another | %s | %s | | %s (%s days) | | | | %s |", z, f(sum(x$s11b_wall_h), 1),
                f(sum(x$wall_h), 1), f(sum(x$wall_h) / 24, 1), if (z == p5$selected) "rule B" else ""))
    })),
    if (length(low_note)) c("", low_note))
  writeLines(mask_job_dir(lines), path, useBytes = TRUE)
  path
}

# Diagnostic figure (not for the paper): C - B in clustering and mean degree
# at onset by alpha bin, as % of arm B's mean with the 95 % CI, one panel per
# N; dashed: rule B's thresholds (+-2 % clustering, +-1 % degree).
plot_rule_b <- function(rp) {
  if (is.null(rp)) return(NULL)
  d <- rp$rule_b$cells[rp$rule_b$cells$quantity %in% c("clustering", "degree"), ]
  lab <- c(clustering = "Clustering (threshold 2 %)", degree = "Mean degree (threshold 1 %)")
  d$what  <- factor(lab[d$quantity], levels = lab)
  d$rel   <- 100 * d$difference / d$value_y
  d$lo    <- 100 * d$ci_lo / d$value_y
  d$hi    <- 100 * d$ci_hi / d$value_y
  d$bin   <- factor(d$alpha_bin, levels = levels(cut(0, ROBUST_ALPHA_BREAKS, include.lowest = TRUE)))
  d$panel <- factor(paste("N =", d$N), levels = paste("N =", ROBUST_N))
  d$shown <- factor(ifelse(d$evaluated, "evaluated", "fewer than 100 connected runs"),
                    levels = c("evaluated", "fewer than 100 connected runs"))
  th <- data.frame(what = factor(rep(lab, 2), levels = lab), y = c(2, 1, -2, -1))
  pal <- setNames(unname(PAL_DESIGN), lab)
  ggplot(d, aes(bin, rel, colour = what)) +
    geom_hline(yintercept = 0, colour = FIG_REF_COLOUR, linewidth = FIG_BAR_LINEWIDTH) +
    geom_hline(data = th, aes(yintercept = y, colour = what), linetype = "dashed", linewidth = FIG_BAR_LINEWIDTH) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = FIG_BAR_LINEWIDTH, position = position_dodge(0.5)) +
    geom_point(aes(shape = shown), size = FIG_ESTIMATE_SIZE, position = position_dodge(0.5)) +
    facet_wrap(~ panel, ncol = 1) +
    scale_colour_manual(values = pal) +
    scale_shape_manual(values = c("evaluated" = 16, "fewer than 100 connected runs" = 1), drop = FALSE) +
    labs(x = "α bin", y = "C − B, % of arm B's mean", colour = NULL, shape = NULL) +
    theme_selcor(legend_position = "bottom") +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
}
