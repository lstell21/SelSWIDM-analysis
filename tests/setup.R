# Shared setup for the tests in tests/. Run each file from the repository root:
#   Rscript tests/test_readers.R
# Loads the pipeline's packages and R/ functions the way tar_make() does, and
# provides a minimal check() and a generator for synthetic BOTH batches.

suppressPackageStartupMessages({
  library(targets)
  invisible(capture.output(source("_targets.R")))   # packages + tar_source()
})

.failures <- 0L
check <- function(desc, ok) {
  ok <- isTRUE(ok)
  cat(if (ok) "PASS " else "FAIL ", desc, "\n", sep = "")
  if (!ok) .failures <<- .failures + 1L
  invisible(ok)
}
check_error <- function(desc, expr, pattern = NULL) {
  msg <- tryCatch({ force(expr); NULL }, error = function(e) conditionMessage(e))
  check(desc, !is.null(msg) && (is.null(pattern) || grepl(pattern, msg)))
}
done <- function() {
  cat(if (.failures == 0) "\nALL PASSED\n" else sprintf("\n%d FAILED\n", .failures))
  quit(status = if (.failures == 0) 0 else 1, save = "no")
}


# synthetic BOTH batch ----
#
# Follows PHASE3_analysis_claude-code.md section 1: burn-in of 10 rounds, a
# static arm (frozen network: clustering and assortativity constant), then a
# dynamic arm from the same index case, then post-epidemic rounds; sim.round
# keeps counting; each arm ends with one stopped-epidemic round. The run
# directories deliberately do not follow the c<chunk>-n<N>-s<shard> pattern.

synth_sims <- function(n_sims, seed) {
  set.seed(seed)
  data.frame(nb.selective = rep(c("true", "false"), length.out = n_sims),
             nb.ep.structure = "both",
             net.pathlength.pre.epidemic.av = c(1000, runif(n_sims - 1, 2, 5)),   # first one disconnected
             net.static.pct.rec  = round(runif(n_sims, 0, 100), 2),
             net.dynamic.pct.rec = round(runif(n_sims, 0, 100), 2),
             nb.alpha = runif(n_sims), nb.omega = runif(n_sims), nb.gamma = runif(n_sims, 0.1, 0.2),
             nb.d = runif(n_sims), nb.sigma = runif(n_sims, 1, 3))
}

synth_rounds <- function(sims, seed) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(nrow(sims)), function(i) {
    ls <- sample(3:6, 1); ld <- sample(3:6, 1); lp <- 5
    stage <- c(rep("pre-epidemic", 10),
               rep("active-epidemic", ls - 1), "stopped-epidemic",
               rep("active-epidemic", ld - 1), "stopped-epidemic",
               rep("post-epidemic", lp))
    struct <- c(rep("static", 10), rep("static", ls), rep("dynamic", ld), rep("dynamic", lp))
    n <- length(stage)
    frozen_a <- runif(1); frozen_c <- runif(1)
    data.frame(sim.round = seq_len(n), sim.stage = stage, nb.ep.structure = struct,
               nb.selective = sims$nb.selective[i],
               net.assortativity.risk.perception = c(cumsum(runif(10)) / 10, rep(frozen_a, ls),
                                                     frozen_a + cumsum(runif(ld + lp)) / 10),
               net.clustering.av = c(runif(10), rep(frozen_c, ls), runif(ld + lp)))
  }))
}

# Writes run directories under `root` and returns the expected tables.
write_synth_split <- function(root, dirs = c("alpha", "run-7", "zz_last"), sims_per_dir = c(3, 4, 2),
                              batch_info = sum(sims_per_dir)) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(dirs)) {
    d <- file.path(root, dirs[i]); dir.create(file.path(d, "data", "nunnerbuskens"), recursive = TRUE)
    writeLines(c("# synthetic", "nb.N.random.min=80", "nb.N=80"), file.path(d, "config.properties"))
    sims <- synth_sims(sims_per_dir[i], seed = i)
    write.table(sims, file.path(d, "data", "nunnerbuskens", "simulation-summary.csv"),
                sep = ";", row.names = FALSE, quote = FALSE)
    write.table(synth_rounds(sims, seed = 100 + i), file.path(d, "data", "nunnerbuskens", "round-summary.csv"),
                sep = ";", row.names = FALSE, quote = FALSE)
  }
  if (!is.null(batch_info)) {
    writeLines(c("Phase 3 synthetic batch", sprintf("simulations: %d", batch_info)),
               file.path(dirname(root), "batch-info.txt"))
  }
  invisible(root)
}

# A temporary design "p3" pointing at a synthetic split (restored by the caller).
with_synth_design <- function(root, code) {
  old <- DESIGNS
  on.exit(DESIGNS <<- old)
  DESIGNS$p3 <<- list(split = root, prefix = paste0(dirname(root), "/"), structure = "both")
  force(code)
}
