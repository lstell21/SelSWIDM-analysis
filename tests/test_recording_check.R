# Tests for the recording check on the final build (A26, R/17_recording_check.R).
#   Rscript tests/test_recording_check.R
# 1. The data in data/recording-check/: both arms on the final build 70dcf43,
#    200 runs each at N = 80; S12's finalsize.csv agrees with the summaries.
# 2. The target recording_check: KS on vs off by condition (asymptotic p), the
#    record complete in 200/200 runs, earliest transmission in round 31; the
#    values Claude Science recomputed from finalsize.csv (A26 step 3).
# 3. The four \stat keys in reports/stats_macros.tex.
source("tests/setup.R")

if (!dir.exists(RECORDING_CHECK_ROOT)) {
  cat("data/recording-check/ not unpacked -- skipped\n")
  done()
}

cat("\n## the data\n")
bi <- do.call(rbind, lapply(RECORDING_CHECK_ARMS, recording_batch_info))
check("batch-info.txt of both arms: commit 70dcf43, 0 modified files; the record flag on in 'on' only",
      all(startsWith(bi$commit, "70dcf43185f01100b6f95534fe5fcc8a6d7b71a3")) && all(bi$modified_files == 0) &&
        bi$tie_events[bi$arm == "on"] == "true" && startsWith(bi$tie_events[bi$arm == "off"], "config (false)"))
on <- read_recording_arm("on"); off <- read_recording_arm("off")
check("200 runs per arm, all at N = 80 with burn-in 30",
      nrow(on$runs) == 200 && nrow(off$runs) == 200 && all(c(on$runs$nb.N, off$runs$nb.N) == 80) &&
        identical(on$zeta, 30) && identical(off$zeta, 30))
check("the 'off' arm wrote no record (no transmissions.csv, no tie-events.csv)", is.null(off$tx) && is.null(off$tie_counts))
fs <- read.csv(file.path(RECORDING_CHECK_ROOT, "finalsize.csv"), colClasses = c("character", "character", "numeric"))
same <- function(arm, sel) {
  r <- list(on = on, off = off)[[arm]]$runs
  isTRUE(all.equal(sort(fs$final.size[fs$arm == arm & fs$selective == sel]),
                   sort(r$net.dynamic.pct.rec[(r$nb.selective == "selective") == (sel == "true")])))
}
check("finalsize.csv (S12's listing, 400 rows) agrees with the summaries in each arm and condition",
      nrow(fs) == 400 && same("on", "true") && same("on", "false") && same("off", "true") && same("off", "false"))

built <- tryCatch({ rc <- tar_read(recording_check); TRUE }, error = function(e) FALSE)
if (!built) {
  cat("target recording_check not built -- the rest skipped\n")
  done()
}

cat("\n## the target recording_check\n")
ks <- rc$ks
sel <- ks[ks$condition == "selective", ]; rnd <- ks[ks$condition == "random", ]
check(sprintf("selective: n 105 on / 94 off, D = %.4f (0.1007), p = %.3f (.70)", sel$D, sel$p),
      sel$n_on == 105 && sel$n_off == 94 && round(sel$D, 4) == 0.1007 && round(sel$p, 2) == 0.70)
check(sprintf("random: n 95 on / 106 off, D = %.4f (0.1066), p = %.3f (.62)", rnd$D, rnd$p),
      rnd$n_on == 95 && rnd$n_off == 106 && round(rnd$D, 4) == 0.1066 && round(rnd$p, 2) == 0.62)
x <- function(a, cond) a$runs$net.dynamic.pct.rec[a$runs$nb.selective == cond]
asym <- vapply(c("selective", "random"), function(cd) suppressWarnings(ks.test(x(on, cd), x(off, cd), exact = FALSE))$p.value, 0)
dflt <- suppressWarnings(ks.test(x(on, "selective"), x(off, "selective")))
check(sprintf("asymptotic p in both conditions; R's default takes the exact p for selective only (m x n = 9,870): %.3f, as S12's .58",
              dflt$p.value),
      isTRUE(all.equal(unname(asym), ks$p[match(c("selective", "random"), ks$condition)])) &&
        grepl("Exact", dflt$method) && round(dflt$p.value, 2) == 0.58)
check("means on / off as the data give them",
      isTRUE(all.equal(sel$mean_on, mean(x(on, "selective")))) && isTRUE(all.equal(rnd$mean_off, mean(x(off, "random")))))
rec <- rc$record
check("the record is complete in 200/200 runs (dissolve and form events = the model's counters, transmissions + index case = ever infected)",
      rec$n_runs == 200 && rec$n_complete == 200 && isTRUE(rec$tie_events_checked))
check("no transmission at or before the burn-in's last round (30); the earliest in round 31",
      rec$zeta == 30 && rec$runs_tx_at_or_before_burn_in == 0 && rec$earliest_round == 31 && min(on$tx$sim.round) == 31)
check("N = 80, 200 runs per arm, finalsize.csv agrees, batch on 70dcf43",
      rc$N == 80 && rc$runs_per_arm == 200 && isTRUE(rc$finalsize_agrees) && all(startsWith(rc$batch$commit, "70dcf43")))
check("off arm: no record files in the manifest", rec$off_record_files == 0)

cat("\n## guards\n")
tmp <- file.path(tempdir(), "rc"); unlink(tmp, recursive = TRUE); dir.create(tmp)
file.copy(file.path(RECORDING_CHECK_ROOT, c("on", "off", "finalsize.csv")), tmp, recursive = TRUE)
bif <- file.path(tmp, "off", "batch-info.txt")
writeLines(sub("^git dirty.*$", "git dirty       : 2 modified files", readLines(bif)), bif)
check_error("a batch with modified files stops the target", recording_check_run(recording_check_manifest(tmp), tmp),
            "modified files")
file.copy(file.path(RECORDING_CHECK_ROOT, "off", "batch-info.txt"), bif, overwrite = TRUE)
fsf <- file.path(tmp, "finalsize.csv"); l <- readLines(fsf); l[2] <- sub(",[0-9.]+$", ",12.34", l[2]); writeLines(l, fsf)
check_error("a finalsize.csv that disagrees with the summaries stops the target",
            recording_check_run(recording_check_manifest(tmp), tmp), "finalsize.csv does not agree")
unlink(tmp, recursive = TRUE)

cat("\n## the keys in reports/stats_macros.tex\n")
mac <- readLines("reports/stats_macros.tex", encoding = "UTF-8")
key <- function(k) sub("^.*\\\\endcsname\\{(.*)\\}$", "\\1", grep(paste0("csname stat@", k, "\\\\endcsname"), mac, value = TRUE))
check(sprintf("rec-ks-p-selective '%s', rec-ks-p-random '%s', rec-runs-per-arm '%s', rec-n '%s'",
              key("rec-ks-p-selective"), key("rec-ks-p-random"), key("rec-runs-per-arm"), key("rec-n")),
      key("rec-ks-p-selective") == st_p(sel$p) && key("rec-ks-p-random") == st_p(rnd$p))
check("... and the counts", key("rec-runs-per-arm") == "200" && key("rec-n") == "80")

done()
