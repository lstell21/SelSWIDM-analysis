# Recording check on the final build (A26, 13 Nov 2026).
#
# Does writing the tie-level record (--tie-events: transmissions.csv and
# tie-events.csv, which the mechanism analyses read) change the outbreaks?
# Simulation task S12 (nidm-simulation-sel a3db374, 5 Nov 2026) ran it on the
# final build 70dcf43: N = 80, 200 runs with the flag on and 200 with it off,
# tie1's options as final.sh passes them (dynamic, omega random, gamma in
# [0.1, 0.2], alpha in [0, 0.9], burn-in 30). Supplement S2.7 reports it.
#
#   1. The flag does not change the model: final size by condition, on vs off,
#      two-sample KS test with the asymptotic p in both conditions, as for the
#      other KS tests of the paper (R's default would take the exact p where
#      m x n < 10,000, i.e. for selective only: 105 x 94 = 9,870).
#   2. The record is complete (check 2 of the mechanism runs,
#      mechanism_check2()): dissolve and form events = the model's counters,
#      transmissions + index case = ever infected; no transmission at or before
#      the burn-in's last round.
#
# Data: data/recording-check/ (the simulation repository's
# batch-runs/recording-checks-2026-11-05/, copied with its layout; deposit
# data/rerun/tarballs/recording-check.tgz). finalsize.csv is S12's own listing
# of the final sizes; it must agree with the summaries.

RECORDING_CHECK_ROOT   <- "./data/recording-check"
RECORDING_CHECK_ARMS   <- c("on", "off")
RECORDING_CHECK_COMMIT <- "70dcf43"   # the final build


# data ----

# Files the target depends on (path, size, time), checked on every tar_make()
# like design_manifest(): the run directories' CSVs and configs, each arm's
# batch-info.txt and finalsize.csv (not the shards' work/ copies).
recording_check_manifest <- function(root = RECORDING_CHECK_ROOT) {
  files <- c(list.files(file.path(root, RECORDING_CHECK_ARMS, "split"), recursive = TRUE, full.names = TRUE,
                        pattern = "^(simulation-summary\\.csv|transmissions\\.csv|tie-events\\.csv|config\\.properties)$"),
             file.path(root, RECORDING_CHECK_ARMS, "batch-info.txt"), file.path(root, "finalsize.csv"))
  files <- files[file.exists(files)]
  info <- file.info(files)
  data.frame(path = files, size = info$size, mtime = format(info$mtime, "%Y-%m-%d %H:%M:%OS3"),
             row.names = NULL, stringsAsFactors = FALSE)
}

# "git commit" and "git dirty" of an arm's batch-info.txt.
recording_batch_info <- function(arm, root = RECORDING_CHECK_ROOT) {
  bi <- readLines(file.path(root, arm, "batch-info.txt"))
  field <- function(name) trimws(sub("^[^:]*:", "", grep(paste0("^", name, "\\s*:"), bi, value = TRUE)[1]))
  data.frame(arm = arm, commit = field("git commit"),
             modified_files = as.numeric(sub("\\s.*$", "", field("git dirty"))),
             tie_events = field("tie events"), stringsAsFactors = FALSE)
}

# One arm in the shape mechanism_check2() takes (as read_mechanism() returns):
# runs (key `run` = run directory | sim.uid, with nb.N and nb.zeta from each
# directory's config.properties), tx (transmissions.csv) and tie_counts (form
# and dissolve events per run), the last two NULL where the arm wrote no record.
read_recording_arm <- function(arm, root = RECORDING_CHECK_ROOT) {
  dirs <- list.dirs(file.path(root, arm, "split"), recursive = FALSE)
  if (!length(dirs)) stop("recording check: no run directories under ", file.path(root, arm, "split"), call. = FALSE)
  rd <- function(d, file, cols) {
    f <- file.path(d, "data", "nunnerbuskens", file)
    if (!file.exists(f)) return(NULL)
    x <- as.data.frame(data.table::fread(f, sep = ";", select = cols, colClasses = list(character = "sim.uid")))
    x$run <- paste(basename(d), x$sim.uid, sep = "|")
    x
  }
  runs <- do.call(rbind, lapply(dirs, function(d) {
    x <- rd(d, "simulation-summary.csv", c("sim.uid", "nb.selective", "net.dynamic.pct.rec",
                                           "net.dynamic.ties.broken.active.epidemic",
                                           "net.dynamic.ties.out.accepted.epidemic"))
    cfg <- readLines(file.path(d, "config.properties"))
    x$nb.N <- as.numeric(sub("^nb\\.N=", "", grep("^nb\\.N=", cfg, value = TRUE)[1]))
    x$nb.zeta <- as.numeric(sub("^nb\\.zeta=", "", grep("^nb\\.zeta=", cfg, value = TRUE)[1]))
    x
  }))
  if (anyDuplicated(runs$run)) stop("recording check, arm ", arm, ": duplicated runs", call. = FALSE)
  runs$nb.selective <- factor(ifelse(runs$nb.selective %in% c("true", TRUE), "selective", "random"),
                              levels = c("random", "selective"))
  tx <- do.call(rbind, lapply(dirs, rd, file = "transmissions.csv", cols = c("sim.uid", "sim.round")))
  te <- do.call(rbind, lapply(dirs, rd, file = "tie-events.csv", cols = c("sim.uid", "event")))
  tie_counts <- if (is.null(te)) NULL else data.frame(
    run = runs$run,
    n_dissolve = as.vector(table(factor(te$run[te$event == "dissolve"], levels = runs$run))),
    n_form     = as.vector(table(factor(te$run[te$event == "form"], levels = runs$run))))
  list(design = paste("recording check", arm), zeta = unique(runs$nb.zeta), runs = runs, tx = tx,
       tie_counts = tie_counts)
}


# the check ----

recording_check_run <- function(manifest, root = RECORDING_CHECK_ROOT) {
  if (!nrow(manifest)) stop("recording check: no data under ", root, call. = FALSE)
  batch <- do.call(rbind, lapply(RECORDING_CHECK_ARMS, recording_batch_info, root = root))
  if (!all(startsWith(batch$commit, RECORDING_CHECK_COMMIT)) || any(batch$modified_files != 0))
    stop("recording check: batch-info.txt names ", paste(batch$commit, batch$modified_files, collapse = ", "),
         " (commit, modified files), not ", RECORDING_CHECK_COMMIT, " with 0 modified files", call. = FALSE)
  arms <- setNames(lapply(RECORDING_CHECK_ARMS, read_recording_arm, root = root), RECORDING_CHECK_ARMS)
  N <- unique(unlist(lapply(arms, function(a) a$runs$nb.N)))
  zeta <- unique(unlist(lapply(arms, function(a) a$zeta)))
  per_arm <- vapply(arms, function(a) nrow(a$runs), 0)
  if (length(N) != 1 || length(zeta) != 1 || length(unique(per_arm)) != 1)
    stop("recording check: the arms differ in N, burn-in or number of runs", call. = FALSE)

  # S12's listing of the final sizes against the summaries (same values per arm and condition)
  fs <- read.csv(file.path(root, "finalsize.csv"), colClasses = c("character", "character", "numeric"))
  fs_ok <- all(vapply(RECORDING_CHECK_ARMS, function(a) all(vapply(c(TRUE, FALSE), function(sel) {
    x <- sort(fs$final.size[fs$arm == a & fs$selective == tolower(sel)])
    y <- sort(arms[[a]]$runs$net.dynamic.pct.rec[(arms[[a]]$runs$nb.selective == "selective") == sel])
    length(x) == length(y) && isTRUE(all.equal(x, y, tolerance = 1e-9))
  }, logical(1))), logical(1)))
  if (!fs_ok) stop("recording check: finalsize.csv does not agree with the simulation summaries", call. = FALSE)

  # 1. final size by condition, flag on vs off
  ks <- do.call(rbind, lapply(c("selective", "random"), function(cond) {
    x_on  <- arms$on$runs$net.dynamic.pct.rec[arms$on$runs$nb.selective == cond]
    x_off <- arms$off$runs$net.dynamic.pct.rec[arms$off$runs$nb.selective == cond]
    t <- suppressWarnings(ks.test(x_on, x_off, exact = FALSE))   # asymptotic p, as the paper's other KS tests
    data.frame(condition = cond, n_on = length(x_on), n_off = length(x_off), mean_on = mean(x_on),
               mean_off = mean(x_off), D = unname(t$statistic), p = t$p.value)
  }))

  # 2. the record (written by the "on" arm only)
  c2 <- mechanism_check2(arms$on)
  tx <- arms$on$tx
  record <- data.frame(n_runs = c2$n_runs, n_complete = c2$n_ok, tie_events_checked = c2$tie_events_checked,
                       earliest_round = min(tx$sim.round), zeta = zeta,
                       runs_tx_at_or_before_burn_in = length(unique(tx$run[tx$sim.round <= zeta])),
                       off_record_files = sum(grepl(paste0("/off/split/.*(transmissions|tie-events)\\.csv$"),
                                                    manifest$path)))
  list(batch = batch, N = N, runs_per_arm = unname(per_arm[1]), finalsize_agrees = fs_ok, ks = ks, record = record)
}

# The KS p of one condition (for STATS_SPEC).
rec_ks <- function(x, cond, what = "p") x$ks[[what]][x$ks$condition == cond]
