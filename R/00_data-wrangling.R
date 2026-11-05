# DESIGNS ----
# Each simulation batch is a separate design with its own split directory and
# its own merge cache. The pipeline previously handled one batch at a time,
# which meant hot-swapping data/split and renaming the outputs by hand.
# Registering designs here lets them live side by side; add a row to run a
# further batch (a restricted-prior design, say) without touching anything else.
# `structure` is the nb.ep.structure the batch was generated with: "dynamic"
# (one adaptive epidemic per simulation) or "both" (a static epidemic on the
# frozen network, then a dynamic one from the same index case on the same
# network). The readers check the data against it (assert_structure()).
# Mechanism runs M1/M2 (R/05_mechanism.R): the single switch between the
# development data (N = 80, "./data/mechanism-dev/", task 3c-prep) and the
# real batches (N = 240, task 3c). Each batch is run-batch.sh's --out,
# unpacked from m1.tgz / m2.tgz: <root>m1/split/..., <root>m1/batch-info.txt.
MECHANISM_DATA_ROOT <- "./data/mechanism/"

# One data root per batch (A13, 30 Oct): DATA_SET switches between the batches
# the current manuscript reports ("manuscript", their paths unchanged) and the
# re-run ("rerun"): each batch is run-batch.sh's --out unpacked under
# data/rerun/<batch>/ (split/<shard>/..., batch-info.txt), batch names as in
# exclusion_alpha_bins(). Each design keeps its merge cache under its root.
DATA_SET <- "manuscript"
DATA_ROOTS <- list(
  manuscript = list(main = c(root = "./data/",        split = "split"),
                    w0   = c(root = "./data/runB/",   split = "merged"),
                    p3   = c(root = "./data/phase3/", split = "split"),
                    m1   = c(root = paste0(MECHANISM_DATA_ROOT, "m1/"), split = "split"),
                    m2   = c(root = paste0(MECHANISM_DATA_ROOT, "m2/"), split = "split")),
  rerun = lapply(c(main = "main", w0 = "w0", p3 = "paired", m1 = "tie1", m2 = "tie2"),
                 function(b) c(root = paste0("./data/rerun/", b, "/"), split = "split"))
)
DESIGN_STRUCTURE <- c(main = "dynamic", w0 = "dynamic", p3 = "both", m1 = "dynamic", m2 = "dynamic")

DESIGNS <- lapply(setNames(nm = names(DESIGN_STRUCTURE)), function(d) {
  r <- DATA_ROOTS[[DATA_SET]][[d]]
  list(split = paste0(r[["root"]], r[["split"]]), prefix = r[["root"]], structure = DESIGN_STRUCTURE[[d]])
})

# Merge-cache path for one design. The main design's constants below are built
# from it, so the "main" design reuses a merge that already exists.
design_cache_path <- function(design, type = c("simulation", "round"), filter) {
  type <- match.arg(type)
  d <- DESIGNS[[design]]
  if (is.null(d)) stop("unknown design: ", design, call. = FALSE)
  paste0(d$prefix, type, "-summary-",
         if (filter) "filtered" else "complete", ".csv")
}


# CONSTANTS ----
# The main design (paths of the data set in use)
MERGE_ROOT_DIR        <- DESIGNS$main$split
SS_DATA_COMPLETE_PATH <- design_cache_path("main", "simulation", FALSE)
SS_DATA_FILTERED_PATH <- design_cache_path("main", "simulation", TRUE)
RS_DATA_COMPLETE_PATH <- design_cache_path("main", "round", FALSE)
RS_DATA_FILTERED_PATH <- design_cache_path("main", "round", TRUE)


# LOCAL HELPER FUNCTIONS ----

# Checks that a batch has the epidemic structure its design declares.
#
# With ep.structure = both the generator runs a static epidemic and then a
# dynamic one on the same pre-epidemic network: the simulation summary says
# "both" in every row and carries the paired outcome in net.static.*, while the
# round summary labels each round "static" or "dynamic", so every sim.cnt has
# two active-epidemic stretches. Functions that assume one dynamic epidemic per
# simulation ("the last active-epidemic round per sim.cnt") would silently mix
# or drop an arm if handed such data, hence the check.
#
# Simulation summary: exactly `expected`. Round summary: exactly "dynamic" for
# a dynamic design, exactly static + dynamic (any order) for a BOTH design.
# `type` defaults to "round" when the data have a sim.round column.
assert_structure <- function(data, expected, what = "data",
                             type = if ("sim.round" %in% names(data)) "round" else "simulation") {
  expected <- match.arg(expected, c("dynamic", "both"))
  type     <- match.arg(type, c("simulation", "round"))
  if ("nb.ep.structure" %in% names(data)) {
    structs <- sort(unique(as.character(data$nb.ep.structure)), na.last = TRUE)
    allowed <- if (type == "round" && expected == "both") c("dynamic", "static") else expected
    if (!identical(structs, allowed)) {
      stop(what, " contains nb.ep.structure = ", paste(structs, collapse = ", "),
           "; expected ", paste(allowed, collapse = " + "), " for a '", expected,
           "' design (see assert_structure()).", call. = FALSE)
    }
  }
  invisible(data)
}

# For the functions that assume one dynamic epidemic per simulation.
assert_dynamic_only <- function(data, what = "data") {
  assert_structure(data, "dynamic", what)
}



# Recursively reads and merges all CSVs
# filename        - the filename of the CSVs to read
# merge_root_dir  - the root directory to read the CSVs from
read_and_merge_csvs <- function(filename, merge_root_dir = MERGE_ROOT_DIR) {
  merged <- NULL
  dirs <- list.dirs(merge_root_dir, recursive = FALSE)
  for (d in dirs) {
    csvFilepath <- paste(d, "/data/nunnerbuskens/", filename, sep = "")
    csvContent <- read.csv(csvFilepath, sep = ";")
    
    # add nb.N from config.properties
    cfgFilepath <- paste(d, "/config.properties", sep = "")
    configFile <- readLines(cfgFilepath)
    # Anchor the match: an unanchored "nb.N=" also matches nb.N.random.min,
    # commented-out settings, and any comment quoting the key -- and strsplit()
    # then takes whichever matched first, silently yielding NA for every row.
    nbNLine <- grep("^nb\\.N=", configFile, value = TRUE)
    if (length(nbNLine) > 0) {
      nbN <- as.numeric(sub("^nb\\.N=", "", nbNLine[1]))
      if (is.na(nbN)) {
        stop("could not parse nb.N from ", cfgFilepath, ": '", nbNLine[1], "'")
      }
      csvContent$nb.N <- nbN
    } else {
      stop("no nb.N= setting found in ", cfgFilepath)
    } 
    
    if (is.null(merged)) {
      merged <- csvContent
    } else {
      merged <- rbind(merged, csvContent)
    }
  }
  return(merged)
}

# Extends the data with unique IDs and flags whether agents reduced contacts selectively or randomly
extend_data <- function(data, type = "ss") {
  
  if (type == "ss") {
    data <- data %>% 
      mutate(sim.cnt = 1:nrow(data)) 
  } else if (type == "rs") {
    data <- data %>% 
      mutate(sim.cnt = cumsum(sim.round == 1))
  } else {
    stop("Unknown type: ", type)
  }
  
  data <- data %>% 
    mutate(
      sim.uid = paste("1#", data$sim.cnt, "#1", sep = ""),
      nb.selective   = factor(if_else(nb.selective == "true", "selective", "random"))
    )
  data <- data %>% 
    mutate(
      nb.isselective = if_else(nb.selective == "selective", 1, 0)
    )
  
  return(data)
}

# Merges simulation summary data, if no such data already exists
merge_ss_data <- function(ss_data_path, filter, merge_root = MERGE_ROOT_DIR) {

  # read
  ss_data <- read_and_merge_csvs(gsub("-(complete|filtered)", "", basename(ss_data_path)),
                                 merge_root_dir = merge_root)
  
  # extend
  ss_data <- extend_data(ss_data, type = "ss")
  
  # filter 
  if (filter) {
    ss_data <- ss_data %>% 
      filter(
        net.pathlength.pre.epidemic.av < 100
      )
  } 
  
  # write
  write.csv(ss_data, ss_data_path)
  
  # return
  return(ss_data)
}

# Merges round summary data, if no such data already exists
merge_rs_data <- function(rs_data_path, filter, merge_root = MERGE_ROOT_DIR,
                          ss_filtered_path = SS_DATA_FILTERED_PATH, structure = "dynamic") {

  # read
  rs_data <- read_and_merge_csvs(gsub("-(complete|filtered)", "", basename(rs_data_path)),
                                 merge_root_dir = merge_root)

  # extend
  rs_data <- extend_data(rs_data, type = "rs")

  # filter
  if (filter) {
    rs_data <- rs_data %>%
      filter(sim.cnt %in% unique(read_ss_data(ss_filtered_path, TRUE, merge_root, structure)$sim.cnt))
  }
  
  # write
  write.csv(rs_data, rs_data_path)
  
  # return
  return(rs_data)
}

# Reads the simulation summary data
# ss_data_path  - path to the simulation summary CSV file to be imported
# filter        - flag indicating whether to filter out negligible data, consisting of
#                   1. disconnected networks
# structure     - the design's nb.ep.structure ("dynamic" or "both"), checked on read
read_ss_data <- function(ss_data_path, filter, merge_root = MERGE_ROOT_DIR, structure = "dynamic") {

  # read
  if (!file.exists(ss_data_path)) {
    message(ss_data_path, " not yet merged. Starting to merge ...")
    ss_data <- merge_ss_data(ss_data_path, filter, merge_root)
    message("Merge complete.")
  } else {
    message("Starting to read already merged ", ss_data_path, " ...")
    ss_data <- read.csv(ss_data_path)
    message("Read complete.")
  }
  
  assert_structure(ss_data, structure, basename(ss_data_path), type = "simulation")
  # return
  return(ss_data)
}

# Reads the round summary data for 
# rs_data_path  - path to the round summary CSV file to be imported
# filter        - flag indicating whether to filter out negligible data, consisting of
#                   1. disconnected networks -- realized via simulation IDs (sim.cnt) taken from filtered simulation summary data
# structure     - the design's nb.ep.structure ("dynamic" or "both"), checked on read
read_rs_data <- function(rs_data_path, filter, merge_root = MERGE_ROOT_DIR,
                         ss_filtered_path = SS_DATA_FILTERED_PATH, structure = "dynamic") {

  # read
  if (!file.exists(rs_data_path)) {
    message(rs_data_path, " not yet merged. Starting to merge ...")
    rs_data <- merge_rs_data(rs_data_path, filter, merge_root, ss_filtered_path, structure)
    message("Merge complete.")
  } else {
    message("Starting to read already merged ", rs_data_path, " ...")
    rs_data <- read.csv(rs_data_path)
    message("Read complete.")
  }

  assert_structure(rs_data, structure, basename(rs_data_path), type = "round")
  # return  
  return(rs_data)
}



# TARGETS ----

# Reads complete simulation summary data
read_ss_data_complete <- function() {
  return(read_ss_data(SS_DATA_COMPLETE_PATH, filter = FALSE))
}

# Reads filtered simulation summary data
read_ss_data_filtered <- function() {
  return(read_ss_data(SS_DATA_FILTERED_PATH, filter = TRUE))
}

# Reads complete round summary data
read_rs_data_complete <- function() {
  return(read_rs_data(RS_DATA_COMPLETE_PATH, filter = FALSE))
}

# Reads filtered round summary data
read_rs_data_filtered <- function() {
  return(read_rs_data(RS_DATA_FILTERED_PATH, filter = TRUE))
}


# Reads simulation summary data for a registered design
read_ss_data_design <- function(design, filter) {
  read_ss_data(design_cache_path(design, "simulation", filter),
               filter,
               DESIGNS[[design]]$split,
               DESIGNS[[design]]$structure)
}

# Reads round summary data for a registered design
read_rs_data_design <- function(design, filter) {
  read_rs_data(design_cache_path(design, "round", filter),
               filter,
               DESIGNS[[design]]$split,
               design_cache_path(design, "simulation", TRUE),
               DESIGNS[[design]]$structure)
}


# PHASES OF A SIMULATION ----

# Adds the epidemic phase of every round and a round index re-based to the
# start of that phase's outbreak.
#   phase    "pre" (pre-epidemic), "static" / "dynamic" (the active and the
#            stopped round of each arm, by the per-round nb.ep.structure),
#            "post" (post-epidemic)
#   t.phase  sim.round, re-based so that each arm's outbreak starts at round
#            zeta + 1 as it does in a dynamic-only design, with zeta the run's
#            burn-in: its number of pre-epidemic rounds (10 in the current
#            batches, 30 in the final ones; A19, plan item 2). Within each
#            sim.cnt the dynamic arm and the post-epidemic phase that follows
#            it are shifted by min(sim.round of the dynamic arm's active
#            rounds) - (zeta + 1), the static arm likewise by its own start;
#            pre-epidemic rounds keep t.phase = sim.round.
# In a dynamic-only design every outbreak starts at round zeta + 1, so t.phase
# equals sim.round exactly.
add_phase_time <- function(rs_data) {
  stage  <- as.character(rs_data$sim.stage)
  struct <- as.character(rs_data$nb.ep.structure)
  known  <- c("pre-epidemic", "active-epidemic", "stopped-epidemic", "post-epidemic")
  if (any(!stage %in% known)) {
    stop("unknown sim.stage: ", paste(setdiff(unique(stage), known), collapse = ", "), call. = FALSE)
  }
  phase <- case_when(stage == "pre-epidemic"  ~ "pre",
                     stage == "post-epidemic" ~ "post",
                     TRUE                     ~ struct)
  if (any(!phase %in% c("pre", "static", "dynamic", "post"))) {
    stop("epidemic rounds with nb.ep.structure other than static/dynamic", call. = FALSE)
  }
  rs_data %>%
    mutate(phase = phase) %>%
    group_by(sim.cnt) %>%
    mutate(
      zeta.run      = sum(phase == "pre"),
      start.static  = suppressWarnings(min(sim.round[phase == "static"  & sim.stage == "active-epidemic"])),
      start.dynamic = suppressWarnings(min(sim.round[phase == "dynamic" & sim.stage == "active-epidemic"])),
      t.phase = case_when(
        phase == "pre"                       ~ sim.round,
        phase == "static"                    ~ sim.round - start.static  + (zeta.run + 1),
        phase %in% c("dynamic", "post")      ~ sim.round - start.dynamic + (zeta.run + 1)
      )
    ) %>%
    ungroup() %>%
    select(-zeta.run, -start.static, -start.dynamic) %>%
    as.data.frame()
}

# Restricts a round summary to one arm for the plotting and end-of-outbreak
# helpers. Data without a phase column (a dynamic-only design read as before)
# come back unchanged after the one-epidemic check, so the existing figures and
# tests are untouched. Data with a phase column are reduced to the pre-epidemic
# rounds plus the requested arm, with t.phase as the time axis (sim.round is
# overwritten with it, so the plotting code is the same for both cases).
select_phase <- function(rs_data, phase = NULL, what = "round summary") {
  if (!"phase" %in% names(rs_data)) {
    if (!is.null(phase)) stop(what, " has no phase column; run add_phase_time() first", call. = FALSE)
    assert_dynamic_only(rs_data, what)   # one epidemic per sim.cnt assumed
    return(rs_data)
  }
  if (is.null(phase)) stop(what, " carries two arms; choose phase = \"static\" or \"dynamic\"", call. = FALSE)
  phase <- match.arg(phase, c("static", "dynamic"))
  rs_data[rs_data$phase %in% c("pre", phase), , drop = FALSE] %>%
    mutate(sim.round = t.phase)
}


# PAIRED OUTCOME OF A BOTH DESIGN ----

# Simulation summaries of a BOTH design (outcomes in percent, as read):
#   delta.pct.rec    dynamic minus static final size, in percentage points;
#                    negative = adapting contacts reduced the outbreak.
#                    Rounded to 1e-8: delta is a multiple of 100/N, but the
#                    floating-point difference (and the 15-digit merge cache)
#                    leaves noise of ~1e-14 that breaks true ties, so rank tests
#                    on delta would depend on the read path (decision 21 Oct 2026).
#   takeoff.static,  final size above TAKEOFF_PCT in each arm (0/1)
#   takeoff.dynamic
with_static_outcome <- function(ss_data) {
  if (!"net.static.pct.rec" %in% names(ss_data) || all(is.na(ss_data$net.static.pct.rec))) {
    stop("net.static.pct.rec is missing or all NA: not a BOTH design?", call. = FALSE)
  }
  ss_data %>%
    mutate(delta.pct.rec   = round(net.dynamic.pct.rec - net.static.pct.rec, 8),
           takeoff.static  = as.integer(net.static.pct.rec  > TAKEOFF_PCT),
           takeoff.dynamic = as.integer(net.dynamic.pct.rec > TAKEOFF_PCT))
}
